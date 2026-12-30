#!/usr/bin/env python3
"""Test whether the DNA damage response accompanies the S-to-G2/M shift.

Supports the reframe around the cell-cycle phenotype: if the lengthened G2/M
occupancy reflects a damage checkpoint, DDR transcripts should track titer and
pseudotime, and should be elevated in infected relative to uninfected cells.
The cytological observation of post-mitotic DNA damage in infected but not
uninfected JW18 cells then has a transcriptional correlate.

Scores curated Drosophila gene sets with scanpy's score_genes, which uses a
background of expression-matched control genes, then tests each score:
  - infected vs uninfected, at the library level (per Reviewer 1 comment 2)
  - across titer quartiles, within platform
  - against SCEPTIC pseudotime, by Spearman
  - per cell-cycle phase, to check the score is not simply reporting phase

Also reports whether DDR genes appear among the tradeSeq pseudotime-associated
set, if that table is supplied, which is how the claim enters the Results.

Gene sets are FlyBase symbols. Pass --gene-sets to override with a JSON file
mapping set name to a list of symbols.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

from revision_common import guard, bail, log, resolve_many, setup_logging, write_table

# Curated from FlyBase. Checkpoint kinases, sensors, effectors and repair
# factors; the ATR/Chk1 axis (mei-41/grp) is the one expected to hold cells
# at G2/M, so it is kept separate from double-strand break repair.
DEFAULT_GENE_SETS = {
    "ddr_checkpoint_atr_chk1": [
        "mei-41", "grp", "mus304", "Hus1-like", "rad9", "rad1", "Claspin",
        "tefu", "lok", "Chk2",
    ],
    "ddr_sensors_signalling": [
        "tefu", "mre11", "rad50", "nbs", "Ku80", "Irbp", "p53", "Xrp1",
        "hid", "rpr", "ssl",
    ],
    "ddr_repair_hr_nhej": [
        "spn-A", "okr", "spn-B", "spn-D", "Brca2", "Blm", "mus308", "mus312",
        "Gen", "Mus81", "Lig4", "WRNexo",
    ],
    "g2m_checkpoint_effectors": [
        "stg", "cdc2", "CycB", "CycB3", "CycA", "wee1", "myt1", "polo", "aurB",
    ],
    "oxidative_stress": [
        "Sod1", "Sod2", "Cat", "Trx-2", "Jafrac1", "Prx3", "Prx5", "GstD1",
        "Hsp68", "Hsp70Ba",
    ],
    "apoptosis": ["hid", "rpr", "grim", "Dronc", "Drice", "Dcp-1", "Diap1"],
}



OUTPUTS = ["ddr_gene_set_coverage.csv", "ddr_library_level_tests.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--gene-sets", default=None, help="JSON overriding the defaults")
    p.add_argument("--gene-id-map", default=None,
                   help="transcripts_to_genes.txt, used to translate FlyBase "
                        "symbols to the identifiers in var_names if needed")
    p.add_argument("--tradeseq", default=None,
                   help="optional summary_dynamic_genes.csv to cross-reference")
    p.add_argument("--pseudotime-col", default="sceptic_pseudotime")
    p.add_argument("--platform", default="PIPseq")
    p.add_argument("--infected-pattern", default="wMel")
    p.add_argument("--n-quantiles", type=int, default=4)
    for k in ("titer", "condition", "platform", "cluster", "phase", "replicate"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def load_symbol_map(path):
    """FlyBase symbol -> identifier used in var_names, from kb's t2g file."""
    if not path:
        return {}
    m = {}
    for line in Path(path).read_text().splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) >= 3 and parts[2]:
            m.setdefault(parts[2], parts[1])
    log.info("loaded %d symbol mappings", len(m))
    return m


def resolve_genes(names, var_names, symbol_map):
    found, missing = [], []
    vset = set(var_names)
    for n in names:
        if n in vset:
            found.append(n)
        elif symbol_map.get(n) in vset:
            found.append(symbol_map[n])
        else:
            missing.append(n)
    return found, missing


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    sets = json.loads(Path(args.gene_sets).read_text()) if args.gene_sets \
        else DEFAULT_GENE_SETS
    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata, ["titer", "condition", "platform", "cluster", "phase", "replicate"],
        {k: getattr(args, f"{k}_col") for k in
         ("titer", "condition", "platform", "cluster", "phase", "replicate")},
    )
    if args.platform.lower() != "all":
        keep = adata.obs[cols["platform"]].astype(str).str.contains(
            args.platform, case=False)
        adata = adata[keep].copy()
        log.info("restricted to %s: %d cells", args.platform, adata.n_obs)

    # Score on the full normalised gene set, not the HVG subset: cell-cycle
    # and DDR genes were deliberately excluded from the HVGs during
    # integration, so they are absent from adata.X after subsetting.
    scoring = adata.raw.to_adata() if adata.raw is not None else adata.copy()
    scoring.obs = adata.obs.copy()
    symbol_map = load_symbol_map(args.gene_id_map)

    coverage = []
    scored = []
    for name, genes in sets.items():
        found, missing = resolve_genes(genes, scoring.var_names, symbol_map)
        coverage.append({"gene_set": name, "n_requested": len(genes),
                         "n_found": len(found),
                         "missing": ";".join(missing)})
        if len(found) < 3:
            log.warning("gene set %s: only %d genes found, skipping", name, len(found))
            continue
        sc.tl.score_genes(scoring, found, score_name=name, use_raw=False)
        adata.obs[name] = scoring.obs[name].values
        scored.append(name)
    write_table(pd.DataFrame(coverage), out / "ddr_gene_set_coverage.csv")
    if not scored:
        bail("no gene set had enough genes present; check "
                         "--gene-id-map and var_names", [out / n for n in OUTPUTS])

    obs = adata.obs
    infected = obs[cols["condition"]].astype(str).str.contains(
        args.infected_pattern, case=False)
    library = (obs[cols["condition"]].astype(str) + "|"
               + obs[cols["replicate"]].astype(str))

    # Library-level infected vs uninfected.
    lib = pd.DataFrame({"library": library, "infected": infected})
    for s in scored:
        lib[s] = obs[s].values
    lib_mean = lib.groupby("library").agg(
        {"infected": "first", **{s: "mean" for s in scored}})
    rows = []
    for s in scored:
        a = lib_mean.loc[lib_mean.infected, s].dropna().to_numpy()
        b = lib_mean.loc[~lib_mean.infected, s].dropna().to_numpy()
        row = {"gene_set": s, "n_infected_libraries": len(a),
               "n_uninfected_libraries": len(b),
               "mean_infected": a.mean() if len(a) else np.nan,
               "mean_uninfected": b.mean() if len(b) else np.nan,
               "difference": (a.mean() - b.mean()) if len(a) and len(b) else np.nan}
        if len(a) >= 4 and len(b) >= 4:
            u = stats.mannwhitneyu(a, b, alternative="two-sided")
            row.update(p_value=u.pvalue)
        else:
            row.update(p_value=np.nan)
        rows.append(row)
    write_table(pd.DataFrame(rows), out / "ddr_library_level_tests.csv")

    # Titer quartiles, edges among titer-positive cells.
    t = obs[cols["titer"]].to_numpy(float)
    pos = t > 0
    if pos.sum() >= args.n_quantiles:
        edges = np.unique(np.quantile(t[pos], np.linspace(0, 1, args.n_quantiles + 1)))
        labels = [f"Q{i+1}" for i in range(len(edges) - 1)]
        binned = pd.Series("uninfected (0)", index=obs.index)
        binned[pos] = pd.cut(t[pos], bins=edges, labels=labels,
                             include_lowest=True).astype(str)
        q = obs[scored].copy()
        q["titer_bin"] = binned
        q["phase"] = obs[cols["phase"]].values
        write_table(q.groupby("titer_bin")[scored].mean().reset_index(),
                    out / "ddr_by_titer_quartile.csv")
        # Within phase, so the score is not just reporting phase composition.
        write_table(q.groupby(["phase", "titer_bin"])[scored].mean().reset_index(),
                    out / "ddr_by_titer_quartile_within_phase.csv")

    # Pseudotime correlation.
    if args.pseudotime_col in obs:
        pt = obs[args.pseudotime_col].to_numpy(float)
        rows = []
        for s in scored:
            v = obs[s].to_numpy(float)
            ok = np.isfinite(v) & np.isfinite(pt)
            if ok.sum() >= 3:
                sr = stats.spearmanr(v[ok], pt[ok])
                rows.append({"gene_set": s, "n_cells": int(ok.sum()),
                             "spearman_rho": sr.statistic, "spearman_p": sr.pvalue})
        write_table(pd.DataFrame(rows), out / "ddr_vs_pseudotime.csv")

    # Cross-reference the tradeSeq output.
    if args.tradeseq and Path(args.tradeseq).exists():
        ts = pd.read_csv(args.tradeseq)
        gene_col = next((c for c in ("gene", "gene_id", "names", "Unnamed: 0")
                         if c in ts.columns), ts.columns[0])
        all_ddr = {g for name, genes in sets.items() for g in genes}
        found, _ = resolve_genes(sorted(all_ddr), scoring.var_names, symbol_map)
        hit = ts[ts[gene_col].astype(str).isin(set(found) | all_ddr)]
        write_table(hit, out / "ddr_in_tradeseq_dynamic_genes.csv")
        log.info("%d of %d DDR genes are pseudotime-associated in tradeSeq",
                 len(hit), len(all_ddr))

    adata.obs[scored + [cols["titer"], cols["phase"], cols["condition"]]] \
        .to_csv(out / "ddr_scores_per_cell.csv.gz", compression="gzip")
    log.info("wrote per-cell scores")
    print(pd.DataFrame(rows).to_string(index=False) if rows else "scored: " + ", ".join(scored))


if __name__ == "__main__":
    guard(main, OUTPUTS)
