#!/usr/bin/env python3
"""Marker-based cell cycle: recover it in uninfected cells, then test how
infection changes it.

Replaces the Cyclum axis for this question. Cyclum was run on adata.X, which
integrate_v2.py builds after removing every cell-cycle gene from the HVG set,
so its pseudotime could not have been cell cycle. The marker scores written by
sc.tl.score_genes_cell_cycle are computed on the full normalised matrix before
that subset, so they are unaffected and are the sounder readout here: the gene
lists are stated, the scores are supervised, and the result does not depend on
an unsupervised model finding a circle in a homogeneous cell line.

Everything is tested at library level, not cell level. Cells within a library
are not independent, which is the pseudoreplication Reviewer 1 raised.

Reports:
  - phase composition per library, and per condition
  - infected vs uninfected phase fractions, tested across libraries
  - S and G2M score against log10 titer, one Spearman per library, then a
    one-sample test of those rho values against zero
  - DDR gene set scores by phase, which is where the imaging evidence connects
  - a confound panel: phase against sequencing depth and doublet rate, because
    G2/M cells carry roughly twice the RNA of G1 cells and so are the cells
    most at risk from both a UMI floor and a doublet caller
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

from revision_common import (
    guard,
    bail,
    log,
    resolve_many,
    setup_logging,
    write_table,
)
from ddr_gene_dynamics import (
    DEFAULT_GENE_SETS,
    load_symbol_map,
    resolve_genes,
)

OUTPUTS = [
    "phase_by_library.csv",
    "phase_by_condition.csv",
    "phase_infected_vs_uninfected.csv",
    "score_vs_titer_by_library.csv",
    "ddr_by_phase.csv",
    "cell_cycle_confounds.csv",
    "cell_cycle_markers.pdf",
]

PHASES = ["G1", "S", "G2M"]


def canonical_phase(v):
    """Map any spelling of a phase onto G1 / S / G2M, else NaN.

    Sources disagree: score_genes_cell_cycle writes G1, S, G2M; Cyclum writes
    G0/G1, S, G2/M. Compared literally, "G2/M" is not "G2M", so a whole phase
    counts as zero and reads as a biological absence rather than a naming
    difference.
    """
    t = "".join(ch for ch in str(v).upper() if ch.isalnum())
    if t in ("G0G1", "G1", "G0"):
        return "G1"
    if t == "S":
        return "S"
    if t in ("G2M", "G2", "M"):
        return "G2M"
    return np.nan


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True,
                   help="annotated object carrying phase / S_score / G2M_score")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--uninfected", default="JW18DOX-Ctrl",
                   help="condition treated as the uninfected baseline for the "
                        "reference and for the titer correlations")
    p.add_argument("--infected-prefix", default="JW18wMel",
                   help="condition prefix marking Wolbachia-carrying libraries")
    p.add_argument("--uninfected-prefix", default="JW18DOX",
                   help="condition prefix marking tetracycline-cleared libraries")
    p.add_argument("--t2g", default=None,
                   help="kb transcripts_to_genes.txt, to map FlyBase symbols in "
                        "the DDR sets onto the identifiers in var_names")
    p.add_argument("--platform", default="pipseq",
                   help="restrict to one platform; 'all' to pool")
    p.add_argument("--phase-col", default="phase",
                   help="obs column holding the phase. Defaults to the "
                        "marker-based 'phase' from score_genes_cell_cycle, "
                        "which covers every cell. The Cyclum stage columns "
                        "are set on the reference only, so using one makes "
                        "every query fraction zero.")
    p.add_argument("--min-cells", type=int, default=50,
                   help="libraries with fewer cells are dropped")
    for k in ("condition", "platform", "replicate", "titer", "timepoint"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def library_key(obs, cols):
    rep = obs[cols["replicate"]].astype(str) if "replicate" in cols else "1"
    return obs[cols["condition"]].astype(str) + "|" + rep


def phase_fractions(obs, cols):
    """One row per library: the share of its cells in each phase."""
    rows = []
    for lib, g in obs.groupby("_library", observed=True):
        n = len(g)
        counts = g["_phase"].value_counts()
        row = {"library": lib,
               "condition": g[cols["condition"]].astype(str).iloc[0],
               "n_cells": n}
        if "timepoint" in cols:
            row["timepoint"] = g[cols["timepoint"]].iloc[0]
        for ph in PHASES:
            row[f"frac_{ph}"] = float(counts.get(ph, 0)) / n
        rows.append(row)
    return pd.DataFrame(rows)


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata, ["condition", "platform", "replicate", "phase", "titer", "timepoint"],
        {**{k: getattr(args, f"{k}_col") for k in
            ("condition", "platform", "replicate", "titer", "timepoint")},
         "phase": args.phase_col if args.phase_col in adata.obs else None},
        optional=("timepoint", "replicate"),
    )
    log.info("obs columns: %s", cols)

    if args.platform.lower() != "all" and "platform" in cols:
        keep = adata.obs[cols["platform"]].astype(str).str.contains(
            args.platform, case=False)
        adata = adata[keep].copy()
        log.info("restricted to %s: %d cells", args.platform, adata.n_obs)

    have = [c for c in ("S_score", "G2M_score") if c in adata.obs]
    if cols.get("phase") is None or not have:
        bail("no marker-based cell cycle in this object: need a phase column "
             f"and S_score / G2M_score. Present: {sorted(adata.obs.columns)}",
             [out / n for n in OUTPUTS])

    adata.obs["_library"] = library_key(adata.obs, cols)
    sizes = adata.obs["_library"].value_counts()
    small = sizes[sizes < args.min_cells].index.tolist()
    if small:
        log.warning("dropping %d libraries under %d cells: %s",
                    len(small), args.min_cells, small)
        adata = adata[~adata.obs["_library"].isin(small)].copy()

    adata.obs["_phase"] = [canonical_phase(v) for v in adata.obs[cols["phase"]]]
    obs = adata.obs
    log.info("phase column %r, raw values %s", cols["phase"],
             sorted(map(str, adata.obs[cols["phase"]].unique()))[:8])
    log.info("after canonicalising: %s",
             obs["_phase"].value_counts(dropna=False).to_dict())
    # Report every phase-like column, so one that labels the reference but not
    # the query is obvious instead of silently zeroing the query fractions.
    for c in ("phase", "cyclum_stage", "cc_stage"):
        if c in obs:
            lab = int(pd.Series([canonical_phase(v) for v in obs[c]]).notna().sum())
            log.info("  candidate %-13s labels %d/%d cells", c, lab, len(obs))
    n_lab = int(obs["_phase"].notna().sum())
    if n_lab < 0.5 * len(obs):
        bail(f"only {n_lab} of {len(obs)} cells carry a usable phase in "
             f"{cols['phase']!r}. A column that labels the reference but not "
             f"the query makes every query fraction zero. Pass --phase-col "
             f"with a column that covers all cells.",
             [out / n for n in OUTPUTS])

    # ── 1. phase composition per library ─────────────────────────────────────
    per_lib = phase_fractions(obs, cols)
    if per_lib.empty:
        bail("no library had enough cells", [out / n for n in OUTPUTS])

    # ── 2. phase by role, with every contrast stated ─────────────────────────
    # Three roles, never pooled:
    #   infected            JW18wMel-*     carries Wolbachia
    #   uninfected_baseline JW18DOX-Ctrl   cleared, untreated; the reference
    #   uninfected_treated  JW18DOX-<x>    cleared but treated (e.g. SV-D1).
    #                                      Reported on its own. Folding it into
    #                                      "uninfected" hides the treatment
    #                                      effect; calling it infected inverts
    #                                      the comparison outright.
    # Contrasts are built from condition pairs and each row says what it asks,
    # so no group spans more than one condition.
    cond = per_lib.condition.astype(str)
    ip, up = args.infected_prefix, args.uninfected_prefix
    base = args.uninfected

    def role_of(c):
        if c.startswith(ip):
            return "infected"
        if c == base:
            return "uninfected_baseline"
        if c.startswith(up):
            return "uninfected_treated"
        return "unassigned"

    per_lib = per_lib.assign(role=[role_of(c) for c in cond])
    per_lib = per_lib.assign(stratum=cond.str.replace(
        rf"^({ip}|{up})-?", "", regex=True).replace("", "Ctrl"))
    write_table(per_lib, out / "phase_by_library.csv")

    for r, g in per_lib.groupby("role", observed=True):
        log.info("role %-20s %2d libraries: %s", r, len(g),
                 sorted(g.condition.unique()))
    if (per_lib.role == "unassigned").any():
        log.warning("conditions matching neither prefix, left out of every "
                    "contrast: %s",
                    sorted(per_lib.loc[per_lib.role == "unassigned", "condition"].unique()))

    by_cond = {c: g for c, g in per_lib.groupby("condition", observed=True)}
    inf_conds = sorted(c for c in by_cond if c.startswith(ip))
    trt_conds = sorted(c for c in by_cond
                       if c.startswith(up) and c != base)

    contrasts = []
    # a) what the treatment alone does, in cleared cells
    for c in trt_conds:
        contrasts.append(("treatment_only", c, base,
                          "effect of the treatment with no Wolbachia present"))
    # b) infection, matched on treatment where a partner exists
    for c in inf_conds:
        stratum = c[len(ip):].lstrip("-") or "Ctrl"
        partner = next((d for d in by_cond
                        if d.startswith(up)
                        and (d[len(up):].lstrip("-") or "Ctrl") == stratum), None)
        if partner is not None:
            contrasts.append((
                "infection_matched", c, partner,
                "infection with the treatment held constant"
                if partner != base else
                "infection in untreated cells; the primary contrast"))
        else:
            contrasts.append((
                "infection_unmatched", c, base,
                f"no cleared partner for stratum {stratum!r}; infection and "
                f"treatment are confounded in this row"))

    rows = []
    for kind, c_test, c_ref, question in contrasts:
        gt, gr = by_cond[c_test], by_cond[c_ref]
        for ph in PHASES:
            col = f"frac_{ph}"
            a, b = gr[col].to_numpy(float), gt[col].to_numpy(float)
            row = {"contrast": kind, "phase": ph,
                   "test_condition": c_test, "reference_condition": c_ref,
                   "question": question,
                   "n_test_libraries": len(b), "n_reference_libraries": len(a),
                   "mean_reference": float(np.mean(a)),
                   "mean_test": float(np.mean(b)),
                   "difference": float(np.mean(b) - np.mean(a)),
                   "min_library_n_cells": int(min(gt.n_cells.min(),
                                                  gr.n_cells.min()))}
            if len(a) >= 3 and len(b) >= 3:
                u = stats.mannwhitneyu(a, b, alternative="two-sided")
                row["mannwhitney_u"] = float(u.statistic)
                row["p_value"] = float(u.pvalue)
            else:
                row["mannwhitney_u"] = row["p_value"] = np.nan
                row["note"] = (f"too few libraries to test ({len(a)}v{len(b)}); "
                               f"judge by the difference, by the smallest "
                               f"library, and by whether the other kit agrees")
            rows.append(row)
    df_phase = pd.DataFrame(rows)
    df_phase["is_primary"] = (df_phase.test_condition.eq(f"{ip}-Ctrl")
                              & df_phase.reference_condition.eq(base))
    write_table(df_phase, out / "phase_infected_vs_uninfected.csv")

    # Composition of every condition, so the arms with no partner are still
    # visible without being forced into a contrast.
    comp = (per_lib.groupby(["role", "condition"], observed=True)
            .agg(n_libraries=("n_cells", "size"), n_cells=("n_cells", "sum"),
                 **{f"mean_frac_{ph}": (f"frac_{ph}", "mean") for ph in PHASES},
                 **{f"sd_frac_{ph}": (f"frac_{ph}", "std") for ph in PHASES})
            .reset_index())
    write_table(comp, out / "phase_by_condition.csv")

    # ── 3. cell cycle score against titer, within infected libraries ─────────
    # One correlation per library, then ask whether those correlations are
    # consistently away from zero. Pooling cells instead would treat every
    # cell as an independent observation, which they are not.
    tit = cols.get("titer")
    rows = []
    if tit:
        t_all = obs[tit].astype(float)
        lg = obs["log10_wolbachia_titer"].astype(float) \
            if "log10_wolbachia_titer" in obs else np.log10(t_all.where(t_all > 0))
        for lib, g in obs.groupby("_library", observed=True):
            c0 = g[cols["condition"]].astype(str).iloc[0]
            if not c0.startswith(args.infected_prefix):
                continue  # titer is undefined in cleared libraries
            x = lg.loc[g.index].to_numpy(float)
            ok = np.isfinite(x)
            if ok.sum() < 30:
                continue
            for score in have:
                y = g[score].to_numpy(float)[ok]
                rho, p = stats.spearmanr(x[ok], y)
                rows.append({"library": lib, "score": score,
                             "n_cells_with_titer": int(ok.sum()),
                             "spearman_rho": float(rho), "p_value": float(p)})
    df_rho = pd.DataFrame(rows)
    if not df_rho.empty:
        summary = []
        for score, g in df_rho.groupby("score"):
            r = g.spearman_rho.to_numpy(float)
            r = r[np.isfinite(r)]
            row = {"library": "ALL", "score": score, "n_cells_with_titer": len(r),
                   "spearman_rho": float(np.median(r)), "p_value": np.nan}
            if len(r) >= 5 and not np.allclose(r, 0):
                w = stats.wilcoxon(r)
                row["p_value"] = float(w.pvalue)
            row["note"] = "median of the per-library rho, Wilcoxon against zero"
            summary.append(row)
        df_rho = pd.concat([df_rho, pd.DataFrame(summary)], ignore_index=True)
    write_table(df_rho, out / "score_vs_titer_by_library.csv")

    # ── 4. DDR gene sets by phase ────────────────────────────────────────────
    rows = []
    src = adata.raw.to_adata() if adata.raw is not None else adata
    # The sets are FlyBase symbols; var_names here are FBgn identifiers, so a
    # direct membership test finds nothing. Map them the way
    # ddr_gene_dynamics.py already does.
    symbol_map = load_symbol_map(args.t2g)
    if not symbol_map and not any(g in set(src.var_names)
                                  for gs in DEFAULT_GENE_SETS.values() for g in gs):
        log.warning("no --t2g given and no set member matches var_names "
                    "(first: %s); DDR sets cannot be scored",
                    list(src.var_names[:3]))
    for name, genes in DEFAULT_GENE_SETS.items():
        present, missing = resolve_genes(genes, src.var_names, symbol_map)
        log.info("DDR set %-26s %2d/%2d present%s", name, len(present), len(genes),
                 f", missing {missing}" if missing else "")
        if len(present) < 3:
            rows.append({"gene_set": name, "n_genes_present": len(present),
                         "n_genes_in_set": len(genes),
                         "missing_genes": ";".join(missing),
                         "note": "too few genes present to score"})
            continue
        tmp = src.copy()
        sc.tl.score_genes(tmp, present, score_name="_s")
        d = pd.DataFrame({"score": tmp.obs["_s"].to_numpy(float),
                          "phase": obs["_phase"].to_numpy(),
                          "condition": obs[cols["condition"]].astype(str).to_numpy(),
                          "library": obs["_library"].to_numpy()})
        for (ph, cond), g in d.groupby(["phase", "condition"], observed=True):
            rows.append({"gene_set": name, "n_genes_present": len(present),
                         "n_genes_in_set": len(genes),
                         "missing_genes": ";".join(missing),
                         "phase": ph, "condition": cond, "n_cells": len(g),
                         "mean_score": float(g.score.mean()),
                         "median_score": float(g.score.median())})
    write_table(pd.DataFrame(rows), out / "ddr_by_phase.csv")

    # ── 5. confounds: depth and doublets against phase ───────────────────────
    # G2/M cells hold about twice the RNA of G1 cells, so a UMI floor and a
    # doublet caller both act on them first. If the G2/M share tracks either,
    # the cell cycle result is about filtering, not biology.
    rows = []
    depth = "n_counts" if "n_counts" in obs else ("total_counts" if "total_counts" in obs else None)
    for ph, g in obs.groupby(obs["_phase"].fillna("unlabelled"), observed=True):
        row = {"phase": ph, "n_cells": len(g)}
        if depth:
            row["median_depth"] = float(np.median(g[depth].astype(float)))
        if "predicted_doublet" in obs:
            row["doublet_rate"] = float(np.mean(g["predicted_doublet"].astype(bool)))
        rows.append(row)
    conf = pd.DataFrame(rows)
    if depth and len(conf) > 1 and "median_depth" in conf:
        g1 = conf.loc[conf.phase == "G1", "median_depth"]
        g2 = conf.loc[conf.phase == "G2M", "median_depth"]
        if len(g1) and len(g2):
            log.info("median depth G2M / G1 = %.2f (about 2 is the expected "
                     "RNA content difference, not a defect)",
                     float(g2.iloc[0]) / max(float(g1.iloc[0]), 1))
    # does the G2/M share track depth across libraries?
    if depth:
        per_lib_depth = obs.groupby("_library", observed=True)[depth].median()
        m = per_lib.set_index("library").join(per_lib_depth.rename("median_depth"))
        if len(m) >= 5:
            rho, p = stats.spearmanr(m["median_depth"], m["frac_G2M"])
            conf = pd.concat([conf, pd.DataFrame([{
                "phase": "ACROSS_LIBRARIES", "n_cells": len(m),
                "spearman_depth_vs_fracG2M": float(rho), "p_value": float(p),
                "note": "a strong positive rho means the G2/M share follows "
                        "sequencing depth, not infection"}])], ignore_index=True)
    write_table(conf, out / "cell_cycle_confounds.csv")

    # ── figure ───────────────────────────────────────────────────────────────
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.8), layout="constrained")
    order = sorted(per_lib.condition.unique())
    x = np.arange(len(order))
    bottom = np.zeros(len(order))
    for ph, c in zip(PHASES, ("#4E9B57", "#E0A458", "#1B5E20")):
        v = [per_lib.loc[per_lib.condition == o, f"frac_{ph}"].mean() for o in order]
        axes[0].bar(x, v, bottom=bottom, label=ph, color=c,
                    edgecolor="#222222", linewidth=0.6)
        bottom += np.asarray(v, float)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels(order, rotation=45, ha="right", fontsize=7)
    axes[0].set_ylabel("Fraction of cells"); axes[0].set_title("Phase by condition")
    axes[0].legend(frameon=False, fontsize=7)

    if not df_rho.empty:
        d = df_rho[df_rho.library != "ALL"]
        for i, score in enumerate(sorted(d.score.unique())):
            v = d.loc[d.score == score, "spearman_rho"].to_numpy(float)
            axes[1].scatter(np.full(len(v), i) + np.random.uniform(-.08, .08, len(v)),
                            v, s=20, facecolor="white", edgecolor="#222222")
            axes[1].hlines(np.median(v), i - .2, i + .2, color="#1B5E20", linewidth=2)
        axes[1].axhline(0, color="#999999", linewidth=0.8)
        axes[1].set_xticks(range(len(sorted(d.score.unique()))))
        axes[1].set_xticklabels(sorted(d.score.unique()), fontsize=8)
        axes[1].set_ylabel("Spearman rho vs log10 titer")
    axes[1].set_title("Cell cycle score against titer\n(one point per library)")

    if depth:
        m = per_lib.set_index("library").join(
            obs.groupby("_library", observed=True)[depth].median().rename("median_depth"))
        axes[2].scatter(m["median_depth"], m["frac_G2M"], s=22,
                        facecolor="white", edgecolor="#222222")
        axes[2].set_xlabel("Median UMIs per cell"); axes[2].set_ylabel("G2/M fraction")
    axes[2].set_title("Confound check")
    fig.savefig(out / "cell_cycle_markers.pdf")
    plt.close(fig)
    log.info("wrote %s", out / "cell_cycle_markers.pdf")


if __name__ == "__main__":
    guard(main, OUTPUTS)
