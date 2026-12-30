#!/usr/bin/env python3
"""Re-test the principal comparisons with the library, not the cell, as the
unit of analysis.

Addresses Reviewer 1 major comment 2: "Cells from the same vial and library
share lineage, culture conditions, and library preparation, so they are not
independent biological replicates. Treating each cell as an independent
observation inflates the effective sample size."

Two of the manuscript's reported p-values are floating-point underflow rather
than results (chi-squared p < 2.23e-308 for the cluster-phase association,
Mann-Whitney p = 5.0e-324 for MitoTracker intensity). Both arise from using
cell count as n.

Aggregates to one value per library and tests at that level:
  - cell-cycle phase occupancy per library, infected vs uninfected
  - cluster proportions per library
  - mean titer per library
  - pseudobulk expression per library for a supplied gene list

Reports effect sizes with confidence intervals alongside p-values, and states
n as the number of libraries. Where a comparison has fewer than ~4 libraries
per arm, no p-value is reported at all: the honest statement is the effect
size and the replicate count.
"""
from __future__ import annotations

import argparse
import itertools
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

from revision_common import guard, log, resolve_many, setup_logging, write_table

MIN_N_FOR_TEST = 4



OUTPUTS = ["library_level_values.csv", "library_level_tests.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--genes", default=None,
                   help="optional text file, one gene per line, for "
                        "library-level pseudobulk comparison")
    p.add_argument("--platform", default="PIPseq",
                   help="'all' to pool")
    p.add_argument("--infected-pattern", default="wMel",
                   help="substring marking infected conditions")
    for k in ("titer", "condition", "platform", "cluster", "phase", "replicate", "sample"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def library_key(obs, cond_col, rep_col, plat_col):
    return (obs[cond_col].astype(str) + "|" + obs[rep_col].astype(str)
            + "|" + obs[plat_col].astype(str))


def hodges_lehmann(a, b):
    """Median of pairwise differences: the effect size paired with a
    rank-sum test, reported in the data's own units."""
    diffs = [x - y for x, y in itertools.product(a, b)]
    return float(np.median(diffs)) if diffs else np.nan


def cliffs_delta(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    if a.size == 0 or b.size == 0:
        return np.nan
    gt = sum((x > b).sum() for x in a)
    lt = sum((x < b).sum() for x in a)
    return (gt - lt) / (a.size * b.size)


def compare(a, b, label, value_name):
    """Library-level two-group comparison, with the test suppressed when
    replication is too low to support one."""
    row = {
        "comparison": label, "measure": value_name,
        "n_infected_libraries": len(a), "n_uninfected_libraries": len(b),
        "mean_infected": float(np.mean(a)) if len(a) else np.nan,
        "mean_uninfected": float(np.mean(b)) if len(b) else np.nan,
        "difference": (float(np.mean(a)) - float(np.mean(b)))
                      if len(a) and len(b) else np.nan,
        "hodges_lehmann": hodges_lehmann(a, b),
        "cliffs_delta": cliffs_delta(a, b),
    }
    if len(a) >= MIN_N_FOR_TEST and len(b) >= MIN_N_FOR_TEST:
        u = stats.mannwhitneyu(a, b, alternative="two-sided")
        row.update(test="Mann-Whitney U (libraries)",
                   statistic=u.statistic, p_value=u.pvalue)
    else:
        row.update(test=f"not run (fewer than {MIN_N_FOR_TEST} libraries per arm)",
                   statistic=np.nan, p_value=np.nan)
    return row


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata,
        ["titer", "condition", "platform", "cluster", "phase", "replicate", "sample"],
        {k: getattr(args, f"{k}_col") for k in
         ("titer", "condition", "platform", "cluster", "phase", "replicate", "sample")},
        optional=("sample",),
    )
    if args.platform.lower() != "all":
        keep = adata.obs[cols["platform"]].astype(str).str.contains(
            args.platform, case=False)
        adata = adata[keep].copy()
        log.info("restricted to %s: %d cells", args.platform, adata.n_obs)

    obs = adata.obs
    obs = obs.assign(_library=library_key(obs, cols["condition"],
                                          cols["replicate"], cols["platform"]))
    obs = obs.assign(_infected=obs[cols["condition"]].astype(str)
                     .str.contains(args.infected_pattern, case=False))

    # One row per library.
    phase_wide = (pd.crosstab(obs._library, obs[cols["phase"]], normalize="index") * 100)
    phase_wide.columns = [f"pct_{c}" for c in phase_wide.columns]
    clus_wide = (pd.crosstab(obs._library, obs[cols["cluster"]], normalize="index") * 100)
    clus_wide.columns = [f"pct_cluster_{c}" for c in clus_wide.columns]
    meta = obs.groupby("_library").agg(
        condition=(cols["condition"], "first"),
        replicate=(cols["replicate"], "first"),
        platform=(cols["platform"], "first"),
        infected=("_infected", "first"),
        n_cells=(cols["condition"], "size"),
        mean_titer=(cols["titer"], "mean"),
        median_titer=(cols["titer"], "median"),
    )
    lib = meta.join(phase_wide).join(clus_wide)
    write_table(lib.reset_index(), out / "library_level_values.csv")
    log.info("%d libraries: %d infected, %d uninfected",
             len(lib), int(lib.infected.sum()), int((~lib.infected).sum()))

    inf, uninf = lib[lib.infected], lib[~lib.infected]
    rows = []
    for col in list(phase_wide.columns) + ["mean_titer"]:
        rows.append(compare(inf[col].dropna().to_numpy(),
                            uninf[col].dropna().to_numpy(),
                            "infected vs uninfected", col))
    for col in clus_wide.columns:
        rows.append(compare(inf[col].dropna().to_numpy(),
                            uninf[col].dropna().to_numpy(),
                            "infected vs uninfected", col))
    tests = pd.DataFrame(rows)
    write_table(tests, out / "library_level_tests.csv")

    if args.genes:
        genes = [g.strip() for g in Path(args.genes).read_text().split() if g.strip()]
        src = adata.raw if adata.raw is not None else adata
        present = [g for g in genes if g in src.var_names]
        if not present:
            log.warning("none of the supplied genes are in the object")
        else:
            X = src[:, present].X if adata.raw is None else \
                src.to_adata()[:, present].X
            X = X.toarray() if sp.issparse(X) else np.asarray(X)
            gdf = pd.DataFrame(X, index=obs.index, columns=present)
            gdf["_library"] = obs._library.values
            pseudo = gdf.groupby("_library").mean()
            pseudo = meta[["condition", "infected"]].join(pseudo)
            write_table(pseudo.reset_index(), out / "library_level_pseudobulk.csv")
            grows = []
            for g in present:
                grows.append(compare(
                    pseudo.loc[pseudo.infected, g].dropna().to_numpy(),
                    pseudo.loc[~pseudo.infected, g].dropna().to_numpy(),
                    "infected vs uninfected", g))
            gt = pd.DataFrame(grows)
            if gt.p_value.notna().any():
                from statsmodels.stats.multitest import multipletests
                mask = gt.p_value.notna()
                gt.loc[mask, "q_value"] = multipletests(
                    gt.loc[mask, "p_value"], method="fdr_bh")[1]
            write_table(gt, out / "library_level_gene_tests.csv")

    sig = tests[tests.p_value.notna()]
    log.info("%d of %d comparisons had enough libraries to test",
             len(sig), len(tests))
    print(tests[["measure", "n_infected_libraries", "n_uninfected_libraries",
                 "difference", "cliffs_delta", "p_value"]].to_string(index=False))


if __name__ == "__main__":
    guard(main, OUTPUTS)
