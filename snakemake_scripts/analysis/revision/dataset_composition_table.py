#!/usr/bin/env python3
"""Build the analysis-by-dataset composition table Reviewer 3 asks for.

Reviewer 3 major comment 2: "Please specify which datasets contribute to each
analysis and show the composition of the relevant clusters by platform,
biological condition, timepoint, and replicate."

Emits two tables:

  dataset_inventory.csv  - one row per library: condition, platform,
                           replicate, timepoint, cell count, mean titer.
                           This is the table that belongs in the supplement
                           as the first item a reader checks.

  cluster_composition.csv - one row per cluster x platform x condition x
                           replicate, with counts and the share of the
                           cluster and of the condition. The manuscript
                           currently alternates between those two
                           denominators without saying which is which
                           (Reviewer 1, minor), so both are reported with
                           explicit column names.

Also writes a per-cluster dominance summary naming the majority condition and
its share, which is the sentence the Results make about each cluster, so the
numbers in the text can be checked against it directly.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import pandas as pd

from revision_common import guard, log, resolve_many, setup_logging, write_table



OUTPUTS = ["dataset_inventory.csv", "cluster_composition.csv", "cluster_dominance.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--pseudotime-col", default="sceptic_pseudotime")
    for k in ("titer", "condition", "platform", "cluster", "replicate", "phase"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata, ["titer", "condition", "platform", "cluster", "replicate", "phase"],
        {k: getattr(args, f"{k}_col") for k in
         ("titer", "condition", "platform", "cluster", "replicate", "phase")},
    )
    obs = adata.obs
    agg = {"n_cells": (cols["condition"], "size"),
           "mean_titer": (cols["titer"], "mean"),
           "median_titer": (cols["titer"], "median")}
    if args.pseudotime_col in obs:
        agg["median_pseudotime"] = (args.pseudotime_col, "median")

    inventory = (obs.groupby([cols["condition"], cols["platform"], cols["replicate"]],
                             observed=True).agg(**agg).reset_index())
    inventory.columns = ["condition", "platform", "replicate"] + \
        list(inventory.columns[3:])
    write_table(inventory, out / "dataset_inventory.csv")
    log.info("%d libraries across %d conditions and %d platforms",
             len(inventory), inventory.condition.nunique(),
             inventory.platform.nunique())

    comp = (obs.groupby([cols["cluster"], cols["platform"], cols["condition"],
                         cols["replicate"]], observed=True)
            .size().reset_index(name="n_cells"))
    comp.columns = ["cluster", "platform", "condition", "replicate", "n_cells"]
    comp["pct_of_cluster"] = 100 * comp.n_cells / comp.groupby("cluster").n_cells.transform("sum")
    comp["pct_of_condition"] = 100 * comp.n_cells / comp.groupby("condition").n_cells.transform("sum")
    write_table(comp, out / "cluster_composition.csv")

    # Per-cluster dominance, the claim the Results make about each cluster.
    by_cond = (comp.groupby(["cluster", "condition"], observed=True).n_cells.sum()
               .reset_index())
    by_cond["pct_of_cluster"] = 100 * by_cond.n_cells / \
        by_cond.groupby("cluster").n_cells.transform("sum")
    dom = (by_cond.sort_values("pct_of_cluster", ascending=False)
           .groupby("cluster", observed=True).head(1)
           .rename(columns={"condition": "majority_condition",
                            "pct_of_cluster": "pct_of_cluster_majority",
                            "n_cells": "n_cells_majority"}))
    totals = comp.groupby("cluster", observed=True).n_cells.sum().rename("n_cells_total")
    plat = (comp.groupby(["cluster", "platform"], observed=True).n_cells.sum()
            .unstack(fill_value=0))
    plat = 100 * plat.div(plat.sum(axis=1), axis=0)
    plat.columns = [f"pct_{c}" for c in plat.columns]
    titer = obs.groupby(cols["cluster"], observed=True)[cols["titer"]].median() \
        .rename("median_titer")
    dom = (dom.set_index("cluster").join(totals).join(plat).join(titer)
           .reset_index().sort_values("cluster"))
    write_table(dom, out / "cluster_dominance.csv")
    print(dom.to_string(index=False))
    log.info("Check every cluster number in the Results against "
             "cluster_dominance.csv: the manuscript currently calls cluster 3 "
             "the D56 cluster (it is 4) and calls cluster 9 stably infected "
             "(it is the D7 cluster).")


if __name__ == "__main__":
    guard(main, OUTPUTS)
