#!/usr/bin/env python3
"""Repeat the titer-to-cell-state associations within each platform separately.

Addresses Reviewer 3 major comment 2: "I am concerned that the
cluster-associated differences reported in Table S6 could partly reflect
sequencing platform rather than biological variation in infection burden...
the principal associations between titer and cell state should be evaluated
within each platform, particularly within the PIPseq dataset used for the
longitudinal study."

Harmony corrects the embedding for platform, but the titer values are
computed from raw counts and are not corrected by it, so a platform effect on
titer propagates into any cluster-titer association. The only way to show it
does not drive the result is to repeat the test within one platform.

Runs, within each platform and then pooled:
  - Kruskal-Wallis of titer across clusters, with epsilon-squared effect size
  - per-cluster titer summary
  - Spearman of titer against pseudotime, where pseudotime is present
  - cell-cycle phase occupancy across titer quartiles, with quartile edges
    computed within platform so they are not set by the other platform's
    distribution

The pooled result is reported alongside so the two can be compared directly in
the response to reviewers.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import stats

from revision_common import guard, log, resolve_obs, resolve_many, setup_logging, write_table



OUTPUTS = ["within_platform_summary.csv", "within_platform_titer_by_cluster.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--pseudotime-col", default="sceptic_pseudotime")
    p.add_argument("--n-quantiles", type=int, default=4)
    p.add_argument("--infected-only-quantiles", action="store_true", default=True,
                   help="compute quartile edges among titer-positive cells, "
                        "so uninfected cells form their own group rather than "
                        "filling Q1 (matches the manuscript's Figure 2G)")
    for k in ("titer", "condition", "platform", "cluster", "phase", "replicate"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def epsilon_squared(groups):
    """Effect size for Kruskal-Wallis: H / ((n^2 - 1)/(n + 1))."""
    vals = [g for g in groups if len(g) > 0]
    n = sum(len(g) for g in vals)
    if len(vals) < 2 or n < 3:
        return np.nan, np.nan, np.nan
    h, p = stats.kruskal(*vals)
    eps = h / ((n ** 2 - 1) / (n + 1))
    return h, p, eps


def titer_by_cluster(df, titer, cluster):
    rows = []
    for clus, g in df.groupby(cluster, observed=True):
        t = g[titer].to_numpy(float)
        rows.append({
            "cluster": clus, "n_cells": len(g),
            "mean_titer": t.mean(), "median_titer": float(np.median(t)),
            "sd_titer": t.std(ddof=1) if len(t) > 1 else np.nan,
            "frac_positive": float((t > 0).mean()),
        })
    return pd.DataFrame(rows).sort_values("median_titer", ascending=False)


def quantile_phase(df, titer, phase, n_q, infected_only):
    """Phase occupancy across titer quantiles, edges computed on this subset."""
    d = df[[titer, phase]].copy()
    pos = d[titer] > 0
    if infected_only:
        edges = np.quantile(d.loc[pos, titer], np.linspace(0, 1, n_q + 1)) \
            if pos.sum() >= n_q else None
    else:
        edges = np.quantile(d[titer], np.linspace(0, 1, n_q + 1))
    if edges is None:
        return pd.DataFrame(), pd.DataFrame()
    edges = np.unique(edges)
    labels = [f"Q{i+1}" for i in range(len(edges) - 1)]
    d["bin"] = "uninfected (0)"
    d.loc[pos, "bin"] = pd.cut(d.loc[pos, titer], bins=edges, labels=labels,
                               include_lowest=True).astype(str)
    occ = pd.crosstab(d["bin"], d[phase], normalize="index") * 100
    occ = occ.reset_index()
    edge_tab = pd.DataFrame({
        "bin": labels,
        "lower": edges[:-1],
        "upper": edges[1:],
        "n_cells": [int(((d[titer] > lo if i else d[titer] >= lo) & (d[titer] <= hi)).sum())
                    for i, (lo, hi) in enumerate(zip(edges[:-1], edges[1:]))],
    })
    return occ, edge_tab


def analyse(df, cols, pt_col, n_q, infected_only, label):
    titer, cluster, phase = cols["titer"], cols["cluster"], cols["phase"]
    res = {"stratum": label, "n_cells": len(df)}

    groups = [g[titer].to_numpy(float) for _, g in df.groupby(cluster, observed=True)]
    h, p, eps = epsilon_squared(groups)
    res.update(kruskal_H=h, kruskal_p=p, epsilon_squared=eps,
               n_clusters=len([g for g in groups if len(g)]))

    if pt_col and pt_col in df:
        ok = np.isfinite(df[titer]) & np.isfinite(df[pt_col])
        if ok.sum() >= 3:
            sr = stats.spearmanr(df.loc[ok, titer], df.loc[ok, pt_col])
            res.update(titer_pseudotime_rho=sr.statistic,
                       titer_pseudotime_p=sr.pvalue,
                       n_pseudotime=int(ok.sum()))

    per_cluster = titer_by_cluster(df, titer, cluster).assign(stratum=label)
    occ, edges = quantile_phase(df, titer, phase, n_q, infected_only)
    if not occ.empty:
        occ = occ.assign(stratum=label)
        edges = edges.assign(stratum=label)
    return res, per_cluster, occ, edges


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata, ["titer", "condition", "platform", "cluster", "phase", "replicate"],
        {k: getattr(args, f"{k}_col") for k in
         ("titer", "condition", "platform", "cluster", "phase", "replicate")},
    )
    log.info("obs columns: %s", cols)

    keep = list(cols.values())
    pt_col = args.pseudotime_col if args.pseudotime_col in adata.obs else None
    if pt_col:
        keep.append(pt_col)
    else:
        log.warning("pseudotime column %r absent; skipping the titer-pseudotime "
                    "correlation", args.pseudotime_col)
    df = adata.obs[keep].copy()

    summaries, clusters, occs, edges = [], [], [], []
    for platform, g in df.groupby(cols["platform"], observed=True):
        r, c, o, e = analyse(g, cols, pt_col, args.n_quantiles,
                             args.infected_only_quantiles, str(platform))
        summaries.append(r); clusters.append(c)
        if not o.empty:
            occs.append(o); edges.append(e)
    r, c, o, e = analyse(df, cols, pt_col, args.n_quantiles,
                         args.infected_only_quantiles, "pooled")
    summaries.append(r); clusters.append(c)
    if not o.empty:
        occs.append(o); edges.append(e)

    write_table(pd.DataFrame(summaries), out / "within_platform_summary.csv")
    write_table(pd.concat(clusters, ignore_index=True),
                out / "within_platform_titer_by_cluster.csv")
    if occs:
        write_table(pd.concat(occs, ignore_index=True),
                    out / "within_platform_phase_by_quantile.csv")
        write_table(pd.concat(edges, ignore_index=True),
                    out / "within_platform_quantile_edges.csv")

    tab = pd.DataFrame(summaries)
    log.info("titer-cluster association by platform:\n%s",
             tab[["stratum", "n_cells", "epsilon_squared", "kruskal_p"]]
             .to_string(index=False))
    print(tab.to_string(index=False))
    log.info("Report epsilon-squared, not the Kruskal p-value: with ~89,000 "
             "cells the p-value is uninformative and the per-cell unit of "
             "analysis is itself contested (Reviewer 1 major comment 2).")


if __name__ == "__main__":
    guard(main, OUTPUTS)
