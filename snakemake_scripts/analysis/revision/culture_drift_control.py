#!/usr/bin/env python3
"""Quantify culture drift between the pilot libraries and the post-thaw
libraries, using the stable control lines as the internal control.

Addresses Reviewer 1 major comment 1: "Time is confounded with culture drift
and batch... a change across time cannot be attributed to colonization without
Wolbachia-free cells sampled at the same timepoints."

A parallel time-matched arm does not exist and cannot be produced on this
timescale. What does exist is the stable JW18DOX-Ctrl and JW18wMel-Ctrl lines
sampled in the pilot run and again after the cells were thawed. Those lines
received no experimental treatment between the two samplings, so the
difference between them is an upper bound on drift plus batch over that
interval. If that bound is small relative to the infection effect, the
attribution of the time-course changes to colonisation is defensible, and the
number can be stated in the rebuttal rather than argued.

The comparison must be made within one platform. The pilot carried both 10X
and PIPseq while the time course is PIPseq only, so pooling would confound
drift with platform, which is the mistake Reviewer 3 warns about.

Reports, per control line:
  - pseudobulk Spearman and Pearson between batches, over HVGs
  - number of genes differing between batches at a given fold-change cut
  - the same statistics for infected vs uninfected within a batch, which is
    the effect size that drift has to be compared against
  - cluster-proportion divergence (Jensen-Shannon) between batches
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats
from scipy.spatial.distance import jensenshannon

from revision_common import guard, bail, log, resolve_many, setup_logging, write_table



OUTPUTS = ["culture_drift_summary.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True)
    p.add_argument("--output-dir", required=True)
    p.add_argument("--batch-col", default=None,
                   help="obs column separating pilot from post-thaw. If absent, "
                        "supply --pilot-replicates to define it")
    p.add_argument("--pilot-replicates", default=None,
                   help="comma-separated replicate labels belonging to the "
                        "pilot run, e.g. '1,2'")
    p.add_argument("--platform", default="PIPseq")
    p.add_argument("--control-conditions", default="JW18DOX-Ctrl,JW18wMel-Ctrl")
    p.add_argument("--lfc-threshold", type=float, default=1.0)
    for k in ("condition", "platform", "cluster", "replicate"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def pseudobulk(adata, mask):
    src = adata.raw.to_adata() if adata.raw is not None else adata
    X = src[mask].X
    X = X.toarray() if sp.issparse(X) else np.asarray(X)
    return pd.Series(np.asarray(X.mean(axis=0)).ravel(), index=src.var_names)


def compare_profiles(a, b, label, lfc_threshold):
    shared = a.index.intersection(b.index)
    a, b = a[shared], b[shared]
    expressed = (a > 0) | (b > 0)
    a, b = a[expressed], b[expressed]
    lfc = np.log2((b + 1e-9) / (a + 1e-9))
    return {
        "comparison": label,
        "n_genes": int(len(a)),
        "spearman_rho": stats.spearmanr(a, b).statistic,
        "pearson_r": stats.pearsonr(a, b).statistic,
        "median_abs_lfc": float(np.median(np.abs(lfc))),
        f"n_genes_abs_lfc_gt_{lfc_threshold}": int((np.abs(lfc) > lfc_threshold).sum()),
        f"frac_genes_abs_lfc_gt_{lfc_threshold}": float((np.abs(lfc) > lfc_threshold).mean()),
    }


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata, ["condition", "platform", "cluster", "replicate"],
        {k: getattr(args, f"{k}_col") for k in
         ("condition", "platform", "cluster", "replicate")},
    )
    if args.platform.lower() != "all":
        keep = adata.obs[cols["platform"]].astype(str).str.contains(
            args.platform, case=False)
        adata = adata[keep].copy()
        log.info("restricted to %s: %d cells", args.platform, adata.n_obs)

    controls = [c.strip() for c in args.control_conditions.split(",")]
    adata = adata[adata.obs[cols["condition"]].astype(str).isin(controls)].copy()
    log.info("restricted to control conditions %s: %d cells", controls, adata.n_obs)
    if not adata.n_obs:
        bail(f"none of {controls} present in the object", [out / n for n in OUTPUTS])

    if args.batch_col and args.batch_col in adata.obs:
        batch = adata.obs[args.batch_col].astype(str)
    elif args.pilot_replicates:
        pilot = {r.strip() for r in args.pilot_replicates.split(",")}
        batch = np.where(adata.obs[cols["replicate"]].astype(str).isin(pilot),
                         "pilot", "post_thaw")
        batch = pd.Series(batch, index=adata.obs_names)
    else:
        bail(  # cannot separate the batches
            "Cannot separate pilot from post-thaw libraries. Pass "
            "--batch-col if the object carries a run label, or "
            "--pilot-replicates with the replicate labels from the pilot run. "
            f"Replicate values present: "
            f"{sorted(adata.obs[cols['replicate']].astype(str).unique())}",
            [out / n for n in OUTPUTS])
    adata.obs["_batch"] = batch.values
    log.info("batch sizes: %s", adata.obs._batch.value_counts().to_dict())
    if adata.obs._batch.nunique() < 2:
        bail("only one batch after filtering; nothing to compare", [out / n for n in OUTPUTS])

    rows, jsd_rows = [], []

    for cond in controls:
        m_cond = (adata.obs[cols["condition"]].astype(str) == cond).to_numpy()
        if not m_cond.any():
            log.warning("condition %s absent; skipping", cond)
            continue
        profiles = {}
        for b in sorted(adata.obs._batch.unique()):
            m = m_cond & (adata.obs._batch == b).to_numpy()
            if m.sum() < 50:
                log.warning("%s / %s has only %d cells; skipping", cond, b, m.sum())
                continue
            profiles[b] = pseudobulk(adata, m)
        if len(profiles) == 2:
            (b1, p1), (b2, p2) = sorted(profiles.items())
            rows.append(compare_profiles(p1, p2, f"drift: {cond} {b1} vs {b2}",
                                         args.lfc_threshold))
            prop = {}
            for b, m in [(b1, m_cond & (adata.obs._batch == b1).to_numpy()),
                         (b2, m_cond & (adata.obs._batch == b2).to_numpy())]:
                prop[b] = (adata.obs.loc[m, cols["cluster"]]
                           .value_counts(normalize=True).sort_index())
            idx = prop[b1].index.union(prop[b2].index)
            jsd_rows.append({
                "condition": cond, "batch_a": b1, "batch_b": b2,
                "jensen_shannon": float(jensenshannon(
                    prop[b1].reindex(idx, fill_value=0),
                    prop[b2].reindex(idx, fill_value=0), base=2)),
            })

    # The yardstick: infected vs uninfected within each batch.
    if len(controls) >= 2:
        for b in sorted(adata.obs._batch.unique()):
            mb = (adata.obs._batch == b).to_numpy()
            prof = {}
            for cond in controls:
                m = mb & (adata.obs[cols["condition"]].astype(str) == cond).to_numpy()
                if m.sum() >= 50:
                    prof[cond] = pseudobulk(adata, m)
            if len(prof) == 2:
                (c1, p1), (c2, p2) = list(prof.items())
                rows.append(compare_profiles(
                    p1, p2, f"infection effect: {c1} vs {c2} within {b}",
                    args.lfc_threshold))

    res = pd.DataFrame(rows)
    write_table(res, out / "culture_drift_summary.csv")
    if jsd_rows:
        write_table(pd.DataFrame(jsd_rows), out / "culture_drift_cluster_jsd.csv")

    if not res.empty:
        print(res.to_string(index=False))
        drift = res[res.comparison.str.startswith("drift")]
        effect = res[res.comparison.str.startswith("infection")]
        if not drift.empty and not effect.empty:
            col = f"frac_genes_abs_lfc_gt_{args.lfc_threshold}"
            log.info("drift affects %.1f%% of genes; the infection contrast "
                     "affects %.1f%%. Report this ratio in the response to "
                     "Reviewer 1 major comment 1.",
                     100 * drift[col].max(), 100 * effect[col].max())


if __name__ == "__main__":
    guard(main, OUTPUTS)
