#!/usr/bin/env python3
"""Transfer anchored cell-cycle phases from the uninfected reference onto the
query cells, by k nearest neighbours in the shared Harmony embedding.

Why
---
Cyclum fits its circular pseudotime on the uninfected reference only, so
cyclum_stage is set on reference cells and absent on every query cell. That is
by design: infection changes expression far more than the cell cycle does, so
letting infected cells into the fit would have them define the axis. The cost
is that the phases cannot be compared between infected and uninfected cells
until the labels reach the query.

integrate_by_ref.py already places reference and query cells in one Harmony
embedding and marks them in obs["dataset"]. This transfers the label across
that embedding and nothing more.

What it reports, and why you should read it before the result
-------------------------------------------------------------
kNN transfer assumes query cells lie on the reference manifold. Where they do
not, every neighbour is far away and the label is a guess wearing the
reference's clothes, which dilutes real differences towards the reference
composition. Two diagnostics are written rather than assumed:

  1. Leave-one-out accuracy among reference cells. A reference cell's label is
     predicted from other reference cells. This is the ceiling: the transfer
     cannot be better on query cells than it is here.
  2. Distance to the reference manifold. Each query cell's mean distance to its
     k reference neighbours is compared with the distribution of the same
     quantity among reference cells. Query cells beyond the reference 95th
     percentile are counted per condition. A condition with many such cells has
     its phases imputed, not measured.

Writes
------
  cc_transfer_qc.csv             LOO accuracy, per-class recall, off-manifold rates
  cc_transfer_by_condition.csv   per condition: n, off-manifold %, mean confidence
  cc_transfer_confusion.csv      leave-one-out confusion matrix on the reference
  <output h5ad>                  combined object with cc_phase on every cell
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors

from revision_common import bail, guard, log, setup_logging, write_table

OUTPUTS = [
    "cc_transfer_qc.csv",
    "cc_transfer_by_condition.csv",
    "cc_transfer_confusion.csv",
]

PHASES = ["G1", "S", "G2M"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True,
                   help="combined h5ad from integrate_by_ref.py "
                        "(reference + query, shared embedding)")
    p.add_argument("--output", required=True, help="h5ad to write")
    p.add_argument("--output-dir", required=True, help="where the QC tables go")
    p.add_argument("--embedding", default="X_pca_harmony",
                   help="obsm key holding the shared embedding; used only "
                        "when --cc-genes is not given")
    p.add_argument("--cc-genes", default=None,
                   help="file of cell-cycle gene ids, one per line. When "
                        "given, neighbours are found in a PCA of these genes "
                        "instead of the full embedding. The full embedding is "
                        "dominated by infection, so infected cells sit off the "
                        "uninfected manifold for reasons that have nothing to "
                        "do with the cell cycle, and kNN then has no honest "
                        "neighbour to copy from.")
    p.add_argument("--cc-n-pcs", type=int, default=15)
    p.add_argument("--label-col", default="cc_phase",
                   help="anchored phase column on the reference cells")
    p.add_argument("--dataset-col", default="dataset")
    p.add_argument("--reference-value", default="reference")
    p.add_argument("--condition-col", default="bio_condition")
    p.add_argument("-k", "--n-neighbors", type=int, default=15)
    p.add_argument("--off-manifold-percentile", type=float, default=95.0,
                   help="a query cell is off-manifold when its mean neighbour "
                        "distance exceeds this percentile of the reference's "
                        "own distances")
    p.add_argument("--min-confidence", type=float, default=0.5,
                   help="below this vote fraction the label is left unset "
                        "rather than guessed")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def build_space(adata, args):
    """The space neighbours are measured in.

    With --cc-genes, a PCA of the cell-cycle genes alone: infection moves cells
    far in the full embedding without moving them in the cell cycle, so
    distances there are mostly distances in infection. Restricting to the
    marker genes makes the nearest neighbour the nearest cell-cycle neighbour,
    which is the only thing being copied.
    """
    if not args.cc_genes:
        return np.asarray(adata.obsm[args.embedding], dtype=np.float64), \
            f"obsm[{args.embedding!r}]"

    want = [g.strip() for g in Path(args.cc_genes).read_text().split()
            if g.strip() and not g.startswith("#")]
    src = adata.raw.to_adata() if adata.raw is not None else adata
    present = [g for g in want if g in src.var_names]
    log.info("cell-cycle genes: %d/%d present in the object",
             len(present), len(want))
    if len(present) < 5:
        log.warning("only %d cell-cycle genes present; falling back to "
                    "obsm[%r]", len(present), args.embedding)
        return np.asarray(adata.obsm[args.embedding], dtype=np.float64), \
            f"obsm[{args.embedding!r}] (too few cc genes)"

    sub = src[:, present].copy()
    # Rebuild from counts so the space does not inherit a scaling fitted on
    # the full HVG set.
    try:
        if sub.X.min() >= 0 and float(np.abs(sub.X.sum(axis=1).max())) > 1e4:
            sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
    except Exception as exc:                            # noqa: BLE001
        log.warning("could not renormalise the cc subset (%s); using it as is", exc)
    M = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    M = np.nan_to_num(M.astype(np.float64))
    M = (M - M.mean(0)) / np.where(M.std(0) > 0, M.std(0), 1.0)
    n_pcs = int(min(args.cc_n_pcs, M.shape[1] - 1, M.shape[0] - 1))
    Z = PCA(n_components=n_pcs, random_state=0).fit_transform(M)
    return Z, f"PCA({n_pcs}) of {len(present)} cell-cycle genes"


def vote(neigh_labels, n_classes):
    """Majority vote per row; returns winning class index and vote fraction."""
    counts = np.zeros((neigh_labels.shape[0], n_classes), dtype=np.int32)
    for j in range(neigh_labels.shape[1]):
        np.add.at(counts, (np.arange(neigh_labels.shape[0]), neigh_labels[:, j]), 1)
    win = counts.argmax(axis=1)
    frac = counts.max(axis=1) / neigh_labels.shape[1]
    return win, frac


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    outs = [out / n for n in OUTPUTS]

    adata = ad.read_h5ad(args.input)
    obs = adata.obs
    log.info("read %s: %d cells", args.input, adata.n_obs)

    if not args.cc_genes and args.embedding not in adata.obsm:
        bail(f"no {args.embedding!r} in obsm; present: {list(adata.obsm)}. "
             f"The transfer needs the shared embedding that put reference and "
             f"query cells in one space.", outs)
    if args.dataset_col not in obs.columns:
        bail(f"no {args.dataset_col!r} in obs; cannot tell reference from "
             f"query. Present: {sorted(obs.columns)[:40]}", outs)
    if args.label_col not in obs.columns:
        bail(f"no {args.label_col!r} in obs. Run anchor_cyclum_phase.py first "
             f"and project the anchored reference, so the labels ride along "
             f"on the reference cells.", outs)

    X, space = build_space(adata, args)
    log.info("neighbour space: %s, %d dimensions", space, X.shape[1])
    is_ref = (obs[args.dataset_col].astype(str) == args.reference_value).to_numpy()
    lab = obs[args.label_col].astype(object).where(obs[args.label_col].notna())

    ref_labelled = is_ref & lab.notna().to_numpy()
    n_ref, n_q = int(is_ref.sum()), int((~is_ref).sum())
    log.info("reference %d cells (%d labelled), query %d cells",
             n_ref, int(ref_labelled.sum()), n_q)

    if ref_labelled.sum() < args.n_neighbors + 1:
        bail(f"only {int(ref_labelled.sum())} labelled reference cells, fewer "
             f"than k+1={args.n_neighbors + 1}", outs)
    if n_q == 0:
        bail("no query cells in this object; nothing to transfer", outs)

    classes = [p for p in PHASES if (lab[ref_labelled] == p).any()]
    extra = sorted(set(lab[ref_labelled].unique()) - set(classes))
    if extra:
        log.warning("reference labels outside %s, left out: %s", PHASES, extra)
    cls_idx = {c: i for i, c in enumerate(classes)}
    y_ref = np.array([cls_idx[v] for v in lab[ref_labelled]], dtype=np.int32)
    X_ref = X[ref_labelled]

    # ── 1. leave-one-out on the reference: the ceiling for this transfer ─────
    nn_ref = NearestNeighbors(n_neighbors=args.n_neighbors + 1).fit(X_ref)
    d_ref, i_ref = nn_ref.kneighbors(X_ref)
    d_ref, i_ref = d_ref[:, 1:], i_ref[:, 1:]          # drop self
    pred_ref, conf_ref = vote(y_ref[i_ref], len(classes))
    acc = float((pred_ref == y_ref).mean())
    log.info("leave-one-out accuracy on the reference: %.3f (k=%d, %d classes)",
             acc, args.n_neighbors, len(classes))

    conf_mat = pd.crosstab(pd.Series([classes[i] for i in y_ref], name="true"),
                           pd.Series([classes[i] for i in pred_ref], name="predicted"))
    conf_mat = conf_mat.reindex(index=classes, columns=classes, fill_value=0)
    write_table(conf_mat.reset_index(), out / "cc_transfer_confusion.csv")

    # ── 2. how far query cells sit from the reference manifold ───────────────
    ref_mean_d = d_ref.mean(axis=1)
    cutoff = float(np.percentile(ref_mean_d, args.off_manifold_percentile))
    log.info("reference mean-neighbour distance: median %.3f, p%g %.3f",
             float(np.median(ref_mean_d)), args.off_manifold_percentile, cutoff)

    X_q = X[~is_ref]
    nn_q = NearestNeighbors(n_neighbors=args.n_neighbors).fit(X_ref)
    d_q, i_q = nn_q.kneighbors(X_q)
    pred_q, conf_q = vote(y_ref[i_q], len(classes))
    q_mean_d = d_q.mean(axis=1)
    off = q_mean_d > cutoff
    log.info("query cells beyond the reference p%g: %d/%d (%.1f%%)",
             args.off_manifold_percentile, int(off.sum()), n_q,
             100 * off.mean())

    # ── 3. write labels back ─────────────────────────────────────────────────
    phase = np.array([None] * adata.n_obs, dtype=object)
    phase[ref_labelled] = lab[ref_labelled].to_numpy()
    q_lab = np.array([classes[i] for i in pred_q], dtype=object)
    low = conf_q < args.min_confidence
    q_lab[low] = None
    qi = np.flatnonzero(~is_ref)
    phase[qi] = q_lab
    log.info("left unset for low confidence: %d query cells (%.1f%%)",
             int(low.sum()), 100 * low.mean())

    conf_all = np.full(adata.n_obs, np.nan)
    conf_all[ref_labelled] = conf_ref if ref_labelled.sum() == len(conf_ref) else np.nan
    conf_all[qi] = conf_q
    dist_all = np.full(adata.n_obs, np.nan)
    dist_all[ref_labelled] = ref_mean_d
    dist_all[qi] = q_mean_d
    origin = np.where(is_ref, "reference", "transferred").astype(object)
    origin[qi[low]] = "unassigned_low_confidence"

    adata.obs["cc_phase"] = pd.Categorical(phase, categories=classes, ordered=True)
    adata.obs["cc_phase_confidence"] = conf_all
    adata.obs["cc_phase_neighbour_distance"] = dist_all
    adata.obs["cc_phase_off_manifold"] = np.where(
        np.isfinite(dist_all), dist_all > cutoff, False)
    adata.obs["cc_phase_origin"] = pd.Categorical(origin)

    # ── 4. QC tables ─────────────────────────────────────────────────────────
    qc = [{"metric": "neighbour_space", "value": np.nan, "note": space},
          {"metric": "leave_one_out_accuracy", "value": acc,
           "note": f"k={args.n_neighbors}; the ceiling for the query transfer"},
          {"metric": "n_reference_cells", "value": float(ref_labelled.sum()), "note": ""},
          {"metric": "n_query_cells", "value": float(n_q), "note": ""},
          {"metric": "off_manifold_cutoff", "value": cutoff,
           "note": f"p{args.off_manifold_percentile:g} of reference mean "
                   f"neighbour distance"},
          {"metric": "query_off_manifold_fraction", "value": float(off.mean()),
           "note": "these labels are imputed, not measured"},
          {"metric": "query_low_confidence_fraction", "value": float(low.mean()),
           "note": f"vote fraction below {args.min_confidence}; left unset"},
          {"metric": "query_mean_confidence", "value": float(np.mean(conf_q)), "note": ""}]
    for c in classes:
        sel = np.array([classes[i] for i in y_ref]) == c
        if sel.any():
            qc.append({"metric": f"loo_recall_{c}",
                       "value": float((pred_ref[sel] == y_ref[sel]).mean()),
                       "note": f"{int(sel.sum())} reference cells"})
    qc_df = pd.DataFrame(qc)
    if acc < 0.6:
        qc_df.loc[0, "note"] += "; LOW, the embedding barely separates the phases"
        log.warning("leave-one-out accuracy %.3f is low; query labels inherit "
                    "that error before any manifold mismatch is counted", acc)
    if off.mean() > 0.25:
        log.warning("%.0f%% of query cells sit beyond the reference manifold; "
                    "infected phases are largely imputed and will be pulled "
                    "towards the reference composition", 100 * off.mean())
    write_table(qc_df, out / "cc_transfer_qc.csv")

    if args.condition_col in obs.columns:
        d = pd.DataFrame({
            "condition": obs[args.condition_col].astype(str).to_numpy(),
            "is_query": ~is_ref, "off": adata.obs["cc_phase_off_manifold"].to_numpy(),
            "conf": conf_all, "phase": phase})
        d = d[d.is_query]
        rows = []
        for cond, g in d.groupby("condition", observed=True):
            row = {"condition": cond, "n_cells": len(g),
                   "off_manifold_fraction": float(g.off.mean()),
                   "mean_confidence": float(np.nanmean(g.conf)),
                   "unassigned_fraction": float(g.phase.isna().mean())}
            for c in classes:
                row[f"frac_{c}"] = float((g.phase == c).mean())
            row["interpretation"] = (
                "imputed; treat the phases as unmeasured"
                if row["off_manifold_fraction"] > 0.25 else "on the reference manifold")
            rows.append(row)
        write_table(pd.DataFrame(rows), out / "cc_transfer_by_condition.csv")
    else:
        write_table(pd.DataFrame([{"status": "not computed",
                                   "reason": f"no {args.condition_col} in obs"}]),
                    out / "cc_transfer_by_condition.csv")

    Path(args.output).parent.mkdir(parents=True, exist_ok=True)
    adata.write(args.output)
    log.info("wrote %s", args.output)


if __name__ == "__main__":
    guard(main, OUTPUTS)
