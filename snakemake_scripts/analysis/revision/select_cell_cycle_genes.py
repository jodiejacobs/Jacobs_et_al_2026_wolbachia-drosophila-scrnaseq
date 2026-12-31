#!/usr/bin/env python3
"""Choose S and G2/M gene sets from a GO candidate pool, using the uninfected
reference to decide which phase each gene tracks.

Why
---
Every cell-cycle method in this pipeline has bottlenecked on the same thing:
of the curated sets, only 16-17 of 24 S genes and 10 of 17 G2/M genes are
detected in these libraries. Ten genes is not enough to define a phase, and the
consequences showed up differently in each method. The marker caller put ~60%
of PIPseq cells in S. Cyclum's 10X arcs cut along total proliferation rather
than along the cycle. Naming the 10X clusters by marker score merged S and
G2/M. A kNN in a 31-gene subspace lost S entirely, dropping its recall to 31%.

So the fix belongs in the gene sets, not in a fifth method.

How
---
The candidate pool comes from FlyBase GO annotation through Ensembl BioMart,
and carries no phase assignment: GO's branches disagree about genes such as
CycA, CycB and PCNA, and hand-assigning them is exactly the guesswork that
should be avoided. Instead each candidate is assigned to the phase it actually
tracks in the uninfected reference, where the three-cluster structure is
trusted, and kept only if it separates the phases at all.

What that does and does not establish
-------------------------------------
Selection uses phases derived from the old sets, so the new sets will correlate
with the old axis by construction. That buys detection power, not independent
confirmation: it cannot tell you the axis is the cell cycle, only that more
genes measure the same thing. The independent test is the other kit. 10X takes
no part in selection, so if sets chosen on PIPseq then make the 10X marker
peaks line up, where they previously failed under every method, that is
evidence the axis is real rather than fitted.

Writes
------
  cell_cycle_S_selected.txt      the chosen S gene ids
  cell_cycle_G2M_selected.txt    the chosen G2/M gene ids
  gene_selection_report.csv      every candidate with its statistics
  gene_selection_summary.csv     set sizes, detection, old-vs-new overlap
  cell_cycle_gene_selection.pdf  score separation, before and after
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats

from revision_common import bail, guard, log, setup_logging, write_table

OUTPUTS = [
    "cell_cycle_S_selected.txt",
    "cell_cycle_G2M_selected.txt",
    "gene_selection_report.csv",
    "gene_selection_summary.csv",
    "cell_cycle_gene_selection.pdf",
]

PHASES = ["G1", "S", "G2M"]
PHASE_COLORS = {"G1": "#BFD4E8", "S": "#4E79A7", "G2M": "#1B3A5C"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--reference", required=True,
                   help="anchored uninfected reference h5ad (the trusted one)")
    p.add_argument("--candidates", required=True,
                   help="candidate gene ids, one per line, no phase assigned")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--phase-col", default="cc_phase")
    p.add_argument("--min-detection", type=float, default=0.05,
                   help="drop a gene detected in fewer than this fraction of cells")
    p.add_argument("--max-fdr", type=float, default=0.01)
    p.add_argument("--min-log2fc", type=float, default=0.25,
                   help="the peak phase's mean must exceed the mean of the "
                        "other two by at least this, in log space")
    p.add_argument("--max-per-phase", type=int, default=120,
                   help="cap each set, strongest first, so one phase cannot "
                        "swamp the other")
    p.add_argument("--old-s", default=None, help="old S set, for the overlap report")
    p.add_argument("--old-g2m", default=None, help="old G2/M set, for the report")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def read_ids(path):
    if not path or not Path(path).exists():
        return []
    return [x.strip() for x in Path(path).read_text().split()
            if x.strip() and not x.startswith("#")]


def bh_fdr(p):
    p = np.asarray(p, dtype=float)
    ok = np.isfinite(p)
    q = np.full(p.shape, np.nan)
    if not ok.any():
        return q
    v = p[ok]
    order = np.argsort(v)
    ranked = v[order] * len(v) / (np.arange(len(v)) + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    out = np.empty(len(v))
    out[order] = np.clip(ranked, 0, 1)
    q[ok] = out
    return q


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    outs = [out / n for n in OUTPUTS]

    adata = ad.read_h5ad(args.reference)
    log.info("reference %s: %d cells x %d genes",
             args.reference, adata.n_obs, adata.n_vars)

    if args.phase_col not in adata.obs.columns:
        bail(f"no {args.phase_col!r} in obs; run anchor_cyclum_phase.py first. "
             f"Present: {sorted(adata.obs.columns)[:40]}", outs)

    phase = adata.obs[args.phase_col].astype(str).to_numpy()
    keep_cell = np.isin(phase, PHASES)
    if keep_cell.sum() < 100 or len(set(phase[keep_cell])) < 3:
        bail(f"need all three phases on at least 100 cells; got "
             f"{dict(pd.Series(phase[keep_cell]).value_counts())}", outs)
    log.info("phase counts: %s", dict(pd.Series(phase[keep_cell]).value_counts()))

    cand = read_ids(args.candidates)
    src = adata.raw.to_adata() if adata.raw is not None else adata
    present = [g for g in cand if g in src.var_names]
    log.info("candidates: %d given, %d present in the object", len(cand), len(present))
    if len(present) < 20:
        bail(f"only {len(present)} candidates present; the identifier type "
             f"probably differs (var_names look like "
             f"{list(src.var_names[:3])})", outs)

    sub = src[keep_cell, present].copy()
    ph = phase[keep_cell]
    try:
        sc.pp.normalize_total(sub, target_sum=1e4)
        sc.pp.log1p(sub)
    except Exception as exc:                            # noqa: BLE001
        log.warning("normalisation skipped (%s); using values as they are", exc)
    M = sub.X.toarray() if hasattr(sub.X, "toarray") else np.asarray(sub.X)
    M = np.nan_to_num(np.asarray(M, dtype=np.float64))

    det = (M > 0).mean(axis=0)
    groups = {p: M[ph == p] for p in PHASES}

    rows = []
    for j, g in enumerate(present):
        col = [groups[p][:, j] for p in PHASES]
        means = np.array([c.mean() for c in col])
        peak = int(np.argmax(means))
        others = np.delete(means, peak)
        try:
            H, p_val = stats.kruskal(*col)
        except ValueError:                              # all values identical
            H, p_val = 0.0, 1.0
        rows.append({"gene_id": g, "detection_rate": float(det[j]),
                     "mean_G1": means[0], "mean_S": means[1], "mean_G2M": means[2],
                     "peak_phase": PHASES[peak],
                     "log2fc_vs_others": float(means[peak] - others.mean()),
                     "kruskal_H": float(H), "p_value": float(p_val)})

    rep = pd.DataFrame(rows)
    rep["fdr"] = bh_fdr(rep.p_value.to_numpy())
    rep["passes_detection"] = rep.detection_rate >= args.min_detection
    rep["passes_fdr"] = rep.fdr <= args.max_fdr
    rep["passes_effect"] = rep.log2fc_vs_others >= args.min_log2fc
    rep["eligible"] = (rep.passes_detection & rep.passes_fdr
                       & rep.passes_effect & rep.peak_phase.isin(["S", "G2M"]))

    sel = {}
    for p in ("S", "G2M"):
        e = (rep[rep.eligible & rep.peak_phase.eq(p)]
             .sort_values("log2fc_vs_others", ascending=False))
        sel[p] = e.head(args.max_per_phase).gene_id.tolist()
    rep["selected"] = rep.gene_id.isin(sel["S"] + sel["G2M"])
    write_table(rep.sort_values(["peak_phase", "log2fc_vs_others"],
                                ascending=[True, False]),
                out / "gene_selection_report.csv")

    for p, name in (("S", "cell_cycle_S_selected.txt"),
                    ("G2M", "cell_cycle_G2M_selected.txt")):
        (out / name).write_text("\n".join(sel[p]) + "\n")
        log.info("%s: %d genes selected", p, len(sel[p]))

    if min(len(sel["S"]), len(sel["G2M"])) < 8:
        log.warning("a set has fewer than 8 genes (S=%d, G2M=%d); that is no "
                    "better than what it replaces. Loosen --min-log2fc or "
                    "--max-fdr, or widen the candidate pool.",
                    len(sel["S"]), len(sel["G2M"]))

    old_s, old_g = read_ids(args.old_s), read_ids(args.old_g2m)
    summary = [{"set": "S", "n_selected": len(sel["S"]),
                "n_candidates_present": int((rep.peak_phase == "S").sum()),
                "n_old": len(old_s),
                "n_old_retained": len(set(sel["S"]) & set(old_s)),
                "n_new": len(set(sel["S"]) - set(old_s)),
                "median_detection": float(
                    rep.set_index("gene_id").loc[sel["S"], "detection_rate"].median())
                    if sel["S"] else np.nan},
               {"set": "G2M", "n_selected": len(sel["G2M"]),
                "n_candidates_present": int((rep.peak_phase == "G2M").sum()),
                "n_old": len(old_g),
                "n_old_retained": len(set(sel["G2M"]) & set(old_g)),
                "n_new": len(set(sel["G2M"]) - set(old_g)),
                "median_detection": float(
                    rep.set_index("gene_id").loc[sel["G2M"], "detection_rate"].median())
                    if sel["G2M"] else np.nan}]
    sm = pd.DataFrame(summary)
    sm["note"] = ("selected on this reference only; the independent test is "
                  "whether the other kit's marker peaks line up")
    write_table(sm, out / "gene_selection_summary.csv")
    log.info("summary:\n%s", sm.to_string(index=False))

    # ── figure: does the new set separate the phases better? ─────────────────
    # Shows: Cell-cycle gene selection: violin of S and G2/M scores by phase,
    # old sets against newly selected sets, in the uninfected PIPseq reference.
    # Methods:
    # 1. Candidates are FlyBase GO cell-cycle genes from Ensembl BioMart, with
    #    no phase assigned.
    # 2. Each candidate is assigned to the phase where its mean normalised
    #    expression peaks, in the anchored reference.
    # 3. Kept at detection >= the threshold, Benjamini-Hochberg FDR on a
    #    Kruskal-Wallis across phases, and a minimum peak-versus-rest effect.
    # 4. Scores are sc.tl.score_genes on the old and the selected sets, over
    #    the same cells.
    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 400})

    scored = sub.copy()
    panels = []
    for label, sgen, ggen in (("old sets", old_s, old_g),
                              ("selected sets", sel["S"], sel["G2M"])):
        for pname, genes in (("S", sgen), ("G2M", ggen)):
            use = [g for g in genes if g in scored.var_names]
            key = f"{label}|{pname}"
            if len(use) >= 3:
                sc.tl.score_genes(scored, use, score_name=key)
                panels.append((key, label, pname, len(use)))
            else:
                log.info("no panel for %s: only %d genes present", key, len(use))

    if panels:
        fig, axes = plt.subplots(1, len(panels), figsize=(1.9 * len(panels), 2.8),
                                 layout="constrained", sharey=False)
        axes = np.atleast_1d(axes)
        for ax, (key, label, pname, n) in zip(axes, panels):
            data = [scored.obs.loc[ph == p, key].to_numpy(float) for p in PHASES]
            parts = ax.violinplot(data, positions=range(3), showmedians=True,
                                  widths=.8)
            for body, p in zip(parts["bodies"], PHASES):
                body.set_facecolor(PHASE_COLORS[p]); body.set_alpha(.9)
                body.set_edgecolor("#333333"); body.set_linewidth(.5)
            for k in ("cbars", "cmins", "cmaxes", "cmedians"):
                if k in parts:
                    parts[k].set_color("#333333"); parts[k].set_linewidth(.8)
            ax.set_xticks(range(3)); ax.set_xticklabels(PHASES)
            ax.set_title(f"{pname} score\n{label} ({n} genes)")
            ax.margins(y=.08)
            ax.axhline(0, color="#CCCCCC", lw=.6, zorder=0)
        axes[0].set_ylabel("gene set score")
        for ax, letter in zip(axes, "abcd"):
            ax.text(-0.08, 1.04, letter, transform=ax.transAxes,
                    fontsize=10, fontweight="bold", va="bottom", ha="right")
        fig.suptitle("Phase separation before and after gene selection, "
                     "uninfected reference", fontsize=9, ha="left", x=0.01)
        fig.savefig(out / "cell_cycle_gene_selection.pdf", bbox_inches="tight")
        plt.close(fig)
        log.info("wrote %s", out / "cell_cycle_gene_selection.pdf")
    else:
        fig, ax = plt.subplots(figsize=(4, 1.6)); ax.axis("off")
        ax.text(.5, .5, "no gene set had enough members to score",
                ha="center", va="center", fontsize=9)
        fig.savefig(out / "cell_cycle_gene_selection.pdf", bbox_inches="tight")
        plt.close(fig)


if __name__ == "__main__":
    guard(main, OUTPUTS)
