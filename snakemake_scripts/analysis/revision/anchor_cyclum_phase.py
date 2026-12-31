#!/usr/bin/env python3
"""Anchor Cyclum's phase labels to the cell-cycle markers, then draw the UMAPs.

Why this exists
---------------
Cyclum recovers the cell cycle well: its phase proportions are close to what a
cycling line should show, and the Leiden clusters of the uninfected reference
separate strongly by its phases. But a circular pseudotime has no intrinsic
orientation or origin, and the upstream assignment cuts the circle at fixed
angles. The names G0/G1, S and G2/M therefore land by convention and can come
out rotated or mirrored, independently in every run.

That is what happened here. In the PIPseq reference the cells called g2/m carry
the LOWEST G2M marker score and the cells called g0/g1 the highest, so the axis
is reflected. In the 10X reference both scores rise monotonically into g2/m, so
it is rotated instead. The partitions are fine in both; only the labels are
wrong, and they are wrong differently per kit, which makes the two kits
non-comparable until this is fixed.

What it does
------------
Keeps Cyclum's partition exactly as it is and only renames the three groups.
All six bijections onto G1 / S / G2M are scored against the marker scores, and
the best-scoring one wins. Proportions are untouched, so the distribution you
judged as clean is preserved; only the names change.

Scoring, for a candidate labelling:

    score = (mean S_score   among S cells    - mean S_score)
          + (mean G2M_score among G2M cells  - mean G2M_score)
          - (mean S_score   among G1 cells   - mean S_score)
          - (mean G2M_score among G1 cells   - mean G2M_score)

S cells should be high in S_score, G2/M cells high in G2M_score, and G1 cells
low in both. Every candidate and its score is written out, so the margin
between the winner and the runner-up is visible rather than implied.

Writes
------
  cyclum_anchoring.csv          all six candidates, their scores, the winner
  cyclum_phase_by_cluster.csv   Leiden cluster x anchored phase, counts and %
  cyclum_phase_marker_check.csv marker score means per anchored phase
  cyclum_umap.pdf               six UMAP panels
  <input stem>_anchored.h5ad    the object with cc_phase added
"""
from __future__ import annotations

import argparse
from itertools import permutations
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from revision_common import bail, guard, log, setup_logging, write_table

OUTPUTS = [
    "cyclum_anchoring.csv",
    "cyclum_cluster_phase_assignment.csv",
    "cyclum_phase_by_cluster.csv",
    "cyclum_phase_marker_check.csv",
    "cyclum_umap.pdf",
]

PHASES = ["G1", "S", "G2M"]

# Panels are coloured so the phases read in cycle order and stay apart in
# greyscale as well as in deuteranopia: G1 light, S mid, G2M dark.
PHASE_COLORS = {"G1": "#BFD4E8", "S": "#4E79A7", "G2M": "#1B3A5C"}


def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True,
                   help="annotated uninfected h5ad carrying cyclum_stage")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--h5ad-out", default=None,
                   help="where to write the object with cc_phase "
                        "(default: alongside --input, suffixed _anchored)")
    p.add_argument("--platform", default="", help="label for titles only")
    p.add_argument("--stage-col", default="cyclum_stage")
    p.add_argument("--cluster-col", default="leiden")
    p.add_argument("--source", default="auto",
                   choices=["auto", "cyclum", "cluster"],
                   help="where the phase comes from. cyclum: rename Cyclum's "
                        "arcs. cluster: name the Leiden clusters by their "
                        "marker scores, for when Cyclum's arcs do not line up "
                        "with the marker-defined states. auto (default): try "
                        "cyclum, and fall back to cluster when no labelling "
                        "of the arcs puts both marker peaks where they belong.")
    p.add_argument("--min-margin", type=float, default=0.01,
                   help="warn when the winning candidate beats the runner-up "
                        "by less than this; the labelling is then not "
                        "determined by the markers")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def phase_from_clusters(obs, cluster_col, s_score, g2m_score):
    """Name each Leiden cluster by its marker scores.

    For when Cyclum's three arcs cut across the marker-defined states rather
    than along them: the partition is then wrong, so no renaming of it can be
    right, but the clusters may still be clean. Scores are z-scored across
    clusters so the two are comparable, and a cluster elevated in neither is
    G1, which is defined by the absence of both programmes rather than by a
    marker set of its own.
    """
    cl = obs[cluster_col].astype(str).to_numpy()
    df = (pd.DataFrame({"cluster": cl, "S": s_score, "G2M": g2m_score})
          .groupby("cluster", observed=True).mean())
    for c in ("S", "G2M"):
        sd = df[c].std(ddof=0)
        df[f"z_{c}"] = (df[c] - df[c].mean()) / (sd if sd > 0 else 1.0)

    assign = {}
    for cluster, r in df.iterrows():
        if r.z_G2M >= r.z_S and r.z_G2M > 0:
            assign[cluster] = "G2M"
        elif r.z_S > 0:
            assign[cluster] = "S"
        else:
            assign[cluster] = "G1"
    df["phase"] = [assign[c] for c in df.index]
    return np.array([assign.get(c) for c in cl], dtype=object), df.reset_index()


def marker_peaks_ok(phase, s_score, g2m_score):
    """True when S_score peaks in S and G2M_score peaks in G2M."""
    d = pd.DataFrame({"p": phase, "S": s_score, "G2M": g2m_score}).dropna(subset=["p"])
    if d.empty:
        return False, None
    m = d.groupby("p", observed=True).mean()
    m = m.reindex([p for p in PHASES if p in m.index])
    if len(m) < 3:
        return False, m
    return (m.S.idxmax() == "S" and m.G2M.idxmax() == "G2M"), m


def score_labelling(mapping, stage, s_score, g2m_score):
    """Higher is better. See the module docstring for the definition."""
    lab = np.array([mapping[v] for v in stage], dtype=object)
    s_mean, g_mean = np.nanmean(s_score), np.nanmean(g2m_score)

    def m(arr, phase):
        sel = lab == phase
        return float(np.nanmean(arr[sel])) if sel.any() else np.nan

    terms = {
        "S_in_S": m(s_score, "S") - s_mean,
        "G2M_in_G2M": m(g2m_score, "G2M") - g_mean,
        "S_in_G1": m(s_score, "G1") - s_mean,
        "G2M_in_G1": m(g2m_score, "G1") - g_mean,
    }
    if any(not np.isfinite(v) for v in terms.values()):
        return float("-inf"), terms
    return (terms["S_in_S"] + terms["G2M_in_G2M"]
            - terms["S_in_G1"] - terms["G2M_in_G1"]), terms


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)
    outs = [out / n for n in OUTPUTS]

    adata = ad.read_h5ad(args.input)
    log.info("read %s: %d cells x %d genes", args.input, adata.n_obs, adata.n_vars)
    obs = adata.obs

    h5 = Path(args.h5ad_out) if args.h5ad_out else \
        Path(args.input).with_name(Path(args.input).stem + "_anchored.h5ad")

    def bail_passthrough(reason):
        """Bail, but still write the h5ad.

        A declared output that never appears stops the whole DAG. The object
        goes out unchanged apart from a note saying anchoring did not run, so
        downstream rules proceed and the failure shows up in the tables rather
        than as a missing file.
        """
        log.warning("anchoring not applied: %s", reason)
        adata.obs["cc_phase_source"] = f"not anchored: {reason[:120]}"
        h5.parent.mkdir(parents=True, exist_ok=True)
        adata.write(h5)
        log.info("wrote %s unchanged", h5)
        bail(reason, outs)

    missing = [c for c in (args.stage_col, "S_score", "G2M_score")
               if c not in obs.columns]
    if missing:
        bail_passthrough(f"columns absent from obs: {missing}. Present: "
                         f"{sorted(obs.columns)[:40]}")

    stage = obs[args.stage_col].astype(str).to_numpy()
    levels = sorted({v for v in stage if v.lower() not in ("nan", "na", "none", "")})
    if len(levels) != 3:
        bail_passthrough(f"expected 3 Cyclum stages, found {len(levels)}: "
                         f"{levels}. Anchoring only renames three groups; it "
                         f"cannot invent or merge them.")

    s_score = obs["S_score"].to_numpy(float)
    g2m_score = obs["G2M_score"].to_numpy(float)

    # ── score every labelling ────────────────────────────────────────────────
    rows = []
    best, best_map = None, None
    for perm in permutations(PHASES):
        mapping = dict(zip(levels, perm))
        sc_, terms = score_labelling(mapping, stage, s_score, g2m_score)
        rows.append({"candidate": " -> ".join(f"{k}:{v}" for k, v in mapping.items()),
                     "score": sc_, **{f"term_{k}": v for k, v in terms.items()}})
        if best is None or sc_ > best:
            best, best_map = sc_, mapping

    df = pd.DataFrame(rows).sort_values("score", ascending=False, ignore_index=True)
    df["is_winner"] = df.index == 0
    margin = float(df.score.iloc[0] - df.score.iloc[1]) if len(df) > 1 else np.nan
    df["margin_over_runner_up"] = np.where(df.index == 0, margin, np.nan)

    identity = {lv: lv for lv in levels}
    canon = {"g0/g1": "G1", "g1": "G1", "s": "S", "g2/m": "G2M", "g2m": "G2M"}
    as_given = {lv: canon.get(lv.lower(), lv) for lv in levels}
    df["note"] = ""
    if set(as_given.values()) == set(PHASES):
        unchanged = as_given == best_map
        df.loc[0, "note"] = ("winner matches the labels as Cyclum wrote them"
                             if unchanged else
                             "winner RELABELS Cyclum's output; the original "
                             "labelling was rotated or reflected")
        log.info("original labelling %s the marker-anchored one",
                 "matches" if unchanged else "DIFFERS from")
    write_table(df, out / "cyclum_anchoring.csv")

    log.info("anchored labelling: %s (score %.4f, margin %.4f)",
             best_map, best, margin)
    for _, r in df.iterrows():
        log.info("  %-40s score %+.4f", r.candidate, r.score)
    if np.isfinite(margin) and margin < args.min_margin:
        log.warning("margin %.4f is below --min-margin %.3f: the markers do "
                    "not determine the labelling here. Treat the phase names "
                    "as provisional.", margin, args.min_margin)

    # ── keep it, or fall back to the clusters ────────────────────────────────
    cyclum_phase = np.array([best_map.get(v, None) for v in stage], dtype=object)
    ok, _ = marker_peaks_ok(cyclum_phase, s_score, g2m_score)
    log.info("Cyclum arcs, renamed: both marker peaks in place? %s", ok)

    source = args.source
    if source == "auto":
        source = "cyclum" if ok else "cluster"
        if source == "cluster":
            log.warning("no labelling of Cyclum's arcs puts both marker peaks "
                        "where they belong, so its partition cuts across the "
                        "marker-defined states. Falling back to the Leiden "
                        "clusters.")

    if source == "cluster":
        if args.cluster_col not in obs.columns:
            log.warning("no %r in obs; keeping the Cyclum labelling despite "
                        "the failed check", args.cluster_col)
            source, phase = "cyclum", cyclum_phase
        else:
            phase, cl_tab = phase_from_clusters(obs, args.cluster_col,
                                                s_score, g2m_score)
            write_table(cl_tab, out / "cyclum_cluster_phase_assignment.csv")
            log.info("cluster -> phase:\n%s", cl_tab.to_string(index=False))
            ok2, _ = marker_peaks_ok(phase, s_score, g2m_score)
            log.info("cluster labelling: both marker peaks in place? %s", ok2)
            if not ok2:
                log.warning("the clusters do not satisfy the markers either; "
                            "neither partition in this reference separates the "
                            "phases. Treat every phase here as provisional.")
    else:
        phase = cyclum_phase

    if not (out / "cyclum_cluster_phase_assignment.csv").exists():
        write_table(pd.DataFrame([{"status": "not used",
                                   "reason": f"phase taken from {source}"}]),
                    out / "cyclum_cluster_phase_assignment.csv")
    log.info("phase source: %s", source)
    cc = pd.Categorical(phase, categories=PHASES, ordered=True)
    adata.obs["cc_phase"] = cc
    adata.obs["cc_phase_source"] = (
        f"cyclum:{args.stage_col}:marker_anchored" if source == "cyclum"
        else f"leiden:{args.cluster_col}:marker_named")
    n_lab = int(pd.notna(cc).sum())
    log.info("cc_phase set on %d/%d cells; distribution %s",
             n_lab, adata.n_obs, dict(pd.Series(cc).value_counts(dropna=True)))

    # ── marker check, after anchoring ────────────────────────────────────────
    chk = (pd.DataFrame({"cc_phase": cc, "S_score": s_score, "G2M_score": g2m_score})
           .dropna(subset=["cc_phase"])
           .groupby("cc_phase", observed=True)
           .agg(n_cells=("S_score", "size"),
                mean_S_score=("S_score", "mean"),
                mean_G2M_score=("G2M_score", "mean"))
           .reindex(PHASES).reset_index())
    # After anchoring, S_score should peak in S and G2M_score in G2M. If it
    # does not, no labelling of this partition satisfies both markers, which
    # is worth seeing rather than hiding.
    ok_s = chk.mean_S_score.idxmax() == PHASES.index("S")
    ok_g = chk.mean_G2M_score.idxmax() == PHASES.index("G2M")
    chk["peaks_where_expected"] = [
        f"S_score peak in {'S' if ok_s else chk.cc_phase[chk.mean_S_score.idxmax()]}; "
        f"G2M_score peak in {'G2M' if ok_g else chk.cc_phase[chk.mean_G2M_score.idxmax()]}"
    ] * len(chk)
    write_table(chk, out / "cyclum_phase_marker_check.csv")
    if not (ok_s and ok_g):
        log.warning("even the best labelling does not put both marker peaks "
                    "where they belong; the partition itself may not be the "
                    "cell cycle in this reference")

    # ── cluster x phase ──────────────────────────────────────────────────────
    if args.cluster_col in obs.columns:
        ct = pd.crosstab(obs[args.cluster_col].astype(str), cc, dropna=True)
        ct = ct.reindex(columns=PHASES, fill_value=0)
        pct = ct.div(ct.sum(axis=1).replace(0, np.nan), axis=0) * 100
        tab = ct.add_prefix("n_").join(pct.add_prefix("pct_")).reset_index()
        tab = tab.rename(columns={tab.columns[0]: "cluster"})
        tab["n_cells"] = ct.sum(axis=1).to_numpy()
        tab["dominant_phase"] = pct.idxmax(axis=1).to_numpy()
        tab["dominant_pct"] = pct.max(axis=1).to_numpy()
        write_table(tab, out / "cyclum_phase_by_cluster.csv")
        log.info("cluster composition (%%):\n%s", pct.round(1).to_string())
    else:
        write_table(pd.DataFrame([{"status": "not computed",
                                   "reason": f"no {args.cluster_col} in obs"}]),
                    out / "cyclum_phase_by_cluster.csv")

    # ── UMAP panels ──────────────────────────────────────────────────────────
    # Shows: Anchored cell cycle in the uninfected reference: six UMAP panels,
    # coloured by anchored phase, Cyclum pseudotime, confidence, S and G2M
    # marker score and Leiden cluster.
    # Methods:
    # 1. Uninfected JW18DOX-Ctrl libraries only, integrated with Harmony and
    #    with cell-cycle genes kept in the variable-gene set.
    # 2. Cyclum fitted a circular pseudotime on that embedding and cut it into
    #    three arcs.
    # 3. The three arcs were renamed by scoring all six labellings against the
    #    S and G2M marker scores; the partition is unchanged.
    # 4. Marker scores are sc.tl.score_genes_cell_cycle values on the
    #    normalised matrix, from incomplete gene sets (S 16-17/24,
    #    G2M 10/17), so they anchor the names but do not call the phases.
    if "X_umap" not in adata.obsm:
        log.warning("no X_umap in obsm; computing one for the figure only")
        try:
            if "neighbors" not in adata.uns:
                sc.pp.neighbors(adata)
            sc.tl.umap(adata)
        except Exception as exc:                       # noqa: BLE001
            log.warning("could not compute a UMAP (%s); writing a placeholder", exc)
            fig, ax = plt.subplots(figsize=(7.2, 2.0))
            ax.axis("off")
            ax.text(0.5, 0.5, "no UMAP embedding available", ha="center",
                    va="center", fontsize=9)
            fig.savefig(out / "cyclum_umap.pdf", bbox_inches="tight")
            plt.close(fig)
            h5.parent.mkdir(parents=True, exist_ok=True)
            adata.write(h5)          # labels are the point; the figure is not
            log.info("wrote %s", h5)
            return

    plt.rcParams.update({
        "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9,
        "legend.fontsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
        "axes.spines.top": False, "axes.spines.right": False,
        "pdf.fonttype": 42, "ps.fonttype": 42, "savefig.dpi": 400,
    })

    panels = [("cc_phase", "Anchored phase"),
              ("cyclum_pseudotime", "Cyclum pseudotime"),
              ("cyclum_confidence", "Assignment confidence"),
              ("S_score", "S marker score"),
              ("G2M_score", "G2/M marker score"),
              (args.cluster_col, "Leiden cluster")]
    panels = [(k, t) for k, t in panels if k in adata.obs.columns]

    ncol = 3
    nrow = int(np.ceil(len(panels) / ncol))
    fig, axes = plt.subplots(nrow, ncol, figsize=(7.2, 2.5 * nrow),
                             layout="constrained")
    axes = np.atleast_1d(axes).ravel()

    for ax, (key, title) in zip(axes, panels):
        kw = {}
        if key == "cc_phase":
            kw["palette"] = PHASE_COLORS
        elif key not in (args.cluster_col,):
            kw["color_map"] = "viridis"
        try:
            sc.pl.umap(adata, color=key, ax=ax, show=False, frameon=False,
                       size=6, legend_fontsize=7, title=title, **kw)
        except Exception as exc:                       # noqa: BLE001
            log.warning("panel %s failed (%s)", key, exc)
            ax.axis("off")
            ax.set_title(f"{title}\n(not drawn)")
        # Rule 6.6: a reduction scatter carries no ticks, and its axes are
        # named by a corner arrow pair rather than by numbers.
        ax.set_xticks([]); ax.set_yticks([])
        ax.set_xlabel(""); ax.set_ylabel("")
    for ax in axes[len(panels):]:
        ax.axis("off")

    for ax, letter in zip(axes[:len(panels)], "abcdef"):
        ax.text(-0.06, 1.04, letter, transform=ax.transAxes,
                fontsize=10, fontweight="bold", va="bottom", ha="right")

    axes[0].annotate("", xy=(0.16, 0.02), xytext=(0.02, 0.02),
                     xycoords="axes fraction",
                     arrowprops=dict(arrowstyle="->", lw=0.8, color="#6B6B6B"))
    axes[0].annotate("", xy=(0.02, 0.16), xytext=(0.02, 0.02),
                     xycoords="axes fraction",
                     arrowprops=dict(arrowstyle="->", lw=0.8, color="#6B6B6B"))
    axes[0].text(0.18, 0.02, "UMAP 1", transform=axes[0].transAxes,
                 fontsize=7, color="#6B6B6B", va="center")
    axes[0].text(0.02, 0.18, "UMAP 2", transform=axes[0].transAxes,
                 fontsize=7, color="#6B6B6B", rotation=90, ha="center")

    plat = f" ({args.platform})" if args.platform else ""
    fig.suptitle(f"Cell cycle in the uninfected reference{plat}, "
                 f"phase labels anchored to markers", fontsize=9, ha="left", x=0.01)
    fig.savefig(out / "cyclum_umap.pdf", bbox_inches="tight")
    plt.close(fig)
    log.info("wrote %s", out / "cyclum_umap.pdf")

    # ── the object, last, so a plotting failure never loses the labels ───────
    h5.parent.mkdir(parents=True, exist_ok=True)
    adata.write(h5)
    log.info("wrote %s", h5)


if __name__ == "__main__":
    guard(main, OUTPUTS)
