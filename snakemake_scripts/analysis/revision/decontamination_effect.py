#!/usr/bin/env python3
"""Paired per-sample wMel 16S titer before and after contaminant 16S removal.

Addresses Reviewer 3 major comment 1, final paragraph: "It is also not clear
whether the results shown are before or after the decontamination efforts. It
would be great to show the effects of this decontamination step."

Produces the supplemental panel the manuscript currently lacks: a paired
dot-and-line plot, one line per library, pre- vs post-removal of the
contaminant 16S reference features, split by platform, with uninfected
controls shown alongside infected samples. The uninfected panel is the
informative one: if removal does nothing there, the reagent 16S is still in
the denominator and the uninfected baseline is inflated.

Reads the per-sample summary written by recompute_titer_summary.py so the two
figures cannot disagree.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats

from revision_common import guard, bail, log, setup_logging, write_table



OUTPUTS = ["decontamination_effect_{stat}_{mito}.csv",
           "decontamination_effect_tests.csv",
           "decontamination_effect_{stat}_{mito}.pdf"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--summary", required=True,
                   help="titer_summary_per_sample.csv from recompute_titer_summary.py")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--statistic", default="pseudobulk", choices=
                   ["pseudobulk", "mean_per_cell", "median_per_cell"])
    p.add_argument("--mito", choices=["no_mito", "with_mito"], default="no_mito",
                   help="which denominator variant to plot; the Methods "
                        "exclude mitochondrial rRNA, so no_mito is the default")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    df = pd.read_csv(args.summary)
    pre = df[df.variant == f"pre_decontam_{args.mito}"]
    post = df[df.variant == f"post_decontam_{args.mito}"]
    keys = ["condition", "platform", "replicate"]
    paired = pre.merge(post, on=keys, suffixes=("_pre", "_post"))
    if paired.empty:
        bail("no paired samples; check --mito and the summary file",
             [out / n.format(stat=args.statistic, mito=args.mito) for n in OUTPUTS])

    paired["delta"] = paired[f"{args.statistic}_post"] - paired[f"{args.statistic}_pre"]
    paired["pct_reduction"] = 100 * (
        1 - paired[f"{args.statistic}_post"] / paired[f"{args.statistic}_pre"].replace(0, pd.NA)
    )
    write_table(paired[keys + [f"{args.statistic}_pre", f"{args.statistic}_post",
                               "delta", "pct_reduction"]],
                out / f"decontamination_effect_{args.statistic}_{args.mito}.csv")

    # Wilcoxon signed-rank at the library level, per platform. Paired because
    # the same library is measured twice.
    rows = []
    for platform, g in paired.groupby("platform"):
        pre = g[f"{args.statistic}_pre"].to_numpy(float)
        post = g[f"{args.statistic}_post"].to_numpy(float)
        if len(g) >= 5 and np.allclose(pre, post, rtol=0, atol=0):
            # Every library is identical before and after decontamination.
            # This is the expected result, not a failure: the contaminant
            # 16S_* features never enter the titer, so removing them cannot
            # change it. A signed-rank test is undefined on all-zero
            # differences, so record the finding instead of testing for it.
            rows.append({"platform": platform, "n_libraries": len(g),
                         "statistic": 0.0, "p_value": 1.0,
                         "note": "identical pre and post; no test performed"})
            log.info("platform %s: decontamination changed no library's titer "
                     "(%d libraries identical to the bit)", platform, len(g))
        elif len(g) >= 5:
            w = stats.wilcoxon(pre, post)
            rows.append({"platform": platform, "n_libraries": len(g),
                         "statistic": w.statistic, "p_value": w.pvalue,
                         "note": ""})
        else:
            rows.append({"platform": platform, "n_libraries": len(g),
                         "statistic": pd.NA, "p_value": pd.NA,
                         "note": "too few libraries for a signed-rank test"})
            log.info("platform %s has %d libraries: too few for a signed-rank "
                     "test, report the paired values only", platform, len(g))
    write_table(pd.DataFrame(rows), out / "decontamination_effect_tests.csv")

    platforms = sorted(paired.platform.unique())
    fig, axes = plt.subplots(1, len(platforms), figsize=(4.0 * len(platforms), 4.2),
                             squeeze=False, sharey=True)
    for ax, platform in zip(axes[0], platforms):
        g = paired[paired.platform == platform]
        for _, r in g.iterrows():
            infected = "wMel" in str(r.condition)
            ax.plot([0, 1], [r[f"{args.statistic}_pre"], r[f"{args.statistic}_post"]],
                    marker="o", markersize=4, linewidth=1,
                    color="#7B3294" if infected else "#E08214",
                    alpha=0.85, zorder=2)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(["before", "after"])
        ax.set_xlim(-0.25, 1.25)
        ax.set_title(platform)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0][0].set_ylabel(f"wMel 16S titer ({args.statistic.replace('_', ' ')})")
    handles = [plt.Line2D([], [], color=c, marker="o", linestyle="-", label=l)
               for c, l in [("#7B3294", "wMel-infected"), ("#E08214", "uninfected")]]
    axes[0][-1].legend(handles=handles, frameon=False, fontsize=8, loc="best")
    fig.suptitle("Effect of contaminant 16S feature removal on titer estimates",
                 fontsize=10)
    fig.tight_layout()
    path = out / f"decontamination_effect_{args.statistic}_{args.mito}.pdf"
    fig.savefig(path, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    log.info("wrote %s", path)


if __name__ == "__main__":
    guard(main, OUTPUTS)
