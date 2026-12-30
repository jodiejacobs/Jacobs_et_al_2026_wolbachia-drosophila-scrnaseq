#!/usr/bin/env python3
"""Correlate the pseudobulk rRNA titer proxy against the Tn5 genomic titer.

Addresses Reviewer 1 major comment 3 ("the ratio has not been benchmarked
against an independent measure of bacterial load") at the per-sample level,
and supplies the panel promised by Supplemental Figure S3A-B.

The pseudobulk proxy, not the per-cell mean, is the quantity comparable to a
bulk genomic titer: both are ratios of summed bacterial to summed host
material. Comparing the per-cell mean to a bulk measure is a category error
and is one plausible source of the Table S3 discrepancy.

Also tests for saturation, which Reviewer 1 raises directly ("at high titer,
the ratio may saturate or scale nonlinearly"), by fitting a linear model to
both raw and log-log scales and reporting which fits better.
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



OUTPUTS = ["titer_vs_genomic_fits.csv", "titer_vs_genomic_matched.csv", "titer_vs_genomic.pdf"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--summary", required=True,
                   help="titer_summary_per_sample.csv")
    p.add_argument("--genomic", required=True,
                   help="CSV of Tn5 genomic titer with columns "
                        "condition, replicate, genomic_titer "
                        "(optionally platform, timepoint)")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--variant", default="post_decontam_no_mito")
    p.add_argument("--genomic-scale", choices=("proportion", "ratio", "percent"),
                   default="proportion",
                   help="unit of the genomic_titer column as it is stored: "
                        "proportion = wMel/(wMel+host); ratio = wMel/host; "
                        "percent = the proportion times 100")
    p.add_argument("--target-scale", choices=("ratio", "proportion"), default="ratio",
                   help="scale to compare on, which must match the rRNA titer "
                        "(config titer_mode). Default ratio, wMel/host.")
    p.add_argument("--statistic", default="pseudobulk")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def fit(x, y):
    """Spearman, Pearson and an OLS slope, on a shared finite subset."""
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    if len(x) < 3:
        return {"n": len(x)}
    sr = stats.spearmanr(x, y)
    pr = stats.pearsonr(x, y)
    lr = stats.linregress(x, y)
    return {
        "n": len(x),
        "spearman_rho": sr.statistic,
        "spearman_p": sr.pvalue,
        "pearson_r": pr.statistic,
        "pearson_p": pr.pvalue,
        "slope": lr.slope,
        "intercept": lr.intercept,
        "r_squared": lr.rvalue ** 2,
    }


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    prox = pd.read_csv(args.summary)
    prox = prox[prox.variant == args.variant]
    if prox.empty:
        bail(f"variant {args.variant!r} not in {args.summary}", [out / n for n in OUTPUTS])
    # The table carries a leading comment block describing provenance.
    gen = pd.read_csv(args.genomic, comment="#")
    for c in ("condition", "replicate", "genomic_titer"):
        if c not in gen.columns:
            bail(f"{args.genomic} needs a {c!r} column; has {list(gen.columns)}", [out / n for n in OUTPUTS])

    keys = ["condition", "replicate"]
    if "platform" in gen.columns and "platform" in prox.columns:
        keys.append("platform")
    merged = prox.merge(gen, on=keys, how="inner")
    if merged.empty:
        bail(
            "no samples matched between the proxy summary and the genomic "
            f"titer on {keys}. Check label spelling in both files.",
            [out / n for n in OUTPUTS])
    log.info("matched %d samples on %s", len(merged), keys)

    g_raw = merged["genomic_titer"].to_numpy(float)
    # Normalise the stored value to a proportion first, then express it on the
    # scale the rRNA titer uses, so the regression compares like with like.
    if args.genomic_scale == "ratio":
        prop = g_raw / (1.0 + g_raw)
    elif args.genomic_scale == "percent":
        prop = g_raw / 100.0
    else:
        prop = g_raw
    if np.nanmax(prop) > 1.0 or np.nanmin(prop) < 0.0:
        bail(
            f"genomic titer as a proportion falls outside [0, 1] "
            f"({np.nanmin(prop):.4f} to {np.nanmax(prop):.4f}); --genomic-scale "
            f"is set to {args.genomic_scale!r}, which must be wrong for this file.",
            [out / n for n in OUTPUTS])
    if args.target_scale == "ratio":
        with np.errstate(divide="ignore", invalid="ignore"):
            x = np.where(prop < 1.0, prop / (1.0 - prop), np.nan)
        n_sat = int(np.sum(~np.isfinite(x) & np.isfinite(prop)))
        if n_sat:
            log.warning("%d samples sit at a proportion of 1.0, where the ratio "
                        "is undefined; recorded as NaN", n_sat)
    else:
        x = prop
    merged["genomic_titer_comparable"] = x
    log.info("genomic titer stored as %s, compared as %s, spanning %.4f to %.4f",
             args.genomic_scale, args.target_scale, np.nanmin(x), np.nanmax(x))
    y = merged[args.statistic].to_numpy(float)

    results = {"scale_linear": fit(x, y)}
    pos = (x > 0) & (y > 0)
    if pos.sum() >= 3:
        results["scale_log10"] = fit(np.log10(x[pos]), np.log10(y[pos]))

    res = pd.DataFrame(results).T.reset_index(names="model")
    write_table(res, out / "titer_vs_genomic_fits.csv")
    write_table(merged[keys + [args.statistic, "genomic_titer",
                               "genomic_titer_comparable", "n_cells"]],
                out / "titer_vs_genomic_matched.csv")

    # A log-log slope near 1 means the proxy scales proportionally with load;
    # a slope well below 1 is the compression Reviewer 1 predicts at high titer.
    if "scale_log10" in results:
        slope = results["scale_log10"].get("slope")
        if slope is not None:
            log.info("log-log slope = %.3f (1.0 = proportional, <1 = compressed "
                     "at high titer)", slope)

    fig, axes = plt.subplots(1, 2, figsize=(9, 4.2))
    for ax, logscale in zip(axes, [False, True]):
        for cond, g in merged.groupby("condition"):
            ax.scatter(g["genomic_titer_comparable"], g[args.statistic], s=38,
                       label=cond, alpha=0.85, edgecolor="white", linewidth=0.5)
        if logscale:
            ax.set_xscale("log"); ax.set_yscale("log")
            ax.set_title("log-log")
        else:
            ax.set_title("linear")
        ax.set_xlabel("Tn5 genomic titer, wMel / host"
                      if args.target_scale == "ratio"
                      else "Tn5 genomic titer, wMel / (wMel + host)")
        ax.set_ylabel(f"rRNA proxy ({args.statistic})")
        ax.spines[["top", "right"]].set_visible(False)
    r = results["scale_linear"]
    if "spearman_rho" in r:
        axes[0].annotate(
            f"Spearman $\\rho$ = {r['spearman_rho']:.3f}\n"
            f"p = {r['spearman_p']:.2g}, n = {r['n']} libraries",
            xy=(0.04, 0.96), xycoords="axes fraction", va="top", fontsize=8)
    axes[1].legend(frameon=False, fontsize=7, loc="best")
    fig.suptitle("rRNA mispriming proxy vs independent genomic titer", fontsize=10)
    fig.tight_layout()
    path = out / "titer_vs_genomic.pdf"
    fig.savefig(path, bbox_inches="tight")
    fig.savefig(path.with_suffix(".png"), dpi=300, bbox_inches="tight")
    log.info("wrote %s", path)


if __name__ == "__main__":
    guard(main, OUTPUTS)
