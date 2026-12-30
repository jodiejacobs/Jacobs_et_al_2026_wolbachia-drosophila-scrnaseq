#!/usr/bin/env python3
"""Recompute per-sample Wolbachia titer three ways, with and without
mitochondrial rRNA in the denominator, before and after contaminant removal.

Addresses Reviewer 3 major comment 1 and Reviewer 1 major comment 3.

Reviewer 3 found that Table S3 separates JW18DOX-Ctrl from JW18wMel-Ctrl
roughly eightfold on 10X (0.0051 vs 0.0393) but only ~1.3-fold on PIPseq
(0.0403 vs 0.0518), while the Results report 8.56% vs 0.0016% of reads
mapping to wMel 16S. Those two statements describe different quantities.
The likeliest cause is that the per-sample summary is an unweighted mean of a
per-cell ratio, which is dominated by low-rRNA barcodes where the denominator
is a handful of counts.

This script reports, per sample:
  mean_per_cell     - the statistic Table S3 appears to use
  median_per_cell   - robust to the low-denominator tail
  pseudobulk        - sum(wMel 16S) / sum(wMel 16S + host rRNA), the quantity
                      comparable to the Results' read percentages and to the
                      Tn5 genomic titer
plus the fraction of titer-positive cells and the denominator distribution,
which is what tells you whether the mean is an artefact.

Outputs a tidy table and a discrimination summary (infected vs uninfected
control ratio, per platform and per statistic) so the gap can be reported
directly in the rebuttal.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

from revision_common import (
    guard,
    bail,
    CONTAMINANT_PREFIX,
    HOST_RRNA,
    HOST_RRNA_MITO,
    WMEL_16S_GENE,
    WMEL_IN_PIPELINE_DENOMINATOR,
    column_sums,
    contaminant_features,
    feature_index,
    log,
    raw_counts,
    resolve_many,
    setup_logging,
    write_table,
)

STATS = ["mean_per_cell", "median_per_cell", "pseudobulk"]



OUTPUTS = ["titer_summary_per_sample.csv", "titer_summary_per_condition.csv", "titer_discrimination.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="integrated .h5ad")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--counts-layer", default=None,
                   help="layer holding raw counts; default adata.raw then adata.X")
    p.add_argument("--min-denominator", type=int, default=0,
                   help="drop cells with host+wMel rRNA below this when "
                        "computing per-cell statistics (0 keeps all; try 10)")
    for k in ("sample", "condition", "platform", "replicate"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--uninfected-condition", default="JW18DOX-Ctrl")
    p.add_argument("--infected-condition", default="JW18wMel-Ctrl")
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def titer_components(adata, counts_layer):
    """Per-cell numerator and the two candidate denominators."""
    mat, names = raw_counts(adata, counts_layer)
    view = ad.AnnData(shape=(mat.shape[0], mat.shape[1]))
    view.var_names = names

    num_idx, num_found = feature_index(view, [WMEL_16S_GENE])
    if len(num_idx) == 0:
        raise ValueError(
            f"{WMEL_16S_GENE} not in the matrix. The integration step removes "
            f"GQX67* features before clustering, so run this on an object that "
            f"still carries them (pre-HVG, e.g. the per-sample h5ad or the "
            f"concatenated raw object)."
        )
    nuc_idx, _ = feature_index(view, HOST_RRNA)
    mito_idx, _ = feature_index(view, list(HOST_RRNA_MITO))
    # The two non-numerator wMel loci the pipeline keeps in its denominator.
    extra = [g for g in WMEL_IN_PIPELINE_DENOMINATOR if g != WMEL_16S_GENE]
    wmel_other_idx, _ = feature_index(view, extra)
    cont = contaminant_features(view)
    cont_idx, _ = feature_index(view, cont)

    return {
        "wmel16s": column_sums(mat, num_idx),
        "wmel_other": column_sums(mat, wmel_other_idx),
        "host_nuclear": column_sums(mat, nuc_idx),
        "host_mito": column_sums(mat, mito_idx),
        "contaminant": column_sums(mat, cont_idx),
        "n_contaminant_features": len(cont),
    }


def ratio(num, den):
    out = np.zeros_like(num, dtype=float)
    nz = den > 0
    out[nz] = num[nz] / den[nz]
    return out


def summarise(df, group_cols, num_col, den_col, min_den):
    """mean / median / pseudobulk per group for one numerator-denominator pair."""
    rows = []
    for keys, g in df.groupby(group_cols, observed=True, dropna=False):
        keys = keys if isinstance(keys, tuple) else (keys,)
        per_cell = ratio(g[num_col].to_numpy(), g[den_col].to_numpy())
        keep = g[den_col].to_numpy() >= max(min_den, 1) if min_den else np.ones(len(g), bool)
        kept = per_cell[keep] if keep.any() else per_cell
        den_total = g[den_col].sum()
        rows.append(
            dict(
                zip(group_cols, keys),
                n_cells=len(g),
                n_cells_kept=int(keep.sum()),
                n_cells_titer_positive=int((g[num_col] > 0).sum()),
                frac_titer_positive=float((g[num_col] > 0).mean()),
                median_denominator=float(np.median(g[den_col])),
                mean_per_cell=float(np.mean(kept)) if len(kept) else np.nan,
                median_per_cell=float(np.median(kept)) if len(kept) else np.nan,
                pseudobulk=float(g[num_col].sum() / den_total) if den_total else np.nan,
            )
        )
    return pd.DataFrame(rows)


def discrimination(summary, group_cols, platform_col, uninf, inf):
    """Infected-vs-uninfected control ratio per platform, per statistic."""
    cond_col = [c for c in group_cols if c != platform_col][0]
    rows = []
    for platform, g in summary.groupby(platform_col, observed=True, dropna=False):
        u = g[g[cond_col] == uninf]
        i = g[g[cond_col] == inf]
        if u.empty or i.empty:
            log.warning("platform %s lacks %s or %s; skipping", platform, uninf, inf)
            continue
        for stat in STATS:
            uv, iv = u[stat].mean(), i[stat].mean()
            rows.append({
                platform_col: platform,
                "statistic": stat,
                "uninfected": uv,
                "infected": iv,
                "fold_separation": (iv / uv) if uv else np.inf,
            })
    return pd.DataFrame(rows)


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    log.info("loaded %s: %d cells x %d genes", args.input, *adata.shape)
    cols = resolve_many(
        adata,
        ["condition", "platform", "replicate", "sample"],
        {k: getattr(args, f"{k}_col") for k in
         ("condition", "platform", "replicate", "sample")},
        optional=("sample",),
    )
    log.info("obs columns: %s", cols)

    if {"wolbachia_16S_counts", "host_rRNA_counts"} <= set(adata.obs.columns):
        # Written per sample by snakemake_scripts/filtering/titer.py and
        # carried through integration, so no raw feature matrix is required.
        log.info("using wolbachia_16S_counts / host_rRNA_counts from obs")
        comp = {
            "wmel16s": adata.obs["wolbachia_16S_counts"].to_numpy(float),
            "host_nuclear": adata.obs["host_rRNA_counts"].to_numpy(float),
            "wmel_other": np.zeros(adata.n_obs),
            "host_mito": np.zeros(adata.n_obs),
            "contaminant": np.zeros(adata.n_obs),
            "n_contaminant_features": 0,
        }
        log.info("as_pipeline and pre_decontam variants are not meaningful from "
                 "obs counts alone; report post_decontam_no_mito")
    else:
        log.info("obs count columns absent; recomputing from the feature matrix")
        try:
            comp = titer_components(adata, args.counts_layer)
        except ValueError as exc:
            bail(exc, [out / n for n in OUTPUTS])
    n_cont = comp.pop("n_contaminant_features")
    log.info("found %d contaminant 16S features (prefix %s)", n_cont, CONTAMINANT_PREFIX)

    df = adata.obs[list(cols.values())].copy()
    df.columns = list(cols)
    for k, v in comp.items():
        df[k] = v

    # Four denominators: with/without mitochondrial rRNA, before/after
    # contaminant removal. "Before" adds contaminant 16S to the numerator,
    # which is what happens if those features are left mapped to wMel 16S.
    # as_pipeline reproduces calculate_wolbachia_titer() exactly: its
    # denominator is wMel16S + (every gene in rRNA_genes), and rRNA_genes
    # itself contains GQX67_05945, so the numerator is counted twice and the
    # ratio cannot exceed 0.5. This is the variant that produced the
    # published Table S3 and Figure 1 values.
    df["den_as_pipeline"] = (2 * df.wmel16s + df.wmel_other + df.host_nuclear)
    df["den_nomito"] = df.wmel16s + df.host_nuclear
    df["den_mito"] = df.wmel16s + df.host_nuclear + df.host_mito
    df["num_precontam"] = df.wmel16s + df.contaminant
    df["den_nomito_precontam"] = df.num_precontam + df.host_nuclear
    df["den_mito_precontam"] = df.num_precontam + df.host_nuclear + df.host_mito

    variants = {
        "as_pipeline": ("wmel16s", "den_as_pipeline"),
        "post_decontam_no_mito": ("wmel16s", "den_nomito"),
        "post_decontam_with_mito": ("wmel16s", "den_mito"),
        "pre_decontam_no_mito": ("num_precontam", "den_nomito_precontam"),
        "pre_decontam_with_mito": ("num_precontam", "den_mito_precontam"),
    }

    group_cols = ["condition", "platform", "replicate"]
    per_sample, per_condition = [], []
    for name, (num, den) in variants.items():
        s = summarise(df, group_cols, num, den, args.min_denominator)
        s.insert(0, "variant", name)
        per_sample.append(s)
        c = summarise(df, ["condition", "platform"], num, den, args.min_denominator)
        c.insert(0, "variant", name)
        per_condition.append(c)

    per_sample = pd.concat(per_sample, ignore_index=True)
    per_condition = pd.concat(per_condition, ignore_index=True)

    write_table(per_sample, out / "titer_summary_per_sample.csv")
    write_table(per_condition, out / "titer_summary_per_condition.csv")

    disc = pd.concat(
        [
            discrimination(g, ["condition", "platform"], "platform",
                           args.uninfected_condition, args.infected_condition)
            .assign(variant=name)
            for name, g in per_condition.groupby("variant")
        ],
        ignore_index=True,
    )
    write_table(disc, out / "titer_discrimination.csv")

    # Headline for the rebuttal: the published formula against the corrected one.
    head = disc[disc.variant.isin(["as_pipeline", "post_decontam_no_mito"])]
    log.info("Infected/uninfected separation:\n%s", head.to_string(index=False))
    print(head.to_string(index=False))

    pub = per_condition[per_condition.variant == "as_pipeline"]
    if (pub.pseudobulk > 0.5).any():
        log.warning("a pseudobulk value above 0.5 under as_pipeline means the "
                    "double-counting assumption is wrong; check the formula")
    log.info("as_pipeline caps at 0.5 by construction. Report the corrected "
             "variant, and state the correction in the Methods.")


if __name__ == "__main__":
    guard(main, OUTPUTS)
