"""Canonical Wolbachia titer calculation.

Single source of truth for the per-cell wMel rRNA fraction. Both filtering
scripts import from here so that the repository cannot ship two
implementations that disagree.

    titer = sum(wMel numerator rRNA) / (sum(wMel numerator rRNA) + sum(host rRNA))

bounded by [0, 1], computed on RAW counts, before any normalisation.

History: earlier versions passed a single combined rRNA list as the
denominator. That list contained GQX67_05945, the numerator, so the gene was
counted twice and the metric was capped at 0.5 rather than 1.0 and did not
match the formula reported in the Methods. One earlier version additionally
substituted 1 for a zero host-rRNA denominator, which pushed cells with wMel
reads and no detected host rRNA to ~0.99 instead of leaving them undefined.
Both are fixed here, and a guard rejects the first mistake if reintroduced.
"""

import numpy as np
import scipy.sparse

# wMel rRNA loci, identified by length in parsing_scripts/data_processing/
# integrate_h5ad_by_condition.py: 16S = 1505 bp, 23S = 2772 bp, 5S = 107 bp.
WMEL_16S  = "GQX67_05945"
WMEL_23S  = "GQX67_00940"
WMEL_5S   = "GQX67_00945"
# 23S and 5S are listed for reference only and MUST NOT enter the titer.
# The combined reference carries 16S_* decoy features that absorb contaminant
# 16S reads from environmental and reagent bacteria, so wMel 16S can be
# attributed with confidence. There is no equivalent decoy for 23S or 5S, so
# reads at those loci cannot be separated from contaminating bacteria and
# would inflate the numerator. The titer therefore uses 16S alone, on both
# sides of the ratio.
WMEL_rRNA_ALL = [WMEL_16S, WMEL_23S, WMEL_5S]  # reference only; not for titer

# Host rRNA only. These form the titer denominator alongside the wMel
# numerator. The wMel loci above are deliberately NOT in this list: when they
# were, GQX67_05945 appeared in both numerator and denominator, which capped
# the titer at 0.5 and did not match the formula given in the Methods.
HOST_rRNA_GENES = [
    "FBgn0267496",
    "FBgn0267500",
    "FBgn0267503",
    "FBgn0085765",
    "FBgn0267518",
    "FBgn0267524",
    "FBgn0267509",
    "FBgn0267499",
    "FBgn0267502",
    "FBgn0267512",
    "FBgn0267517",
    "FBgn0267523",
    "FBgn0250731",
    "FBgn0267514",
    "FBgn0085802",
    "FBgn0267498",
    "FBgn0267501",
    "FBgn0267521",
    "FBgn0085813",
    "FBgn0267504",
    "FBgn0267508",
    "FBgn0267511",
    "FBgn0085753",
    "FBgn0267497",
    "FBgn0267522",
    "FBgn0085771",
    "FBgn0267519",
    "FBgn0085819",
    "FBgn0267513",
    "FBgn0267520",
    "FBgn0267515",
]



def calculate_wolbachia_titer(adata, host_rRNA_genes=None, mode="ratio"):
    """Per-cell wMel rRNA abundance relative to host rRNA, on raw counts.

        mode="ratio"       titer = sum(wMel 16S) / sum(host rRNA)
        mode="proportion"  titer = sum(wMel 16S) / (sum(wMel 16S) + sum(host rRNA))

    "ratio" is unbounded above and is the same quantity as the Tn5 genomic
    titer, a symbiont-to-host ratio, so the two can be compared directly and
    a doubling of bacterial load is a doubling of the value. "proportion" is
    bounded by [0, 1] and compresses differences as load rises, since it
    approaches 1 asymptotically however much wMel rRNA is present.

    The numerator is wMel 16S alone. This is not configurable: 16S is the only
    wMel rRNA locus whose reads can be attributed, because the reference's
    16S_* decoy features absorb contaminant 16S from environmental and reagent
    bacteria. 23S and 5S have no such decoy, so including them would admit
    contaminating bacterial reads into the numerator.

    Note: host_rRNA_genes must contain host loci only. Including any numerator
    gene here double-counts it and caps the result at 0.5.
    """
    print("Calculating Wolbachia titer \u2026")

    host_rRNA_genes = HOST_rRNA_GENES if host_rRNA_genes is None else host_rRNA_genes
    wmel_genes = [WMEL_16S]

    overlap = sorted(set(wmel_genes) & set(host_rRNA_genes))
    if overlap:
        raise ValueError(
            "numerator genes also present in the host rRNA denominator: "
            f"{overlap}. This double-counts them and caps the titer at 0.5."
        )

    var_names = list(adata.var_names)
    wMel_present = [g for g in wmel_genes      if g in var_names]
    host_present = [g for g in host_rRNA_genes if g in var_names]

    def _sum_genes(gene_list):
        if not gene_list:
            return np.zeros(adata.n_obs, dtype=np.float32)
        idx = [var_names.index(g) for g in gene_list]
        X = adata.X[:, idx]
        if scipy.sparse.issparse(X):
            return np.asarray(X.sum(axis=1)).flatten().astype(np.float32)
        return X.sum(axis=1).astype(np.float32)

    wMel_total = _sum_genes(wMel_present)
    host_total = _sum_genes(host_present)

    if mode not in ("ratio", "proportion"):
        raise ValueError(f"mode must be 'ratio' or 'proportion', got {mode!r}")

    denom = host_total if mode == "ratio" else wMel_total + host_total
    # Neither wMel nor host rRNA detected: no evidence either way, recorded as 0.
    n_empty = int(((wMel_total == 0) & (host_total == 0)).sum())
    # wMel rRNA but no host rRNA: the ratio is undefined, recorded as NaN so it
    # is dropped from summaries rather than standing in as a large finite value.
    n_undefined = int(((denom == 0) & (wMel_total > 0)).sum())
    titer = np.divide(wMel_total, denom, out=np.zeros_like(wMel_total),
                      where=denom > 0)
    if n_undefined:
        titer[(denom == 0) & (wMel_total > 0)] = np.nan

    adata.obs['wolbachia_titer'] = titer
    adata.obs['wolbachia_titer_mode'] = mode
    adata.obs['wolbachia_16S_counts'] = wMel_total
    adata.obs['host_rRNA_counts'] = host_total

    # log10 of the titer, for plotting and for any analysis of early
    # infection: on a linear scale the first days sit in a thin band against
    # zero while late timepoints set the range, so the rise that matters is
    # invisible. Kept as a second column rather than replacing the titer,
    # because every downstream infection test is `wolbachia_titer > 0`, which
    # a log would silently invert for every value below 1.
    # Cells with no wMel 16S have no logarithm: left as NaN so they are
    # dropped from summaries rather than piling up at an arbitrary floor.
    # Their detection limit is recorded instead: with zero counts the true
    # titer is only known to be below 1/host_rRNA.
    with np.errstate(divide='ignore', invalid='ignore'):
        adata.obs['log10_wolbachia_titer'] = np.where(
            titer > 0, np.log10(np.where(titer > 0, titer, 1.0)), np.nan)
        adata.obs['titer_detection_limit'] = np.where(
            host_total > 0, 1.0 / np.where(host_total > 0, host_total, 1.0), np.nan)
    finite = titer[np.isfinite(titer)]
    print(f"  Mode: {mode} ("
          f"{'unbounded wMel 16S / host rRNA' if mode == 'ratio' else 'bounded [0, 1]'})")
    print(f"  Mean: {np.mean(finite):.4f}  Median: {np.median(finite):.4f}  "
          f"Max: {np.max(finite):.4f}  "
          f"p99: {np.percentile(finite, 99):.4f}" if finite.size else "  no finite values")
    print(f"  wMel numerator genes used: {wMel_present}")
    print(f"  Host rRNA genes present:   {len(host_present)}")
    print(f"  Cells with no rRNA at all (titer 0): {n_empty} "
          f"({100 * n_empty / adata.n_obs:.2f}%)")
    print(f"  Cells with wMel but no host rRNA (titer NaN): {n_undefined} "
          f"({100 * n_undefined / adata.n_obs:.2f}%)")
    lg = adata.obs['log10_wolbachia_titer'].to_numpy(float)
    lg = lg[np.isfinite(lg)]
    if lg.size:
        print(f"  log10 titer over the {lg.size} cells with any wMel 16S: "
              f"{np.min(lg):.2f} to {np.max(lg):.2f} (median {np.median(lg):.2f})")
    dl = adata.obs['titer_detection_limit'].to_numpy(float)
    dl = dl[np.isfinite(dl)]
    if dl.size:
        print(f"  median detection limit (1 count / host rRNA): {np.median(dl):.2e}")
    return adata
