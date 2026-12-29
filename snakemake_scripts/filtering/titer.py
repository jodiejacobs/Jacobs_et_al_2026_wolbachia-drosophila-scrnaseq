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



def calculate_wolbachia_titer(adata, host_rRNA_genes=None):
    """Per-cell wMel rRNA fraction, on raw counts.

        titer = sum(wMel numerator rRNA) / (sum(wMel numerator rRNA) + sum(host rRNA))

    which is the formula stated in the Methods and is bounded by [0, 1].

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

    denom = wMel_total + host_total
    # No rRNA detected at all: titer is undefined, recorded as 0. The count of
    # such cells is reported so it can be stated in the Methods.
    n_undefined = int((denom == 0).sum())
    titer = np.divide(wMel_total, denom, out=np.zeros_like(wMel_total),
                      where=denom > 0)

    adata.obs['wolbachia_titer'] = titer
    adata.obs['wolbachia_16S_counts'] = wMel_total
    adata.obs['host_rRNA_counts'] = host_total
    print(f"  Mean: {titer.mean():.4f}  Median: {np.median(titer):.4f}  "
          f"Max: {titer.max():.4f}")
    print(f"  wMel numerator genes used: {wMel_present}")
    print(f"  Host rRNA genes present:   {len(host_present)}")
    print(f"  Cells with no rRNA detected (titer set to 0): {n_undefined} "
          f"({100 * n_undefined / adata.n_obs:.2f}%)")
    return adata
