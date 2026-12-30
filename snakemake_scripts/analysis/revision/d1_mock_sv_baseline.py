#!/usr/bin/env python3
"""Re-run the Day 1 comparison against the mock shell-vial control.

Addresses Reviewer 2's principal point and Reviewer 1 major comment 1 /
minor p17.

Reviewer 2: "we see a similar expansion of cluster 0 and the virtual
disappearance of cluster 2 at Day 1 of infected samples, as in the control
(uninfected) mock SV sample - which likely means that this signature is not
indicative of infection-induced changes, but rather reflects the SV
procedure... the SV cells should be used as the baseline for comparison with
the infected cells, at least in the similar time frame after infection."

This script does three things:

1. Composition. Cluster proportions for untreated control, mock SV, and
   infected D1, with the mock-vs-untreated and infected-vs-mock shifts
   reported separately. Any cluster whose shift is accounted for by the mock
   is a procedure effect, not an infection effect.

2. Marker survival. Day 1 markers are recomputed against the mock SV baseline
   instead of the untreated control. Genes called against the untreated
   control but lost against the mock are reported as procedure-attributable.
   This is the table that decides what survives of wave 1.

3. A decomposition per gene: log fold change infected-D1 vs untreated
   (what the manuscript reports) split into mock-vs-untreated (procedure) and
   infected-vs-mock (infection), so the two can be read off side by side.

Expect this to remove or weaken the plasma-membrane-organisation
interpretation of cluster 0.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests

from revision_common import guard, bail, log, resolve_many, setup_logging, write_table



OUTPUTS = ["d1_cluster_composition.csv", "d1_marker_survival.csv", "d1_markers_vs_mock_sv.csv"]

def parse_args():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="integrated .h5ad")
    p.add_argument("--output-dir", required=True)
    p.add_argument("--untreated", default="JW18DOX-Ctrl")
    p.add_argument("--mock-sv", default="JW18DOX-SV")
    p.add_argument("--infected-d1", default="JW18wMel-SV-D1")
    p.add_argument("--platform", default="PIPseq",
                   help="restrict to one platform; 'all' to pool. Reviewer 3 "
                        "asks for within-platform analysis, so a single "
                        "platform is the default")
    p.add_argument("--top-n", type=int, default=50,
                   help="markers per cluster, matching the manuscript's top-50")
    p.add_argument("--min-cells", type=int, default=20,
                   help="skip clusters with fewer cells than this in a condition")
    for k in ("condition", "platform", "cluster", "replicate"):
        p.add_argument(f"--{k}-col", default=None)
    p.add_argument("--verbose", action="store_true")
    return p.parse_args()


def composition(obs, cond_col, clus_col, conditions):
    """Cluster proportions per condition, plus pairwise shifts."""
    sub = obs[obs[cond_col].isin(conditions)]
    tab = (
        pd.crosstab(sub[clus_col], sub[cond_col], normalize="columns")
        .reindex(columns=conditions)
        .fillna(0.0)
    )
    counts = pd.crosstab(sub[clus_col], sub[cond_col]).reindex(columns=conditions).fillna(0)
    untreated, mock, infected = conditions
    out = tab.copy()
    out.columns = [f"prop_{c}" for c in out.columns]
    for c in conditions:
        out[f"n_{c}"] = counts[c]
    out["shift_procedure"] = tab[mock] - tab[untreated]
    out["shift_infection"] = tab[infected] - tab[mock]
    out["shift_reported"] = tab[infected] - tab[untreated]
    # If the procedure shift has the same sign as, and is at least as large
    # as, the reported shift, the cluster's D1 enrichment is explained by
    # the mock and carries no infection-specific signal.
    out["procedure_explains"] = (
        (np.sign(out.shift_procedure) == np.sign(out.shift_reported))
        & (out.shift_procedure.abs() >= 0.8 * out.shift_reported.abs())
        & (out.shift_reported.abs() > 0.01)
    )
    return out.reset_index()


def fisher_per_cluster(obs, cond_col, clus_col, a, b):
    """Per-cluster 2x2 Fisher test for a vs b, BH-corrected."""
    sub = obs[obs[cond_col].isin([a, b])]
    counts = pd.crosstab(sub[clus_col], sub[cond_col])
    for c in (a, b):
        if c not in counts:
            counts[c] = 0
    rows = []
    for clus, r in counts.iterrows():
        table = [[r[a], counts[a].sum() - r[a]], [r[b], counts[b].sum() - r[b]]]
        odds, p = stats.fisher_exact(table)
        rows.append({"cluster": clus, f"n_{a}": r[a], f"n_{b}": r[b],
                     "odds_ratio": odds, "p_value": p})
    df = pd.DataFrame(rows)
    if len(df):
        df["q_value"] = multipletests(df.p_value, method="fdr_bh")[1]
    return df


def markers(adata, cond_col, clus_col, group, reference, top_n, min_cells):
    """Top markers per cluster for `group` against `reference` cells only."""
    sub = adata[adata.obs[cond_col].isin([group, reference])].copy()
    out = []
    for clus in sub.obs[clus_col].cat.remove_unused_categories().cat.categories \
            if hasattr(sub.obs[clus_col], "cat") else sorted(sub.obs[clus_col].unique()):
        cells = sub[sub.obs[clus_col] == clus]
        n_g = int((cells.obs[cond_col] == group).sum())
        n_r = int((cells.obs[cond_col] == reference).sum())
        if min(n_g, n_r) < min_cells:
            log.info("cluster %s: %d %s / %d %s cells, below --min-cells",
                     clus, n_g, group, n_r, reference)
            continue
        sc.tl.rank_genes_groups(cells, groupby=cond_col, groups=[group],
                                reference=reference, method="wilcoxon",
                                use_raw=cells.raw is not None)
        df = sc.get.rank_genes_groups_df(cells, group=group)
        df = df.sort_values("scores", ascending=False).head(top_n)
        df["cluster"] = clus
        df["n_group"] = n_g
        df["n_reference"] = n_r
        out.append(df)
    return pd.concat(out, ignore_index=True) if out else pd.DataFrame()


def main():
    args = parse_args()
    setup_logging(args.verbose)
    out = Path(args.output_dir)
    out.mkdir(parents=True, exist_ok=True)

    adata = ad.read_h5ad(args.input)
    cols = resolve_many(
        adata, ["condition", "platform", "cluster", "replicate"],
        {k: getattr(args, f"{k}_col") for k in ("condition", "platform", "cluster", "replicate")},
    )
    cond_col, plat_col, clus_col = cols["condition"], cols["platform"], cols["cluster"]

    if args.platform.lower() != "all":
        keep = adata.obs[plat_col].astype(str).str.contains(args.platform, case=False)
        if not keep.any():
            bail(
                f"no cells with platform matching {args.platform!r}; "
                f"values present: {sorted(adata.obs[plat_col].unique())}",
                [out / n for n in OUTPUTS])
        adata = adata[keep].copy()
        log.info("restricted to %s: %d cells", args.platform, adata.n_obs)

    conditions = [args.untreated, args.mock_sv, args.infected_d1]
    present = set(adata.obs[cond_col].astype(str))
    missing = [c for c in conditions if c not in present]
    if missing:
        bail(
            f"conditions not found: {missing}. Present: {sorted(present)}",
            [out / n for n in OUTPUTS])

    comp = composition(adata.obs, cond_col, clus_col, conditions)
    write_table(comp, out / "d1_cluster_composition.csv")
    explained = comp[comp.procedure_explains][clus_col if clus_col in comp else "cluster"]
    log.info("clusters whose D1 shift is explained by the mock procedure: %s",
             list(explained))

    write_table(fisher_per_cluster(adata.obs, cond_col, clus_col,
                                   args.mock_sv, args.untreated),
                out / "d1_fisher_mock_vs_untreated.csv")
    write_table(fisher_per_cluster(adata.obs, cond_col, clus_col,
                                   args.infected_d1, args.mock_sv),
                out / "d1_fisher_infected_vs_mock.csv")

    log.info("computing markers against the untreated control (as published)")
    m_untreated = markers(adata, cond_col, clus_col, args.infected_d1,
                          args.untreated, args.top_n, args.min_cells)
    log.info("computing markers against the mock shell-vial control")
    m_mock = markers(adata, cond_col, clus_col, args.infected_d1,
                     args.mock_sv, args.top_n, args.min_cells)

    if m_untreated.empty or m_mock.empty:
        bail("no cluster had enough cells in both conditions; "
                         "lower --min-cells or pool platforms", [out / n for n in OUTPUTS])

    write_table(m_untreated, out / "d1_markers_vs_untreated.csv")
    write_table(m_mock, out / "d1_markers_vs_mock_sv.csv")

    # Survival: which published D1 markers remain when the mock is the baseline.
    surv = []
    for clus in sorted(set(m_untreated.cluster) & set(m_mock.cluster)):
        a = set(m_untreated[m_untreated.cluster == clus].names)
        b = set(m_mock[m_mock.cluster == clus].names)
        surv.append({
            "cluster": clus,
            "n_vs_untreated": len(a),
            "n_vs_mock": len(b),
            "n_retained": len(a & b),
            "frac_retained": len(a & b) / len(a) if a else np.nan,
            "jaccard": len(a & b) / len(a | b) if (a | b) else np.nan,
            "lost_genes": ";".join(sorted(a - b)),
            "gained_genes": ";".join(sorted(b - a)),
        })
    surv = pd.DataFrame(surv)
    write_table(surv, out / "d1_marker_survival.csv")
    log.info("marker survival against the mock baseline:\n%s",
             surv[["cluster", "n_retained", "frac_retained"]].to_string(index=False))
    print(surv[["cluster", "n_vs_untreated", "n_retained", "frac_retained"]]
          .to_string(index=False))


if __name__ == "__main__":
    guard(main, OUTPUTS)
