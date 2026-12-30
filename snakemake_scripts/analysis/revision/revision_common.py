"""Shared helpers for the PLOS-review revision analyses.

Centralises obs-column resolution so each script fails with a readable
message instead of a KeyError, and so column names live in one place.
"""
from __future__ import annotations

import logging
import sys

import numpy as np
import pandas as pd
import scipy.sparse as sp

log = logging.getLogger("revision")

# Candidate obs columns, in priority order. Override on the CLI if the
# integrated object uses different names.
OBS_ALIASES = {
    "titer": ["wolbachia_titer", "titer", "wMel_titer"],
    "condition": ["bio_condition", "condition", "biological_condition"],
    "platform": ["method", "seq_platform", "platform"],  # values: pipseq, 10x
    "replicate": ["replicate", "rep", "biological_replicate"],
    "timepoint": ["timepoint", "numeric_timepoint", "day", "dpi"],
    "cluster": ["leiden", "leiden_clusters", "cluster"],
    "phase": ["cyclum_stage", "cc_stage", "phase"],
    "sample": ["sample", "sample_id", "library"],
}

# Feature-name prefixes written into the combined reference.
WMEL_16S_GENE = "GQX67_05945"
WMEL_PREFIX = "GQX67"
CONTAMINANT_PREFIX = "16S_"

# Host rRNA FlyBase IDs, taken verbatim from rRNA_genes in
# snakemake_scripts/filtering/kallisto_bustools_qcfilter_adata_no_pybiomart.py
# so that the recomputation uses the same denominator as the pipeline.
HOST_RRNA = [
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

# The pipeline's rRNA_genes list also carries three wMel loci at its head.
# GQX67_05945 is the titer numerator, so including the whole list in the
# denominator double-counts it; see recompute_titer_summary.py.
WMEL_IN_PIPELINE_DENOMINATOR = ["GQX67_00940", "GQX67_00945", "GQX67_05945"]

# Mitochondrial rRNA, kept separate. The pipeline excludes it from the titer
# denominator (the Methods agree; the Results sentence did not).
HOST_RRNA_MITO = {
    "FBgn0013686": "mt:rRNA:12S",
    "FBgn0013688": "mt:rRNA:16S",
}


def setup_logging(verbose: bool = False) -> None:
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
        stream=sys.stderr,
    )


def resolve_obs(adata, key: str, override: str | None = None) -> str:
    """Return the obs column for a logical key, or raise with the options."""
    if override:
        if override not in adata.obs:
            raise KeyError(
                f"--{key}-col {override!r} not in adata.obs. "
                f"Available: {sorted(adata.obs.columns)}"
            )
        return override
    for name in OBS_ALIASES[key]:
        if name in adata.obs:
            return name
    raise KeyError(
        f"No obs column found for {key!r}; tried {OBS_ALIASES[key]}. "
        f"Pass --{key}-col explicitly. Available: {sorted(adata.obs.columns)}"
    )


def resolve_many(adata, keys, overrides=None, optional=()):
    """Resolve several logical keys at once.

    Keys listed in `optional` are omitted from the result when no matching
    obs column exists, instead of raising.
    """
    overrides = overrides or {}
    out = {}
    for k in keys:
        try:
            out[k] = resolve_obs(adata, k, overrides.get(k))
        except KeyError:
            if k in optional:
                log.info("no obs column for optional key %r; continuing without it", k)
                continue
            raise
    return out


def feature_index(adata, names):
    """Column positions for the var_names present in `names`."""
    present = [n for n in names if n in adata.var_names]
    missing = [n for n in names if n not in adata.var_names]
    if missing:
        log.warning("features absent from object: %s", missing)
    if not present:
        return np.array([], dtype=int), []
    return adata.var_names.get_indexer(present), present


def contaminant_features(adata, prefix: str = CONTAMINANT_PREFIX):
    return [v for v in adata.var_names if str(v).startswith(prefix)]


def raw_counts(adata, layer: str | None = None):
    """Return a CSR matrix of raw counts.

    Titer must be computed on unnormalised counts. If `layer` is given it is
    used; otherwise adata.raw is preferred over adata.X because the pipeline
    stores log-normalised values in X after integration.
    """
    if layer:
        if layer not in adata.layers:
            raise KeyError(f"layer {layer!r} not in {list(adata.layers)}")
        mat, names = adata.layers[layer], adata.var_names
    elif adata.raw is not None:
        mat, names = adata.raw.X, adata.raw.var_names
    else:
        mat, names = adata.X, adata.var_names
    mat = sp.csr_matrix(mat) if not sp.issparse(mat) else mat.tocsr()
    frac = float((mat.data % 1 != 0).mean()) if mat.data.size else 0.0
    if frac > 0.01:
        log.warning(
            "%.1f%% of non-zero values are non-integer: this matrix looks "
            "normalised, not raw. Titer computed on it will not be comparable "
            "to the genomic titer. Pass --counts-layer to override.",
            100 * frac,
        )
    return mat, pd.Index(names)


def column_sums(mat, cols):
    """Per-cell sum over a set of column positions, as a dense 1-D array."""
    if len(cols) == 0:
        return np.zeros(mat.shape[0])
    return np.asarray(mat[:, cols].sum(axis=1)).ravel()


def bail(reason, outputs, log_=None):
    """Write each declared output as a placeholder, then exit 0.

    An analysis that cannot run on the data in hand is a finding, not a
    pipeline failure. Exiting non-zero stops Snakemake and every job behind
    it, and leaves the declared outputs missing, so the workflow cannot even
    get past this rule on a later run. Instead each output is written
    carrying the reason, loudly enough that it is not mistaken for a result.
    """
    from pathlib import Path
    msg = str(reason)
    (log_ or log).error("NOT COMPUTED: %s", msg)
    for p in outputs:
        p = Path(p)
        p.parent.mkdir(parents=True, exist_ok=True)
        if p.suffix.lower() == ".pdf":
            import matplotlib
            matplotlib.use("Agg")
            import matplotlib.pyplot as plt
            import textwrap
            fig = plt.figure(figsize=(7, 3))
            fig.text(0.5, 0.5, "NOT COMPUTED\n\n" + "\n".join(textwrap.wrap(msg, 70)),
                     ha="center", va="center", fontsize=9)
            fig.savefig(p)
            plt.close(fig)
        else:
            pd.DataFrame([{"status": "not computed", "reason": msg}]).to_csv(p, index=False)
        (log_ or log).error("  wrote placeholder %s", p)
    sys.exit(0)


def _argv_opt(flag, default=None):
    """Read an option from sys.argv without re-declaring the parser."""
    for form in (flag, flag.replace("-", "_")):
        if form in sys.argv:
            i = sys.argv.index(form)
            if i + 1 < len(sys.argv):
                return sys.argv[i + 1]
        for a in sys.argv:
            if a.startswith(form + "="):
                return a.split("=", 1)[1]
    return default


def guard(main_fn, output_names):
    """Run main, and on any unhandled error write the outputs and exit 0.

    Snakemake treats a non-zero exit as a failed job and stops the workflow,
    taking every independent job with it. A revision analysis that cannot run
    should not do that: it should say so in its own outputs and let the rest
    of the pipeline finish. bail() already covers the conditions we predicted;
    this covers the ones we did not.
    """
    from pathlib import Path
    try:
        main_fn()
    except SystemExit:
        raise                      # bail() and argparse already decided the code
    except BaseException as exc:   # noqa: BLE001 - deliberate catch-all
        log.exception("unhandled error in %s", sys.argv[0])
        out = Path(_argv_opt("--output-dir", "."))
        fmt = {"stat": _argv_opt("--statistic", "stat"),
               "mito": _argv_opt("--mito", "mito")}
        names = [n.format(**fmt) if "{" in n else n for n in output_names]
        bail(f"{type(exc).__name__}: {exc}", [out / n for n in names])


def write_table(df: pd.DataFrame, path, **kwargs) -> None:
    df.to_csv(path, index=kwargs.pop("index", False), **kwargs)
    log.info("wrote %s (%d rows)", path, len(df))
