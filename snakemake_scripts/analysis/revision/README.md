# Revision analyses and manuscript corrections

Everything here runs on data already in hand. No new sequencing is required.

## Contents

```
snakemake_scripts/analysis/      nine analysis scripts + shared helpers
cell_culture_system/
  Snakefile.revision             ten rules wrapping them
  config/config_revision.yaml    settings to merge into config/config.yaml
manuscript/
  Jacobs_2026_manuscript_tracked_changes.docx
  manuscript_change_log.csv
  edits.py                       the edit list, as source
  build_tracked.py               regenerates the .docx from edits.py
```

## Running the analyses

Merge the config, then add to the main Snakefile:

```python
include: "Snakefile.revision"
```

and add `REVISION_TARGETS` to `rule all`'s input, or run the rules directly:

```bash
snakemake --profile slurm revision_all
```

Scripts import `revision_common.py` from the same directory, so the rules add
nothing to `PYTHONPATH`; run them standalone from that directory if needed.

### Order

`revision_titer_summary` first. It decides whether the per-cell titer value
survives, and the framing of the Results depends on the answer. Then
`revision_titer_vs_genomic`, then everything else in any order.

### One input the pipeline does not currently produce

`integrate.py` strips `GQX67*` and `16S_*` features before HVG selection, so
titer cannot be recomputed from `integrated_with_cellcycle.h5ad`. Point
`revision_raw_counts_h5ad` at an object that still carries them. If none was
kept, rerun the concatenation step with the feature-removal block disabled.
Every other rule runs on `integrated_by_cellcycle.h5ad` as it stands.

### Column names

Scripts resolve obs columns by alias (`wolbachia_titer`, `bio_condition`,
`method`, `replicate`, `leiden`, `cyclum_stage`) and fail with the available
column list rather than a KeyError. Override any of them with
`--titer-col`, `--condition-col` and so on.

## What each script answers

| Script | Reviewer point | Output that goes in the response |
| --- | --- | --- |
| `recompute_titer_summary.py` | R3 major 1, R1 major 3 | `titer_discrimination.csv`: infected/uninfected separation per platform, for mean, median and pseudobulk, before and after decontamination |
| `decontamination_effect.py` | R3 major 1 | Paired before/after panel, the supplemental figure currently missing |
| `titer_vs_genomic.py` | R1 major 3 | Spearman against Tn5 titer, plus a log-log slope that tests for the saturation R1 predicts |
| `d1_mock_sv_baseline.py` | R2, R1 major 1 | `d1_marker_survival.csv`: which Day 1 markers survive when the mock shell vial is the baseline |
| `within_platform_titer.py` | R3 major 2 | Titer-to-state association within PIPseq alone versus pooled |
| `replicate_level_stats.py` | R1 major 2 | Library-level re-tests with effect sizes; no p-value where fewer than four libraries per arm |
| `dataset_composition_table.py` | R3 major 2, R1 minor | Dataset inventory and `cluster_dominance.csv`, for the cluster-identity audit |
| `culture_drift_control.py` | R1 major 1 | Pilot versus post-thaw drift in the untreated controls, against the infection effect as a yardstick |
| `ddr_gene_dynamics.py` | supports the reframe | DDR and checkpoint scores against titer, phase and pseudotime |

## Two things the scripts will not do for you

**Decide the framing.** If the PIPseq per-cell titer does not discriminate,
titer stops being an axis and the cell-cycle result has to be reported by
infection status and timepoint instead. Decide that after
`revision_titer_summary` and before rewriting the Results.

**Interpret the Day 1 result.** Re-baselining against the mock will probably
weaken the first of the four waves. That is the correct outcome, not a bug.

## Manuscript corrections

`Jacobs_2026_manuscript_tracked_changes.docx` carries 37 corrections as real
Word tracked changes, each acceptable or rejectable individually, plus a
closing table of 23 items that need a number from the reanalysis or a
decision from you.

Only unambiguous fixes were applied. Anything needing data is in the table,
not in the text. Three applied changes are marked VERIFY or CONFIRM in the
change log because they rest on an inference from elsewhere in the manuscript:

- the cluster 9 to cluster 11 substitution in the Conclusion
- the 10X chemistry version
- the imaging segmentation channel

**Citations.** The source was converted from the Google Doc, so Paperpile
field codes are not preserved; citation markers are plain text. If you work in
the Google Doc instead, `manuscript_change_log.csv` gives every find and
replace pair so you can apply them there with suggesting mode on.
