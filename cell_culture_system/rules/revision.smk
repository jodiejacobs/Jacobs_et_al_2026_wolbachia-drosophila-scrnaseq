# Revision analyses for the resubmission.
#
# Included by the main Snakefile before rule all, which pulls in
# REVISION_TARGETS. Settings live in config/config.yaml with the other
# pipeline settings.
#
# Every rule here runs on data already in hand. Nothing requires new
# sequencing. Config keys are read with config.get() and fall back to the
# paths below, so config/config.yaml only needs the keys you want to change.

REVISION_DIR = "results/revision"

REVISION_TARGETS = [
    f"{REVISION_DIR}/titer_summary/titer_summary_per_sample.csv",
    f"{REVISION_DIR}/titer_summary/titer_discrimination.csv",
    f"{REVISION_DIR}/decontamination/decontamination_effect_pseudobulk_no_mito.csv",
    f"{REVISION_DIR}/within_platform/within_platform_summary.csv",
    f"{REVISION_DIR}/d1_mock_baseline/d1_marker_survival.csv",
    f"{REVISION_DIR}/replicate_stats/library_level_tests.csv",
    f"{REVISION_DIR}/composition/cluster_dominance.csv",
    f"{REVISION_DIR}/ddr/ddr_library_level_tests.csv",
    *[f"{REVISION_DIR}/cell_cycle/{p}/phase_by_library.csv"
      for p in config.get("cell_cycle_platforms", ["pipseq", "10x"])],
    f"{REVISION_DIR}/cross_kit/cell_cycle_concordance.csv",
]

# titer_vs_genomic and culture_drift need inputs the pipeline does not
# produce, so they are requested only when their config keys are set.
if config.get("genomic_titer_table"):
    REVISION_TARGETS.append(f"{REVISION_DIR}/titer_vs_genomic/titer_vs_genomic_fits.csv")
if config.get("pilot_replicates") or config.get("run_batch_col"):
    REVISION_TARGETS.append(f"{REVISION_DIR}/drift/culture_drift_summary.csv")

REVISION_SCRIPTS = config.get("revision_script_dir", "../snakemake_scripts/analysis/revision")
# SCANPY_ENV comes from the main Snakefile (config["scanpy_env"]).

# The clustered, annotated object used for everything cell-state related.
# The cell cycle is projected once per kit. PIPseq is the main arm: it carries
# the whole time course, and every analysis below is restricted to one
# chemistry so the kit difference cannot be mistaken for biology.
MAIN_PLAT = config.get("revision_platform", "pipseq")
ANNOTATED_H5AD = config.get(
    "revision_annotated_h5ad",
    f"results/integrated/integrated_by_cellcycle_{MAIN_PLAT}.h5ad",
)
# Reference + query object. ANNOTATED_H5AD holds query cells only, so the
# uninfected JW18DOX-Ctrl control is absent from it: any rule that needs an
# uninfected baseline must read this one instead.
ANNOTATED_WITH_REF = config.get(
    "revision_annotated_with_reference_h5ad",
    ANNOTATED_H5AD.replace(".h5ad", "_combined_cc.h5ad"),
)
# Titer recomputation reads wolbachia_16S_counts and host_rRNA_counts, which
# snakemake_scripts/filtering/titer.py writes per sample and integration
# carries through in obs, so the annotated object is enough. Point
# revision_raw_counts_h5ad at an object that still carries the GQX67* and
# 16S_* features only to reproduce the superseded denominator; no rule
# produces such an object, so it must be made by hand.
RAW_COUNTS_H5AD = config.get("revision_raw_counts_h5ad", "") or ANNOTATED_H5AD


rule revision_all:
    input:
        REVISION_TARGETS


rule revision_titer_summary:
    """Recompute per-sample titer three ways, pre/post decontamination.

    Answers Reviewer 3 major 1 and Reviewer 1 major 3.
    """
    input:
        h5ad = ANNOTATED_WITH_REF
    output:
        per_sample    = f"{REVISION_DIR}/titer_summary/titer_summary_per_sample.csv",
        per_condition = f"{REVISION_DIR}/titer_summary/titer_summary_per_condition.csv",
        discrimination= f"{REVISION_DIR}/titer_summary/titer_discrimination.csv"
    params:
        script     = f"{REVISION_SCRIPTS}/recompute_titer_summary.py",
        outdir     = f"{REVISION_DIR}/titer_summary",
        layer_flag = ("--counts-layer " + config["revision_counts_layer"]
                      if config.get("revision_counts_layer") else ""),
        min_den    = config.get("revision_min_denominator", 0),
        uninfected = config.get("uninfected_control_condition", "JW18DOX-Ctrl"),
        infected   = config.get("infected_control_condition", "JW18wMel-Ctrl")
    log:
        "logs/revision/titer_summary.log"
    threads: 2
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "2:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --min-denominator {params.min_den} \
            --uninfected-condition {params.uninfected} \
            --infected-condition {params.infected} \
            {params.layer_flag} \
            --verbose
        """


rule revision_decontamination_effect:
    """Paired before/after panel for contaminant 16S removal (Reviewer 3)."""
    input:
        summary = f"{REVISION_DIR}/titer_summary/titer_summary_per_sample.csv"
    output:
        table = f"{REVISION_DIR}/decontamination/decontamination_effect_pseudobulk_no_mito.csv",
        tests = f"{REVISION_DIR}/decontamination/decontamination_effect_tests.csv",
        plot  = f"{REVISION_DIR}/decontamination/decontamination_effect_pseudobulk_no_mito.pdf"
    params:
        script = f"{REVISION_SCRIPTS}/decontamination_effect.py",
        outdir = f"{REVISION_DIR}/decontamination"
    log:
        "logs/revision/decontamination_effect.log"
    threads: 1
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = 8000,
        slurm_time      = "30:00"
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --summary {input.summary} \
            --output-dir {params.outdir} \
            --statistic pseudobulk --mito no_mito --verbose
        """


rule revision_titer_vs_genomic:
    """Pseudobulk proxy against Tn5 genomic titer (Reviewer 1 major 3).

    config["genomic_titer_table"] must point at a CSV with columns
    condition, replicate, genomic_titer.
    """
    input:
        summary = f"{REVISION_DIR}/titer_summary/titer_summary_per_sample.csv",
        genomic = config.get("genomic_titer_table", "config/genomic_titer.csv")
    output:
        fits    = f"{REVISION_DIR}/titer_vs_genomic/titer_vs_genomic_fits.csv",
        matched = f"{REVISION_DIR}/titer_vs_genomic/titer_vs_genomic_matched.csv",
        plot    = f"{REVISION_DIR}/titer_vs_genomic/titer_vs_genomic.pdf"
    params:
        script = f"{REVISION_SCRIPTS}/titer_vs_genomic.py",
        outdir = f"{REVISION_DIR}/titer_vs_genomic",
        scale  = config.get("genomic_titer_scale", "proportion"),
        target = config.get("titer_mode", "ratio")
    log:
        "logs/revision/titer_vs_genomic.log"
    threads: 1
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = 8000,
        slurm_time      = "30:00"
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --summary {input.summary} \
            --genomic {input.genomic} \
            --genomic-scale {params.scale} \
            --target-scale {params.target} \
            --output-dir {params.outdir} --verbose
        """


rule revision_within_platform_titer:
    """Titer-to-cell-state associations within each platform (Reviewer 3 major 2)."""
    input:
        h5ad = ANNOTATED_H5AD
    output:
        summary = f"{REVISION_DIR}/within_platform/within_platform_summary.csv",
        by_clus = f"{REVISION_DIR}/within_platform/within_platform_titer_by_cluster.csv"
    params:
        script = f"{REVISION_SCRIPTS}/within_platform_titer.py",
        outdir = f"{REVISION_DIR}/within_platform",
        pt_col = config.get("pseudotime_col", "sceptic_pseudotime"),
        n_q    = config.get("titer_quantiles", 4)
    log:
        "logs/revision/within_platform_titer.log"
    threads: 2
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "2:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --pseudotime-col {params.pt_col} \
            --n-quantiles {params.n_q} --verbose
        """


rule revision_d1_mock_baseline:
    """Re-run Day 1 against the mock shell-vial control (Reviewer 2)."""
    input:
        h5ad = ANNOTATED_WITH_REF
    output:
        composition = f"{REVISION_DIR}/d1_mock_baseline/d1_cluster_composition.csv",
        survival    = f"{REVISION_DIR}/d1_mock_baseline/d1_marker_survival.csv",
        vs_mock     = f"{REVISION_DIR}/d1_mock_baseline/d1_markers_vs_mock_sv.csv"
    params:
        script    = f"{REVISION_SCRIPTS}/d1_mock_sv_baseline.py",
        outdir    = f"{REVISION_DIR}/d1_mock_baseline",
        untreated = config.get("uninfected_control_condition", "JW18DOX-Ctrl"),
        mock      = config.get("mock_sv_condition", "JW18DOX-SV-D1"),
        d1        = config.get("infected_d1_condition", "JW18wMel-SV-D1"),
        platform  = config.get("revision_platform", "pipseq"),
        top_n     = config.get("cluster_marker_top_n_revision", 50)
    log:
        "logs/revision/d1_mock_baseline.log"
    threads:
        config.get("revision_threads", 8)
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "4:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --untreated {params.untreated} \
            --mock-sv {params.mock} \
            --infected-d1 {params.d1} \
            --platform {params.platform} \
            --top-n {params.top_n} --verbose
        """


rule revision_replicate_level_stats:
    """Library-level re-tests of the principal comparisons (Reviewer 1 major 2)."""
    input:
        h5ad = ANNOTATED_H5AD
    output:
        values = f"{REVISION_DIR}/replicate_stats/library_level_values.csv",
        tests  = f"{REVISION_DIR}/replicate_stats/library_level_tests.csv"
    params:
        script   = f"{REVISION_SCRIPTS}/replicate_level_stats.py",
        outdir   = f"{REVISION_DIR}/replicate_stats",
        platform = config.get("revision_platform", "pipseq"),
        genes_flag = ("--genes " + config["revision_gene_list"]
                      if config.get("revision_gene_list") else "")
    log:
        "logs/revision/replicate_level_stats.log"
    threads: 2
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "2:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --platform {params.platform} \
            {params.genes_flag} \
            --verbose
        """


rule revision_composition_table:
    """Dataset inventory and cluster composition (Reviewer 3 major 2)."""
    input:
        h5ad = ANNOTATED_H5AD
    output:
        inventory = f"{REVISION_DIR}/composition/dataset_inventory.csv",
        clusters  = f"{REVISION_DIR}/composition/cluster_composition.csv",
        dominance = f"{REVISION_DIR}/composition/cluster_dominance.csv"
    params:
        script = f"{REVISION_SCRIPTS}/dataset_composition_table.py",
        outdir = f"{REVISION_DIR}/composition",
        pt_col = config.get("pseudotime_col", "sceptic_pseudotime")
    log:
        "logs/revision/composition_table.log"
    threads: 1
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 32000),
        slurm_time      = "1:00:00"
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --pseudotime-col {params.pt_col} --verbose
        """


rule revision_culture_drift:
    """Pilot vs post-thaw drift in the untreated control lines (Reviewer 1 major 1)."""
    input:
        h5ad = ANNOTATED_WITH_REF
    output:
        summary = f"{REVISION_DIR}/drift/culture_drift_summary.csv"
    params:
        script    = f"{REVISION_SCRIPTS}/culture_drift_control.py",
        outdir    = f"{REVISION_DIR}/drift",
        platform  = config.get("revision_platform", "pipseq"),
        batch_flag = ("--batch-col " + config["run_batch_col"]
                      if config.get("run_batch_col") else ""),
        pilot_flag = ("--pilot-replicates " + config["pilot_replicates"]
                      if config.get("pilot_replicates") else ""),
        controls  = config.get("control_conditions", "JW18DOX-Ctrl,JW18wMel-Ctrl")
    log:
        "logs/revision/culture_drift.log"
    threads: 2
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "2:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --platform {params.platform} \
            --control-conditions {params.controls} \
            {params.batch_flag} \
            {params.pilot_flag} \
            --verbose
        """


rule revision_ddr_dynamics:
    """DNA damage response scores against titer, phase and pseudotime.

    Supports the reframe around the cell-cycle phenotype.
    """
    input:
        h5ad    = ANNOTATED_H5AD,
        mapping = config["transcripts_to_genes"]
    output:
        coverage = f"{REVISION_DIR}/ddr/ddr_gene_set_coverage.csv",
        tests    = f"{REVISION_DIR}/ddr/ddr_library_level_tests.csv"
    params:
        script   = f"{REVISION_SCRIPTS}/ddr_gene_dynamics.py",
        outdir   = f"{REVISION_DIR}/ddr",
        platform = config.get("revision_platform", "pipseq"),
        pt_col   = config.get("pseudotime_col", "sceptic_pseudotime"),
        tradeseq = config.get(
            "tradeseq_summary",
            "results/pseudotime_genes/wolbachia_infection/summary_dynamic_genes.csv"),
        gene_sets_flag = ("--gene-sets " + config["ddr_gene_sets"]
                          if config.get("ddr_gene_sets") else "")
    log:
        "logs/revision/ddr_dynamics.log"
    threads: 4
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "2:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --gene-id-map {input.mapping} \
            --platform {params.platform} \
            --pseudotime-col {params.pt_col} \
            --tradeseq {params.tradeseq} \
            {params.gene_sets_flag} \
            --verbose
        """


rule revision_cell_cycle_markers:
    wildcard_constraints:
        plat = "pipseq|10x"
    """Cell cycle by phase, and how infection changes it.

    Phases come from Cyclum, anchored to the markers and transferred to the
    query cells by kNN (see anchor_cyclum_phase and transfer_cell_cycle_labels).
    Cyclum is the caller because its proportions are credible, whereas
    score_genes_cell_cycle puts ~60% of PIPseq cells in S on gene sets that are
    only 16-17/24 (S) and 10/17 (G2/M) complete, which biases phase calls
    toward S. The marker scores still anchor the names and are reported, but
    they do not assign the phase.

    Reads the reference + query object, because the uninfected baseline is
    absent from the query-only one.
    """
    input:
        h5ad = "results/integrated/integrated_by_cellcycle_{plat}_combined_cc.h5ad"
    output:
        by_library  = f"{REVISION_DIR}/cell_cycle/{{plat}}/phase_by_library.csv",
        by_condition= f"{REVISION_DIR}/cell_cycle/{{plat}}/phase_by_condition.csv",
        contrast    = f"{REVISION_DIR}/cell_cycle/{{plat}}/phase_infected_vs_uninfected.csv",
        vs_titer    = f"{REVISION_DIR}/cell_cycle/{{plat}}/score_vs_titer_by_library.csv",
        ddr         = f"{REVISION_DIR}/cell_cycle/{{plat}}/ddr_by_phase.csv",
        confounds   = f"{REVISION_DIR}/cell_cycle/{{plat}}/cell_cycle_confounds.csv",
        plot        = f"{REVISION_DIR}/cell_cycle/{{plat}}/cell_cycle_markers.pdf"
    params:
        script     = f"{REVISION_SCRIPTS}/cell_cycle_markers.py",
        outdir     = f"{REVISION_DIR}/cell_cycle/{{plat}}",
        uninfected = config.get("uninfected_control_condition", "JW18DOX-Ctrl"),
        # The transferred Cyclum phase, set on every cell. Fall back to the
        # marker column only by changing this.
        phase_col  = config.get("cell_cycle_phase_col", "cc_phase"),
        # The DDR sets are FlyBase symbols; var_names are FBgn ids. Without
        # this map every set scores zero genes, silently.
        t2g        = config["transcripts_to_genes"],
        platform   = "{plat}"
    log:
        "logs/revision/cell_cycle_markers_{plat}.log"
    threads: 4
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = config.get("revision_mem", 64000),
        slurm_time      = config.get("revision_time", "2:00:00")
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --input {input.h5ad} \
            --output-dir {params.outdir} \
            --uninfected {params.uninfected} \
            --phase-col {params.phase_col} \
            --t2g {params.t2g} \
            --platform {params.platform} --verbose
        """


rule revision_cross_kit_cell_cycle:
    """Does the cell-cycle signal reproduce in the second kit?

    Each kit was analysed independently, with its own uninfected reference and
    no correction between them, so agreement here is replication rather than
    an artefact of having aligned the kits to each other. Only the stable
    infection and D1 contrasts exist in both kits.
    """
    input:
        tables = expand(f"{REVISION_DIR}/cell_cycle/{{plat}}/phase_by_library.csv",
                        plat=config.get("cell_cycle_platforms", ["pipseq", "10x"]))
    output:
        concordance = f"{REVISION_DIR}/cross_kit/cell_cycle_concordance.csv",
        fractions   = f"{REVISION_DIR}/cross_kit/phase_fractions_by_kit.csv"
    params:
        script = f"{REVISION_SCRIPTS}/cross_kit_cell_cycle.py",
        outdir = f"{REVISION_DIR}/cross_kit",
        kits   = " ".join(config.get("cell_cycle_platforms", ["pipseq", "10x"])),
        min_effect = config.get("cross_kit_min_effect", 0.05)
    log:
        "logs/revision/cross_kit_cell_cycle.log"
    threads: 1
    resources:
        slurm_partition = config.get("revision_partition", "medium"),
        mem_mb          = 8000,
        slurm_time      = "30:00"
    shell:
        """
        exec > {log} 2>&1
        source $(dirname $(dirname $(which conda)))/etc/profile.d/conda.sh
        conda activate {SCANPY_ENV}

        python {params.script} \
            --phase-tables {input.tables} \
            --kits {params.kits} \
            --min-effect {params.min_effect} \
            --output-dir {params.outdir} --verbose
        """
