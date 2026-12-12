# =============================================================================
# Purity/Ploidy Inference (Fast Default + Optional PureCN), Auto High-Purity
# Checkpoint, Finalizers, and Copy-Number Calibration Rules (purity.smk)
# =============================================================================
# Every estimator rule is defined once and parameterized by `{run_pass}`
# (`pass1` or `high_purity`). All per-pass outputs are `temp(...)` intermediates;
# lightweight `shell:` finalizers promote the winning pass deliverables to
# canonical workdir paths (`germline/germline.vcf`, `{purity_out_subdir}/{tumour}.csv`,
# `{purity_out_subdir}/{tumour}_solutions.tsv`, `purity_ploidy_optimiser/{tumour}_anchor_variants.tsv`,
# and `purity_ploidy_optimiser/{tumour}_grid_search.png`).
# =============================================================================


def _ploidy_cli_flags(default_max=None):
    """Build `--min-ploidy ... --max-ploidy ...` CLI flags from config (default max ploidy: 6)."""
    parts = []
    if min_ploidy:
        parts.append("--min-ploidy {}".format(min_ploidy))
    eff_max = max_ploidy if max_ploidy else (str(default_max) if default_max is not None else "")
    if eff_max:
        parts.append("--max-ploidy {}".format(eff_max))
    return " ".join(parts)


def _fast_estimator_params():
    """Shared static CLI flags for `estimate_purity_ploidy.py`."""
    return {
        "rg_tumor_flag": "--rg-tumor {}".format(rg_tumour) if rg_tumour else "",
        "rg_normal_flag": "--rg-normal {}".format(rg_normal) if rg_normal else "",
        "genome_ver": cfg_str("genome_ver", "hg19"),
        "ploidy_flags": _ploidy_cli_flags(default_max="6.0"),
        "min_purity_flag": "--min-purity {}".format(min_purity) if min_purity else "",
        "max_purity_flag": "--max-purity {}".format(max_purity) if max_purity else "",
        "hp_thresh": auto_loh_purity_rescue_threshold,
        "recenter_baf_flag": "--recenter-baf" if recenter_baf else "",
        "manual_override_flags": manual_override_flags,
    }


_FAST_P = _fast_estimator_params()
_PURECN_PLOIDY_FLAGS = _ploidy_cli_flags(default_max="6")


# -----------------------------------------------------------------------------
# Fast Purity/Ploidy Estimator (Default, anchored on DLBCL GSM gene bodies)
# -----------------------------------------------------------------------------

rule estimate_purity_ploidy:
    input:
        cns=wrkdir / "{run_pass}" / "{tumour}.filterchrom.cns",
        germline_vcf=wrkdir / "{run_pass}" / "germline" / "germline.vcf",
        raw_vcf=vcffilepath if vcffilepath else [],
        anchor_genes=anchor_genes_file if anchor_genes_file else [],
        script=workflow.basedir + "/scripts/estimate_purity_ploidy.py",
    output:
        purity_file=temp(wrkdir / "{run_pass}" / "purity_ploidy_optimiser" / "{tumour}.csv"),
        solutions=temp(wrkdir / "{run_pass}" / "purity_ploidy_optimiser" / "{tumour}_solutions.tsv"),
        anchor_variants=temp(wrkdir / "{run_pass}" / "purity_ploidy_optimiser" / "{tumour}_anchor_variants.tsv"),
        grid_plot=temp(wrkdir / "{run_pass}" / "purity_ploidy_optimiser" / "{tumour}_grid_search.png"),
    params:
        out_prefix=lambda wc: str(wrkdir / wc.run_pass / "purity_ploidy_optimiser" / wc.tumour),
        sampleid=lambda wc: rg_tumour if rg_tumour else wc.tumour,
        rg_tumor_flag=_FAST_P["rg_tumor_flag"],
        rg_normal_flag=_FAST_P["rg_normal_flag"],
        genome_ver=_FAST_P["genome_ver"],
        anchor_flag=lambda wc, input: (
            "--anchor-genes {}".format(input.anchor_genes) if input.anchor_genes else ""
        ),
        ploidy_flags=_FAST_P["ploidy_flags"],
        min_purity_flag=_FAST_P["min_purity_flag"],
        max_purity_flag=_FAST_P["max_purity_flag"],
        hp_thresh=_FAST_P["hp_thresh"],
        recenter_baf_flag=_FAST_P["recenter_baf_flag"],
        manual_override_flags=_FAST_P["manual_override_flags"],
        pass_label_flag=lambda wc: (
            '--pass-label "Pass 2 LOH-Rescue"'
            if wc.run_pass == "high_purity"
            else (
                '--pass-label "Manual Override"'
                if has_purity_ploidy_override
                else ('--pass-label "Pass 1"' if enable_auto_hp else "")
            )
        ),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    resources:
        mem_mb=4000,
        runtime=30 if wgs_mode else 15,
    threads: 1
    log:
        logdir / "estimate_purity_ploidy_{run_pass}_{tumour}.log",
    shell:
        "python {input.script} "
        "--cns {input.cns} "
        "--germline-vcf {input.germline_vcf} "
        "--vcf {input.raw_vcf} "
        "{params.rg_tumor_flag} "
        "{params.rg_normal_flag} "
        "--genome {params.genome_ver} "
        "{params.anchor_flag} "
        "{params.ploidy_flags} "
        "{params.min_purity_flag} "
        "{params.max_purity_flag} "
        "--high-purity-threshold {params.hp_thresh} "
        "{params.recenter_baf_flag} "
        "{params.manual_override_flags} "
        "--sampleid {params.sampleid} "
        "--out {params.out_prefix} "
        "--grid-plot {output.grid_plot} "
        "{params.pass_label_flag} "
        "> {log} 2>&1"


# -----------------------------------------------------------------------------
# Optional Legacy PureCN Estimator (`purity_method: purecn`)
# -----------------------------------------------------------------------------

rule purecn:
    input:
        tumor_vcf=vcffilepath if vcffilepath else [],
        cnr=wrkdir / "{tumour}.filterchrom.cnr",
        seg=wrkdir / "{run_pass}" / "{tumour}.filterchrom.seg",
    output:
        purity_file=temp(wrkdir / "{run_pass}" / "purecn_run" / "{tumour}.csv"),
        rds_file=temp(wrkdir / "{run_pass}" / "purecn_run" / "{tumour}.rds"),
    params:
        out_dir=lambda wc: str(wrkdir / wc.run_pass / "purecn_run" / wc.tumour),
        sampleid=lambda wc: rg_tumour if rg_tumour else wc.tumour,
        genome_ver=cfg_str("genome_ver", "hg19"),
        ploidy=_PURECN_PLOIDY_FLAGS,
        parallel=lambda wc, threads: (
            "--parallel --cores {}".format(threads) if threads > 1 else ""
        ),
        purecn_extra=cfg_str("purecn_extra"),
    conda:
        "../envs/pureCN.yaml"
    group:
        rule_group("purecn")
    resources:
        mem_mb=int(config["purecn_mem"]) if "purecn_mem" in config else 8000,
        runtime=72 * 60 if wgs_mode else 12 * 60,
    threads: 2 if wgs_mode else 1
    log:
        logdir / "purecn_{run_pass}_{tumour}.log",
    shell:
        "mkdir -p $(dirname {params.out_dir}) && "
        "Rscript $CONDA_PREFIX/lib/R/library/PureCN/extdata/PureCN.R "
        "--out {params.out_dir} "
        "--sampleid {params.sampleid} "
        "--tumor {input.cnr} "
        "--seg-file {input.seg} "
        "--vcf {input.tumor_vcf} "
        "--genome {params.genome_ver} "
        "--fun-segmentation Hclust "
        "--min-base-quality 20 "
        "--force --post-optimize --seed 123 "
        "{params.ploidy} "
        "{params.parallel} "
        "{params.purecn_extra} "
        "> {log} 2>&1"


rule purecn_extract_solutions:
    input:
        rds_file=wrkdir / "{run_pass}" / "purecn_run" / "{tumour}.rds",
    output:
        solutions=temp(wrkdir / "{run_pass}" / "purecn_run" / "{tumour}_solutions.tsv"),
    conda:
        "../envs/pureCN.yaml"
    group:
        rule_group("purecn")
    resources:
        mem_mb=int(config["purecn_mem"]) if "purecn_mem" in config else 16000,
        runtime=15,
    threads: 1
    log:
        logdir / "extract_solutions_{run_pass}_{tumour}.log",
    script:
        "../scripts/extract_solution.R"


# -----------------------------------------------------------------------------
# High-Purity Checkpoint & Atomic Promotion Localrules
# (Plain `shell:` rules inheriting the master container: zero SLURM queue wait
# and zero recursive sub-Snakemake spawns.)
# -----------------------------------------------------------------------------

localrules:
    check_high_purity,
    finalize_germline_vcf,
    finalize_purity_csv,
    finalize_purity_solutions,
    finalize_anchor_variants,
    finalize_grid_plot,


_ESTIMATOR_SUBDIR = "purecn_run" if use_purecn else "purity_ploidy_optimiser"


# Evaluate Pass-1 purity/ploidy fit and branch DAG dynamically if high purity is detected.
# Lists Pass-1 cross-checkpoint `temp(...)` files as explicit inputs so Snakemake keeps
# them alive until `update_checkpoint_dependencies` connects Pass-1 or Pass-2 consumers,
# then automatically removes unneeded `temp(...)` files immediately afterward.
checkpoint check_high_purity:
    input:
        purity_file=wrkdir / "pass1" / _ESTIMATOR_SUBDIR / "{tumour}.csv",
        germline_vcf=wrkdir / "pass1" / "germline" / "germline.vcf",
        filterchrom_cns=wrkdir / "pass1" / "{tumour}.filterchrom.cns",
        filterchrom_cnr=wrkdir / "{tumour}.filterchrom.cnr",
        solutions=(
            wrkdir / "pass1" / _ESTIMATOR_SUBDIR / "{tumour}_solutions.tsv"
            if (not use_purecn or not wgs_mode)
            else []
        ),
        anchor_variants=(
            wrkdir / "pass1" / "purity_ploidy_optimiser" / "{tumour}_anchor_variants.tsv"
            if not use_purecn
            else []
        ),
        grid_plot=(
            wrkdir / "pass1" / "purity_ploidy_optimiser" / "{tumour}_grid_search.png"
            if not use_purecn
            else []
        ),
        script=workflow.basedir + "/scripts/check_high_purity.py",
    output:
        flag=wrkdir / purity_out_subdir / "{tumour}.high_purity_check.txt",
    params:
        threshold=auto_loh_purity_rescue_threshold,
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    log:
        logdir / "check_high_purity_{tumour}.log",
    shell:
        "python {input.script} "
        "--purity-file {input.purity_file} "
        "--threshold {params.threshold} "
        "--out {output.flag} "
        "--log {log}"


def _select_final_purity_csv(wc):
    """Route canonical `purecn/{tumour}.csv` to the winning pass & estimator."""
    return wrkdir / get_selected_pass(wc) / _ESTIMATOR_SUBDIR / (wc.tumour + ".csv")


def _select_final_solutions_tsv(wc):
    """Route canonical `purecn/{tumour}_solutions.tsv` to the winning pass & estimator."""
    return wrkdir / get_selected_pass(wc) / _ESTIMATOR_SUBDIR / (wc.tumour + "_solutions.tsv")


def _select_final_anchor_variants_tsv(wc):
    """Route canonical anchor-variant diagnostics TSV to Pass 1 or Pass 2 (fast estimator)."""
    return wrkdir / get_selected_pass(wc) / "purity_ploidy_optimiser" / (wc.tumour + "_anchor_variants.tsv")


def _select_final_grid_plot(wc):
    """Route canonical 2D grid-search PNG to Pass 1 or Pass 2 (fast estimator)."""
    return wrkdir / get_selected_pass(wc) / "purity_ploidy_optimiser" / (wc.tumour + "_grid_search.png")


# Promote winning germline VCF (`pass1` or widened `high_purity`) to workdir `germline/germline.vcf`.
rule finalize_germline_vcf:
    input:
        germline_vcf=get_final_germline_vcf,
    output:
        germline_vcf=wrkdir / "germline" / "germline.vcf",
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    shell:
        """
        mkdir -p "$(dirname {output.germline_vcf})"
        cp -f {input.germline_vcf} {output.germline_vcf}.tmp.$$ && mv -f {output.germline_vcf}.tmp.$$ {output.germline_vcf}
        """


rule finalize_purity_csv:
    input:
        purity_file=_select_final_purity_csv,
    output:
        purity_file=wrkdir / purity_out_subdir / "{tumour}.csv",
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    shell:
        """
        mkdir -p "$(dirname {output.purity_file})"
        cp -f {input.purity_file} {output.purity_file}.tmp.$$ && mv -f {output.purity_file}.tmp.$$ {output.purity_file}
        """


rule finalize_purity_solutions:
    input:
        solutions=_select_final_solutions_tsv,
    output:
        solutions=wrkdir / purity_out_subdir / "{tumour}_solutions.tsv",
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    shell:
        """
        mkdir -p "$(dirname {output.solutions})"
        cp -f {input.solutions} {output.solutions}.tmp.$$ && mv -f {output.solutions}.tmp.$$ {output.solutions}
        """


rule finalize_anchor_variants:
    input:
        anchor_variants=_select_final_anchor_variants_tsv,
    output:
        anchor_variants=wrkdir / "purity_ploidy_optimiser" / "{tumour}_anchor_variants.tsv",
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    shell:
        """
        mkdir -p "$(dirname {output.anchor_variants})"
        cp -f {input.anchor_variants} {output.anchor_variants}.tmp.$$ && mv -f {output.anchor_variants}.tmp.$$ {output.anchor_variants}
        """


rule finalize_grid_plot:
    input:
        grid_plot=_select_final_grid_plot,
    output:
        grid_plot=wrkdir / "purity_ploidy_optimiser" / "{tumour}_grid_search.png",
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    shell:
        """
        mkdir -p "$(dirname {output.grid_plot})"
        cp -f {input.grid_plot} {output.grid_plot}.tmp.$$ && mv -f {output.grid_plot}.tmp.$$ {output.grid_plot}
        """


# -----------------------------------------------------------------------------
# Absolute Copy-Number Calibration (`cnvkit_call.py`)
# -----------------------------------------------------------------------------
# Purity, ploidy, and chromosomal sex are resolved at runtime inside
# `cnvkit_call.py` via `--purity-file` (or static config overrides) so
# rule `params` never depend on intermediate output files.
rule calibratePurity:
    input:
        tumor_vcf=wrkdir / "germline" / "germline.vcf",
        cns=get_calibrated_input_cns,
        purity_file=(
            wrkdir / purity_out_subdir / "{tumour}.csv"
            if not has_purity_ploidy_override
            else []
        ),
        script=workflow.basedir + "/scripts/cnvkit_call.py",
    params:
        purity_ploidy_flag=purity_ploidy_override if has_purity_ploidy_override else "",
        purity_file_flag=lambda wc, input: (
            "--purity-file {}".format(input.purity_file)
            if (not has_purity_ploidy_override and input.purity_file)
            else ""
        ),
        sex_flag=get_configured_sex_flag(allow_purity_override=True),
        parx_flag=get_parx_flag(),
        rg_normal="-n {}".format(rg_normal) if rg_normal else "",
        rg_tumour=rg_tumour,
        z=0.01 if cell_line else 0.05,
    output:
        calibrated_cns=wrkdir / "{tumour}_calibrated.cns",
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("postprocess")
    resources:
        mem_mb=8000,
        runtime=15,
    log:
        logdir / "calibrate_calls_{tumour}.log",
    shell:
        "python {input.script} {input.cns} "
        "-v {input.tumor_vcf} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} "
        "{params.purity_ploidy_flag} "
        "{params.purity_file_flag} "
        "{params.sex_flag} "
        "{params.parx_flag} "
        "-o {output.calibrated_cns} "
        "-m clonal "
        "-z {params.z} "
        "--drop-low-coverage "
        "--center linear_mean "
        "> {log} 2>&1"
