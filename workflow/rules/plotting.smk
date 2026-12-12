# =============================================================================
# Plotting Rules: Genome-Wide Copy-Ratio/BAF Plots & Summary QC (plotting.smk)
# =============================================================================
# Renders uncalibrated & purity/ploidy-calibrated genome-wide copy-ratio + BAF
# plots (WES via `cnvkit.py scatter`, WGS via `cnvkit_wgs_plot.py`) and stacks
# the 2D purity/ploidy grid-search landscape above the calibrated plot into one
# vertical QC summary PNG.
# =============================================================================

import shlex


def getCNS_forplot(wc):
    """Select the `.cns` track to plot: purity/ploidy-calibrated calls vs Pass-1 chrom-filtered calls."""
    if wc.calibrate == "calibrated":
        return wrkdir / (wc.tumour + "_" + wc.calibrate + ".cns")
    return wrkdir / "pass1" / (wc.tumour + ".filterchrom.cns")


def get_plot_purity_input(wc):
    """Declare estimator CSV as an explicit input of `rule plot` when used in the plot title."""
    if wc.calibrate == "calibrated" and not has_purity_ploidy_override:
        return wrkdir / purity_out_subdir / (wc.tumour + ".csv")
    return []


def get_plot_uncal_cns_input(wc):
    """Declare `_uncalibrated.cns` as an explicit input of `rule plot` for sex-title fallback."""
    if wc.calibrate == "calibrated":
        return wrkdir / (wc.tumour + "_uncalibrated.cns")
    return []


def get_plot_hp_flag_input(wc):
    """Declare high-purity checkpoint flag as an explicit input of calibrated `rule plot`."""
    if wc.calibrate == "calibrated" and enable_auto_hp:
        return wrkdir / purity_out_subdir / (wc.tumour + ".high_purity_check.txt")
    return []


def get_plot_vcf(wc):
    """Select germline VCF for plotting (Pass-1 VCF for uncalibrated; promoted winning VCF for calibrated)."""
    if not vcffilepath:
        return []
    if wc.calibrate == "calibrated":
        return wrkdir / "germline" / "germline.vcf"
    return wrkdir / "pass1" / "germline" / "germline.vcf"


# Step 9: Render genome-wide copy-ratio and BAF plots (custom script for WGS, `cnvkit.py scatter` for WES).
# Plot titles are formatted at shell runtime via `format_plot_title.py` so `rule plot`
# has 100% static Snakemake `params` (no file reads at DAG construction time).
rule plot:
    input:
        cnr=wrkdir / "{tumour}.filterchrom.cnr",
        calibrated_cns=getCNS_forplot,
        tumor_vcf=get_plot_vcf,
        purity_file=get_plot_purity_input,
        uncalibrated_cns=get_plot_uncal_cns_input,
        hp_flag=get_plot_hp_flag_input,
        title_script=workflow.basedir + "/scripts/format_plot_title.py",
        script=workflow.basedir + "/scripts/cnvkit_wgs_plot.py" if wgs_mode else [],
    output:
        plot_png=wrkdir / "{tumour}_{calibrate}.png",
    params:
        pid=shlex.quote(pid),
        mode_tag="TN" if rg_normal else "TO",
        config_sex_flag=(
            "--config-sex {}".format(shlex.quote(get_configured_sex_value()))
            if get_configured_sex_value()
            else ""
        ),
        override_flag=(
            "--purity-ploidy-override={}".format(shlex.quote(purity_ploidy_override))
            if has_purity_ploidy_override
            else ""
        ),
        use_purecn_flag="--use-purecn" if use_purecn else "",
        purity_file_flag=lambda wc, input: (
            "--purity-file {}".format(shlex.quote(str(input.purity_file)))
            if input.purity_file
            else ""
        ),
        uncal_cns_flag=lambda wc, input: (
            "--uncalibrated-cns {}".format(shlex.quote(str(input.uncalibrated_cns)))
            if input.uncalibrated_cns
            else ""
        ),
        hp_flag_arg=lambda wc, input: (
            "--hp-flag-file {}".format(shlex.quote(str(input.hp_flag)))
            if input.hp_flag
            else ""
        ),
        rg_normal_flag="-n {}".format(rg_normal) if (vcffilepath and rg_normal) else "",
        rg_tumour_flag="-i {}".format(rg_tumour) if (vcffilepath and rg_tumour) else "",
        wgs_vcf_flags=lambda wc, input: (
            "--vcf_file {} --rg_tumor {}".format(input.tumor_vcf, shlex.quote(rg_tumour))
            if input.tumor_vcf
            else ""
        ),
        wgs_fai_flag=(
            "--fai {}".format(shlex.quote(genome + ".fai"))
            if (genome and os.path.exists(genome + ".fai"))
            else ""
        ),
        vcf_flag=lambda wc, input: "-v {}".format(input.tumor_vcf) if input.tumor_vcf else "",
        wgs_mode="wgs_mode" if wgs_mode else "",
    conda:
        "../envs/plot.yaml"
    group:
        rule_group("postprocess")
    resources:
        mem_mb=8000,
        runtime=60,
    log:
        logdir / "plot_{tumour}_{calibrate}.log",
    shell:
        """
        TITLE=$(python {input.title_script} \
            --pid {params.pid} \
            --tumour {wildcards.tumour} \
            --calibrate {wildcards.calibrate} \
            --mode {params.mode_tag} \
            {params.config_sex_flag} \
            {params.purity_file_flag} \
            {params.uncal_cns_flag} \
            {params.hp_flag_arg} \
            {params.override_flag} \
            {params.use_purecn_flag} \
            2> {log})
        if [ "{params.wgs_mode}" = "wgs_mode" ]; then
            echo "Plotting genome-wide WGS coverage..." >> {log}
            python {input.script} \
                --cnr_file {input.cnr} \
                --cns_file {input.calibrated_cns} \
                {params.wgs_vcf_flags} \
                {params.wgs_fai_flag} \
                --sample_name "$TITLE" \
                --output_plot {output.plot_png} \
                >> {log} 2>&1
        else
            cnvkit.py scatter {input.cnr} \
                -s {input.calibrated_cns} \
                {params.vcf_flag} \
                -o {output.plot_png} \
                {params.rg_normal_flag} \
                {params.rg_tumour_flag} \
                --title "$TITLE" \
                --y-max 4 --y-min -4 --fig-size 10 5 \
                >> {log} 2>&1
        fi
        """


# Step 10 (fast estimator mode): Combine the 2D grid-search plot (top) and calibrated
# genome-wide plot (bottom) into one vertical QC summary PNG.
rule combine_summary_plot:
    input:
        grid_plot=wrkdir / "purity_ploidy_optimiser" / "{tumour}_grid_search.png",
        calibrated_plot=wrkdir / "{tumour}_calibrated.png",
        script=workflow.basedir + "/scripts/combine_summary_plot.py",
    output:
        summary_plot=wrkdir / "{tumour}_calibrated_summary.png",
    conda:
        "../envs/plot.yaml"
    group:
        rule_group("postprocess")
    resources:
        mem_mb=4000,
        runtime=15,
    log:
        logdir / "combine_summary_plot_{tumour}.log",
    shell:
        "python {input.script} "
        "--top {input.grid_plot} "
        "--bottom {input.calibrated_plot} "
        "--out {output.summary_plot} "
        "> {log} 2>&1"


# Step 11 (optional): Export calibrated `.cns`, `.seg`, `.png`, and `.csv` for
# alternative candidate solutions (#2-#5) into `alternatives/rank{r}_p{p}_psi{psi}/`.
# In `manual_review` mode, exports only when QC warnings fired, Flagged=TRUE, or
# Purity <= `low_purity_review_threshold` (default 0.30).
rule export_alternative_solutions:
    input:
        cns=wrkdir / "{tumour}_uncalibrated.cns",
        cnr=wrkdir / "{tumour}.cnr",
        germline_vcf=wrkdir / "germline" / "germline.vcf",
        purity_file=wrkdir / purity_out_subdir / "{tumour}.csv",
        solutions=wrkdir / purity_out_subdir / "{tumour}_solutions.tsv",
        call_script=workflow.basedir + "/scripts/cnvkit_call.py",
        wgs_plot_script=workflow.basedir + "/scripts/cnvkit_wgs_plot.py" if wgs_mode else [],
        script=workflow.basedir + "/scripts/export_alternatives.py",
    output:
        manifest=wrkdir / "alternatives" / "{tumour}_alternatives_manifest.tsv",
    params:
        mode=export_alternative_solutions,
        low_purity_threshold=low_purity_review_threshold,
        hp_threshold=auto_loh_purity_rescue_threshold,
        pid=shlex.quote(pid),
        rg_tumour=rg_tumour,
        rg_normal_flag="--rg-normal {}".format(rg_normal) if rg_normal else "",
        sex_override_flag=(
            "--sex-override {}".format(shlex.quote(get_configured_sex_value()))
            if get_configured_sex_value()
            else ""
        ),
        parx_flag=(
            "--parx-genome {}".format(get_parx_flag().split()[-1])
            if get_parx_flag()
            else ""
        ),
        wgs_flag="--wgs-mode" if wgs_mode else "",
        wgs_script_flag=lambda wc, input: (
            "--wgs-plot-script {}".format(input.wgs_plot_script) if wgs_mode else ""
        ),
        fai_flag=(
            "--fai {}".format(shlex.quote(genome + ".fai"))
            if (wgs_mode and genome and os.path.exists(genome + ".fai"))
            else ""
        ),
        z=0.01 if cell_line else 0.05,
        chromosomes=_FILTER_CHROMS,
        outdir=str(wrkdir / "alternatives"),
    conda:
        "../envs/plot.yaml"
    group:
        rule_group("postprocess")
    threads: 4
    resources:
        mem_mb=8000,
        runtime=60,
    log:
        logdir / "export_alternatives_{tumour}.log",
    shell:
        "python {input.script} "
        "--mode {params.mode} "
        "--low-purity-threshold {params.low_purity_threshold} "
        "--hp-threshold {params.hp_threshold} "
        "--purity-file {input.purity_file} "
        "--solutions-tsv {input.solutions} "
        "--cns {input.cns} "
        "--cnr {input.cnr} "
        "--germline-vcf {input.germline_vcf} "
        "--call-script {input.call_script} "
        "{params.wgs_flag} "
        "{params.wgs_script_flag} "
        "{params.fai_flag} "
        "--pid {params.pid} "
        "--tumour {wildcards.tumour} "
        "--rg-tumour {params.rg_tumour} "
        "{params.rg_normal_flag} "
        "{params.sex_override_flag} "
        "{params.parx_flag} "
        "--z-threshold {params.z} "
        "--chromosomes {params.chromosomes} "
        "--threads {threads} "
        "--outdir {params.outdir} "
        "--manifest {output.manifest} "
        "> {log} 2>&1"
