# =============================================================================
# Preprocessing Rules: Binning, Coverage, Reference & Copy-Ratio Fix (preprocessing.smk)
# =============================================================================
# Covers everything from BAM/CRAM (or direct tumour `.cnn` + `reference`) up to
# normalized bin-level log2 copy ratios (`{sample}.cnr` in workdir):
#   createEmptyAntitarget, autoBin, createCoverage, createFlatReference,
#   reference (`batch_output/` intermediates), and fix (`{sample}.cnr`).
# =============================================================================


def getBam(wildcards):
    """Resolve a `{sample}` prefix back to its BAM/CRAM path from config."""
    bam_files = ([tumour_bam_file] if tumour_bam_file else []) + list(normal_bam_file)
    for bam in bam_files:
        if getoutputprefix(bam) == wildcards.sample:
            return bam
    raise ValueError(
        "No configured BAM/CRAM file matches sample prefix '{}'. "
        "Available prefixes: {}".format(
            wildcards.sample, [getoutputprefix(b) for b in bam_files]
        )
    )


def get_fix_target_cnn(wildcards):
    """Select tumour target `.cnn`: direct config input or `createCoverage` output."""
    if from_cnn:
        return tumour_target_cnn
    return wrkdir / "batch_output" / (tumour_prefix + ".targetcoverage.cnn")


def get_fix_antitarget_cnn(wildcards):
    """Select tumour antitarget `.cnn`: direct config input, coverage output, or empty file."""
    if wgs_mode:
        return wrkdir / "batch_output" / "antitargetcoverage.cnn"
    if from_cnn:
        return (
            tumour_antitarget_cnn
            if tumour_antitarget_cnn
            else wrkdir / "batch_output" / "antitargetcoverage.cnn"
        )
    return wrkdir / "batch_output" / (tumour_prefix + ".antitargetcoverage.cnn")


def get_fix_reference(wildcards):
    """Select CNVkit reference `.cnn`: pre-built config ref, pooled normal ref, or flat ref."""
    if reference:
        return reference
    if normal_bam_file:
        return wrkdir / "batch_output" / "reference.cnn"
    return wrkdir / "batch_output" / "FlatReference.cnn"


# Step 0 (WGS or target-only `.cnn` mode): Create an empty antitarget `.cnn` placeholder
# cleanly as a DAG node via `shell:` (zero sub-Snakemake spawn).
rule createEmptyAntitarget:
    output:
        antitarget=wrkdir / "batch_output" / "antitargetcoverage.cnn",
    resources:
        mem_mb=500,
        runtime=10,
        nodes=1,
    log:
        logdir / "createEmptyAntitarget.log",
    shell:
        """
        mkdir -p "$(dirname {output.antitarget})" "$(dirname {log})"
        : > {output.antitarget}
        echo "Created empty antitargetcoverage.cnn placeholder." > {log}
        """


# Step 1: Infer target & antitarget bin sizes from BAM coverage and strip non-canonical contigs.
# Supports both WES (`-t target_file`) and WGS (`-m wgs`, optional `-b bin_size`).
rule autoBin:
    input:
        bam=normal_bam_file + ([tumour_bam_file] if tumour_bam_file else []),
        mapping_file=mapping_file,
        target_file=target_file if (target_file and not wgs_mode) else [],
        genome=genome,
    output:
        target=wrkdir / "batch_output" / "target.bed",
        antitarget=wrkdir / "batch_output" / "antitarget.bed",
    params:
        mode_flag="-m wgs" if wgs_mode else "",
        target_flag=lambda wc, input: "-t {}".format(input.target_file) if input.target_file else "",
        bin_size_flag="-b {}".format(bin_size) if bin_size else "",
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("bin_and_ref")
    log:
        logdir / "autoBin.log",
    resources:
        mem_mb=4000,
        runtime=120,
    shell:
        "cnvkit.py autobin {input.bam} "
        "-f {input.genome} "
        "-g {input.mapping_file} "
        "{params.mode_flag} "
        "{params.target_flag} "
        "{params.bin_size_flag} "
        "--target-output-bed {output.target} "
        "--antitarget-output-bed {output.antitarget} "
        "> {log} 2>&1 && "
        "([ -f {output.antitarget} ] || : > {output.antitarget}) && "
        "python {workflow.basedir}/scripts/remove_contigs.py "
        "{output.target} {output.antitarget} "
        ">> {log} 2>&1"


# Step 2: Compute per-bin target and antitarget read depth with mosdepth.
rule createCoverage:
    input:
        bam=getBam,
        target=wrkdir / "batch_output" / "target.bed",
        antitarget=wrkdir / "batch_output" / "antitarget.bed",
        genome=genome,
        script=workflow.basedir + "/scripts/createCoverage.py",
    output:
        cov_target=wrkdir / "batch_output" / "{sample}.targetcoverage.cnn",
        cov_antitarget=wrkdir / "batch_output" / "{sample}.antitargetcoverage.cnn",
        mosdepth_folder=temp(directory(wrkdir / "mosdepth.{sample}")),
    conda:
        "../envs/coverage.yaml"
    group:
        rule_group("coverage")
    threads: 4
    log:
        logdir / "createCoverage.{sample}.log",
    resources:
        mem_mb=4000,
        runtime=240,
    shell:
        "python {input.script} "
        "--bam {input.bam} "
        "--target {input.target} "
        "--antitarget {input.antitarget} "
        "--ref {input.genome} "
        "--threads {threads} "
        "--mosdepth_folder {output.mosdepth_folder} "
        "--cov_target {output.cov_target} "
        "--cov_antitarget {output.cov_antitarget} "
        "> {log} 2>&1"


# Step 3a: Flat reference fallback when neither `reference` nor `normal_bam_file` is provided.
# Uses the exact `batch_output/target.bed` and `batch_output/antitarget.bed` emitted by `autoBin`.
rule createFlatReference:
    input:
        genome=genome,
        targets=wrkdir / "batch_output" / "target.bed",
        antitargets=(
            wrkdir / "batch_output" / "antitarget.bed" if not wgs_mode else []
        ),
    output:
        flatreference=wrkdir / "batch_output" / "FlatReference.cnn",
    params:
        antitarget_arg=lambda wc, input: (
            "-a {}".format(input.antitargets) if not wgs_mode else ""
        ),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("bin_and_ref")
    resources:
        mem_mb=8000,
        runtime=60,
    log:
        logdir / "flatRef.log",
    shell:
        "cnvkit.py reference "
        "-o {output.flatreference} "
        "-f {input.genome} "
        "-t {input.targets} "
        "{params.antitarget_arg} "
        "> {log} 2>&1"


# Step 3b: Pool normal `.cnn` coverage tables into a GC/edge-bias-corrected CNVkit reference.
# (Bypassed automatically when `reference` is provided or `normal_bam_file` is empty,
# in which case `createFlatReference` is used.)
rule reference:
    input:
        normals=expand(
            wrkdir / "batch_output" / "{normal}.{target}coverage.cnn",
            normal=[getoutputprefix(i) for i in normal_bam_file],
            target=["target", "antitarget"] if not wgs_mode else ["target"],
        ),
        genome=genome,
    output:
        reference=wrkdir / "batch_output" / "reference.cnn",
    params:
        no_edge="--no-edge" if wgs_mode else "",
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "reference.log",
    resources:
        mem_mb=4000,
        runtime=120,
    shell:
        "cnvkit.py reference {input.normals} "
        "--fasta {input.genome} "
        "-o {output.reference} "
        "{params.no_edge} "
        "> {log} 2>&1"


# Step 4: Normalize tumour target + antitarget coverage against the reference to produce `.cnr`.
# In WES mode with `loess_denoise: true` (default), applies post-`fix` modal-masked multiscale
# GC LOESS drift removal (Target-fitted local + 100 kb + 1 Mb, transferring 100 kb + 1 Mb onto
# Antitargets) directly after `cnvkit.py fix`.
rule fix:
    input:
        target_cnn=get_fix_target_cnn,
        antitarget_cnn=get_fix_antitarget_cnn,
        reference=get_fix_reference,
        loess_script=workflow.basedir + "/scripts/denoise_cnr_loess.py" if loess_denoise else [],
        gc_tracks=gc_tracks_file if (loess_denoise and gc_tracks_file) else [],
        genome_fa=genome if (loess_denoise and (not gc_tracks_file) and genome) else [],
    output:
        cnr=wrkdir / "{sample}.cnr",
    params:
        no_edge="--no-edge" if wgs_mode else "",
        loess_enabled="1" if loess_denoise else "0",
        loess_mode=loess_mode,
        loess_at_flag="--apply-broad-to-antitarget" if loess_apply_broad_to_antitarget else "",
        gc_tracks_flag=lambda wc, input: (
            "--fasta-gc-npz {}".format(input.gc_tracks) if input.gc_tracks else ""
        ),
        fasta_flag=lambda wc, input: (
            "--fasta {}".format(input.genome_fa) if input.genome_fa else ""
        ),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "fix.{sample}.log",
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        """
        if [ "{params.loess_enabled}" = "1" ]; then
            cnvkit.py fix {input.target_cnn} {input.antitarget_cnn} {input.reference} \
                -o {output.cnr}.raw.tmp \
                {params.no_edge} \
                > {log} 2>&1
            python {input.loess_script} \
                --cnr-in {output.cnr}.raw.tmp \
                --reference-cnn {input.reference} \
                {params.gc_tracks_flag} \
                {params.fasta_flag} \
                --cnr-out {output.cnr} \
                --mode {params.loess_mode} \
                {params.loess_at_flag} \
                --stats-json {output.cnr}.loess_stats.json \
                >> {log} 2>&1
            rm -f {output.cnr}.raw.tmp
        else
            cnvkit.py fix {input.target_cnn} {input.antitarget_cnn} {input.reference} \
                -o {output.cnr} \
                {params.no_edge} \
                > {log} 2>&1
        fi
        """
