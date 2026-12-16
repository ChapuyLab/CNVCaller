# =============================================================================
# Copy-Number Segmentation, Segment Metrics, Median Centering & SEG Export
# (segmentation.smk)
# =============================================================================
# Every segmentation step is defined once and parameterized by `{run_pass}`
# (`pass1` or `high_purity`). All per-pass intermediates are marked `temp(...)`,
# while Pass-1 `{tumour}_uncalibrated.cns` is promoted to the workdir root by
# `finalize_uncalibrated_cns` alongside final `.seg` exports.
# =============================================================================


# Step 5: Segment bin-level log2 ratios (and optional hetSNP BAFs) into `.cns-seg`.
# Dispatches to custom `segmentPSCBS.py` when `seg_met: pscbs`, otherwise standard `cnvkit.py segment`.
rule segment:
    input:
        cnr=wrkdir / "{tumour}.cnr",
        tumor_vcf=wrkdir / "{run_pass}" / "germline" / "germline.vcf" if vcffilepath else [],
        script=workflow.basedir + "/scripts/segmentPSCBS.py",
    params:
        method=seg_method,
        extra=seg_extra,
        vcf_flag=lambda wc, input: "-v {}".format(input.tumor_vcf) if input.tumor_vcf else "",
        rg_tumor_flag="-i {}".format(rg_tumour) if (vcffilepath and rg_tumour) else "",
        rg_normal_flag="-n {}".format(rg_normal) if (vcffilepath and rg_normal) else "",
        z_flag="-z {}".format(0.01 if cell_line else 0.05) if vcffilepath else "",
        output_prefix=lambda wc: str(wrkdir / wc.run_pass),
        wgs_mode="--wgs" if wgs_mode else "",
    output:
        cns=temp(wrkdir / "{run_pass}" / "{tumour}.cns-seg"),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    threads: 4 if seg_method == "pscbs" else 1
    log:
        logdir / "segment.{run_pass}.{tumour}.log",
    resources:
        mem_mb=16000 if wgs_mode else 8000,
        runtime=720 if wgs_mode else 240,
        tmpdir=scratch_dir,
    shell:
        """
        export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
        mkdir -p "{resources.tmpdir}" "{params.output_prefix}"
        if [ "{params.method}" = "pscbs" ]; then
            echo "Running {wildcards.run_pass} PSCBS segmentation..." > {log}
            python {input.script} {input.cnr} \
                -o {output.cns} \
                -m pscbs \
                -p {threads} \
                --drop-low-coverage \
                {params.vcf_flag} \
                {params.rg_tumor_flag} \
                {params.rg_normal_flag} \
                {params.z_flag} \
                {params.wgs_mode} \
                --output_prefix {params.output_prefix} \
                {params.extra} \
                >> {log} 2>&1
        else
            echo "Running {wildcards.run_pass} {params.method} segmentation..." > {log}
            cnvkit.py segment {input.cnr} \
                -o {output.cns} \
                -m {params.method} \
                -p {threads} \
                --drop-low-coverage \
                {params.vcf_flag} \
                {params.rg_tumor_flag} \
                {params.rg_normal_flag} \
                {params.extra} \
                >> {log} 2>&1
        fi
        """


# Step 6a (non-PSCBS path only): Compute 95% bootstrap confidence intervals per segment.
rule ciMetrics:
    input:
        cnr=wrkdir / "{tumour}.cnr",
        cns=wrkdir / "{run_pass}" / "{tumour}.cns-seg",
    output:
        cns=temp(wrkdir / "{run_pass}" / "{tumour}_ciMetrics.cns"),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "segmetrics.{run_pass}.{tumour}.log",
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        "cnvkit.py segmetrics {input.cnr} -s {input.cns} "
        "--ci --alpha 0.05 --smooth-bootstrap "
        "-o {output.cns} "
        "> {log} 2>&1"


# Step 6b (non-PSCBS path only): Merge segments whose 95% confidence intervals overlap zero.
rule filterCI:
    input:
        cns=wrkdir / "{run_pass}" / "{tumour}_ciMetrics.cns",
    output:
        cns=temp(wrkdir / "{run_pass}" / "{tumour}_filterci.cns"),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "filterCI.{run_pass}.{tumour}.log",
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        "cnvkit.py call {input.cns} --method none --filter ci -o {output.cns} > {log} 2>&1"


# Setting `notfilterCI: true` in config bypasses `filterCI` on the non-PSCBS path
# when CI-based merging over-merges genuine focal alterations.
# (PSCBS bypasses ciMetrics/filterCI/Ttest altogether at `medianCenter`.)


# Step 6c (non-PSCBS path only): Annotate segments with one-sample t-test p-values.
rule Ttest:
    input:
        cnr=wrkdir / "{tumour}.cnr",
        cns=(
            wrkdir / "{run_pass}" / "{tumour}_ciMetrics.cns"
            if notfilterCI
            else wrkdir / "{run_pass}" / "{tumour}_filterci.cns"
        ),
    output:
        cns=temp(wrkdir / "{run_pass}" / "{tumour}_ttest.cns"),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "ttest.{run_pass}.{tumour}.log",
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        "cnvkit.py segmetrics {input.cnr} -s {input.cns} --t-test -o {output.cns} > {log} 2>&1"


# Step 7: Length-weighted median-center autosomal log2 ratios, compute BAF/cn/cn1/cn2
# via default threshold calling (`cnvkit_call.py`), and emit `{run_pass}/{tumour}_uncalibrated.cns`.
# Note: PSCBS enters directly from `.cns-seg`, skipping ciMetrics/filterCI/Ttest.
rule medianCenter:
    input:
        cns=(
            wrkdir / "{run_pass}" / "{tumour}_ttest.cns"
            if seg_method != "pscbs"
            else wrkdir / "{run_pass}" / "{tumour}.cns-seg"
        ),
        tumor_vcf=wrkdir / "{run_pass}" / "germline" / "germline.vcf" if vcffilepath else [],
        script=workflow.basedir + "/scripts/cnvkit_call.py",
    params:
        vcf_flag=lambda wc, input: "-v {}".format(input.tumor_vcf) if input.tumor_vcf else "",
        rg_normal_flag="-n {}".format(rg_normal) if (vcffilepath and rg_normal) else "",
        rg_tumour_flag="-i {}".format(rg_tumour) if (vcffilepath and rg_tumour) else "",
        z_flag="-z {}".format(0.01 if cell_line else 0.05) if vcffilepath else "",
        sex_flag=get_configured_sex_flag(),
        parx_flag=get_parx_flag(),
    output:
        cns=temp(wrkdir / "{run_pass}" / "{tumour}_uncalibrated.cns"),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "median_center.{run_pass}.{tumour}.log",
    resources:
        mem_mb=4000,
        runtime=60,
    shell:
        "python {input.script} {input.cns} --center median -o {output.cns} "
        "--drop-low-coverage "
        "{params.sex_flag} "
        "{params.parx_flag} "
        "{params.vcf_flag} "
        "{params.rg_normal_flag} "
        "{params.rg_tumour_flag} "
        "{params.z_flag} "
        "> {log} 2>&1"


localrules:
    finalize_uncalibrated_cns,


# Promote Pass-1 uncalibrated CNS table to the workdir root deliverable.
rule finalize_uncalibrated_cns:
    input:
        cns=wrkdir / "pass1" / "{tumour}_uncalibrated.cns",
    output:
        cns=wrkdir / "{tumour}_uncalibrated.cns",
    resources:
        mem_mb=500,
        runtime=5,
        nodes=1,
    shell:
        """
        mkdir -p "$(dirname {output.cns})"
        cp -f {input.cns} {output.cns}.tmp.$$ && mv -f {output.cns}.tmp.$$ {output.cns}
        """


# Per-pass DNAcopy `.seg` export (triggered only when PureCN consumes `.filterchrom.seg`).
rule createseg_pass:
    input:
        cns=wrkdir / "{run_pass}" / "{tumour}.filterchrom.cns",
    output:
        seg=temp(wrkdir / "{run_pass}" / "{tumour}.filterchrom.seg"),
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("segment")
    log:
        logdir / "createseg.{run_pass}.{tumour}.log",
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        "cnvkit.py export seg {input.cns} --enumerate-chroms -o {output.seg} > {log} 2>&1"


def getCNS(wc):
    """Map `{sample}.seg` back to its corresponding `{sample}.cns` file."""
    return wrkdir / (wc.sample + ".cns")


# Step 8: Export final `.cns` tables (`{tumour}_uncalibrated.cns` and `{tumour}_calibrated.cns`)
# to DNAcopy/IGV/GISTIC `.seg` format (numeric chroms 1..24).
rule createseg:
    input:
        cns=getCNS,
    output:
        seg=wrkdir / "{sample}.seg",
    conda:
        "../envs/cnvkit.yaml"
    group:
        rule_group("postprocess")
    log:
        logdir / "createseg.{sample}.log",
    resources:
        mem_mb=4000,
        runtime=30,
    shell:
        "cnvkit.py export seg {input.cns} --enumerate-chroms -o {output.seg} > {log} 2>&1"
