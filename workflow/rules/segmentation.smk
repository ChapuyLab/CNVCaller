# Define rule for CNVkit segmentation
# rule cnvkit_segmentation:
#     input:
#         normal=normal_bam_file if normal else wrkdir / "FlatRefence.cnn",
#         tumour=tumour_bam_file,
#         targets=target_file,  #wrkdir / 'targets.bed',
#         genome=genome,
#     output:
#         output_dir=directory(wrkdir / "{batch_output}"),
#         normal_output=wrkdir / "{batch_output}" / "pooled_ref.cnn",  #wrkdir / '{batch_output}' / (normal_prefix + ".cnn") if normal else [],
#         cnr=wrkdir / "{batch_output}" / (tumour_prefix + ".cnr"),
#         cns=wrkdir / "{batch_output}" / (tumour_prefix + ".cns"),
#     params:
#         normal_param=(
#             "--normal " + " ".join(normal_bam_file)
#             if normal
#             else "-r " + str(wrkdir / "FlatRefence.cnn")
#         ),
#         fasta="--fasta " + genome if normal else "",
#         normal_output="--output-reference "
#         + str(wrkdir / "{batch_output}" / "pooled_ref.cnn"),
#         #(
#         #     "--output-reference " + str(wrkdir / '{batch_output}' / (normal_prefix + ".cnn")) if normal else ""
#         # ),
#         target="--targets " + target_file if normal else "",
#         bin_size="--target-avg-size " + str(bin_size) if bin_size and normal else "",
#     conda:
#         "../envs/cnvkit.yaml"
#     resources:
#         mem_mb=8000,
#         runtime=72 * 60,
#         nodes=1,
#     log:
#         wrkdir / "logs" / ("cnvkit_segmentation_" + tumour + ".log"),
#     shell:
#         "cnvkit.py batch {input.tumour} {params.normal_param} {params.target} "
#         "{params.fasta} {params.normal_output} --drop-low-coverage "
#         "--output-dir {output.output_dir} --scatter "
#         "{params.bin_size}"


def getBam(wildcards):
    bam_files = [tumour_bam_file] + normal_bam_file
    for i in bam_files:
        if isinstance(i, list):
            return []

        if i.split("/")[-1].split(".")[0] == wildcards.sample:
            return i


rule autoBin:
    input:
        bam=normal_bam_file + [tumour_bam_file],
        mapping_file=mapping_file,
        target_file=target_file,
        genome=genome,
    output:
        target=wrkdir / "batch_output" / "target.bed",
        antitarget=wrkdir / "batch_output" / "antitarget.bed",
    conda:
        "../envs/cnvkit.yaml"
    log:
        stdout=wrkdir / "logs" / ("autoBin.log"),
        stderr=wrkdir / "logs" / ("autoBin.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        # "echo {workflow.basedir} && "
        "cnvkit.py autobin {input.bam} -f {input.genome} -g {input.mapping_file} -t {input.target_file}  --target-output-bed {output.target} --antitarget-output-bed {output.antitarget} && "

        "python {workflow.basedir}/scripts/remove_contigs.py {output.target} {output.antitarget}"
        # "pwd && "


rule createCoverage:
    input:
        bam=getBam,
        target=wrkdir / "batch_output" / "{target}.bed",
        genome=genome,
    output:
        coverage=wrkdir / "batch_output" / "{sample}.{target}coverage.cnn",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("createCoverag.{sample}.{target}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py coverage {input.bam} {input.target} -f {input.genome} -o {output.coverage}"


rule reference:
    input:
        normals=expand(
            wrkdir / "batch_output" / "{normal}.{target}coverage.cnn",
            normal=[i.split("/")[-1].split(".")[0] for i in normal_bam_file],
            target=["target", "antitarget"] if not wgs_mode else ["target"],
        ),
        genome=genome,
    output:
        reference=wrkdir / "batch_output" / "reference.cnn",
    params:
        no_edge="--no-edge" if wgs_mode else "",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("referemce.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py reference {input.normals} --fasta {input.genome} -o {output.reference} {params.no_edge}"


rule fix:
    input:
        target_cnn=wrkdir / "batch_output" / (tumour_prefix + ".targetcoverage.cnn"),
        antitarget_cnn=(
            wrkdir / "batch_output" / (tumour_prefix + ".antitargetcoverage.cnn")
            if not wgs_mode
            else wrkdir / "batch_output" / "antitargetcoverage.cnn"
        ),
        reference=(
            wrkdir / "batch_output" / "reference.cnn" if not reference else reference
        ),
    output:
        cnr=wrkdir / "batch_output" / "{sample}.cnr",
    params:
        no_edge="--no-edge" if wgs_mode else "",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("fix.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py fix {input.target_cnn} {input.antitarget_cnn} {input.reference} -o {output.cnr} {params.no_edge}"


rule segment:
    input:
        cnr=wrkdir / "batch_output" / "{sample}.cnr",
        tumor_vcf=wrkdir / "germline" / "germline.vcf" if vcffilepath else [],
        script=workflow.basedir + "/scripts/segmentPSCBS.py",
    params:
        method="cbs" if "seg_met" not in config else config["seg_met"],
        extra="" if "extra" not in config else config["extra"],
        rg_tumor=rg_tumour,
        rg_normal="-n " + rg_normal if rg_normal else "",
        output_prefix=wrkdir / "batch_output",
    output:
        cns=wrkdir / "batch_output" / "{sample}.cns-seg",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("segment.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        """
        if [ "{params.method}" = "pscbs" ]; then
            echo "Running PSCBS segmentation..."
            python {input.script} {input.cnr} -o {output.cns} -m pscbs {params.extra} --drop-low-coverage -v {input.tumor_vcf} -i {params.rg_tumor} \
            {params.rg_normal} --output_prefix {params.output_prefix}
        else
            echo "Running {params.method} segmentation..."
            cnvkit.py segment {input.cnr} -o {output.cns} -m {params.method} -v {input.tumor_vcf} {params.extra}
        fi
        """


rule ciMetrics:
    input:
        cnr=wrkdir / "batch_output" / "{sample}.cnr",
        cns=wrkdir / "batch_output" / "{sample}.cns-seg",
    output:
        cns=temp(wrkdir / "batch_output" / "{sample}_ciMetrics.cns"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("segmetrics.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py segmetrics {input.cnr} -s {input.cns} --ci --alpha 0.5 --smooth-bootstrap -o {output.cns}"


rule filterCI:
    input:
        cns=wrkdir / "batch_output" / "{sample}_ciMetrics.cns",
    output:
        cns=temp(wrkdir / "{sample}_filterci.cns"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("filterCI.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py call {input.cns} --method none --filter ci -o {output.cns}"


# certain times we have seen that filterCI is merging segments
# which should be not be merged hence to provide the user the option
# to switch off this filtering it can declared in the config using notfilterCI boolean


rule Ttest:
    input:
        cnr=wrkdir / "batch_output" / "{sample}.cnr",
        cns=(
            wrkdir / "batch_output" / "{sample}_ciMetrics.cns"
            if notfilterCI
            else wrkdir / "{sample}_filterci.cns"
        ),
    output:
        cns=temp(wrkdir / "{sample}_ttest.cns"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("ttest.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py segmetrics {input.cnr} -s {input.cns} --t-test -o {output.cns}"


rule medianCenter:
    input:
        cns=(
            wrkdir / "{sample}_ttest.cns"
            if "seg_met" not in config or "pscbs" != config["seg_met"]
            else wrkdir / "batch_output" / "{sample}.cns-seg"
        ),
        tumor_vcf=wrkdir / "germline" / "germline.vcf" if vcffilepath else [],
    params:
        rg_normal=("-n " + rg_normal) if rg_normal else "",
        rg_tumour=rg_tumour,
        vcf="-v " + str(wrkdir / "germline" / "germline.vcf") if vcffilepath else [],
    output:
        cns=wrkdir / "{sample}_uncalibrated.cns",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("median_center.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py call {input.cns} --center median -o {output.cns} "
        "--drop-low-coverage "
        "{params.vcf} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} -z "


def getCNS(wc):
    # if "filterchrom" in wc.sample:
    #     # print(wrkdir / wc.sample.replace("filterchrom", "cns-filterchrom"))
    #     # print("hi")
    #     return wrkdir / wc.sample.replace("filterchrom", "cns-filterchrom")
    # else:
    return wrkdir / (wc.sample + ".cns")


rule createseg:
    input:
        cns=getCNS,
    output:
        seg=wrkdir / "{sample}.seg",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("createseg.{sample}.log"),
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py export seg {input.cns} --enumerate-chroms -o {output.seg}"


def getTitle(wildcards):
    title = ""
    if wildcards.calibrate == "purecn":
        purity_file = wrkdir / ("purecn") / (wildcards.tumour + ".csv")
        title = wildcards.tumour + " " + get_purity(purity_file).replace("--", "")

        # "--purity " + purity + " --ploidy " + str(ploidy)"
    else:
        title = wildcards.tumour
    # print(pid)
    return "--title '" + pid + " " + title + "'"


def getCNS_forplot(wc):
    if wc.calibrate == "purecn":
        return wrkdir / (wc.tumour + "_" + wc.calibrate + ".cns")
    else:
        return wrkdir / (wc.tumour + ".filterchrom.cns")


rule plot:
    input:
        cnr=wrkdir / ("{tumour}.filterchrom.cnr"),
        calibrated_cns=getCNS_forplot,
        tumor_vcf=wrkdir / "germline" / "germline.vcf" if vcffilepath else [],
        # purity_file=wrkdir / "purecn.{filteration}" / ("{tumour}.csv") if normal else [],
    output:
        # plot=wrkdir / ("{tumour}_{calibrate}.pdf"),
        plot_png=wrkdir / ("{tumour}_{calibrate}.png"),
    params:
        rg_normal=("-n " + rg_normal) if rg_normal else "",
        rg_tumour=rg_tumour,
        title=getTitle,
        vcf="-v " + str(wrkdir / "germline" / "germline.vcf") if vcffilepath else "",
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("plot_" + "{tumour}_{calibrate}.log"),
    shell:
        # "cnvkit.py scatter {input.cnr} -s {input.calibrated_cns} {params.vcf} -o {output.plot} "
        # "{params.rg_normal} "
        # "-i {params.rg_tumour} "
        # "{params.title} --y-max 4 --y-min -4 --fig-size 10 5 &&"
        "cnvkit.py scatter {input.cnr} -s {input.calibrated_cns} {params.vcf} -o {output.plot_png} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} "
        "{params.title} --y-max 4 --y-min -4 --fig-size 10 5"
