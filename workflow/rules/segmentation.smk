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
    if "filterffpe" in wildcards.batch_output:
        bam_files = normal_bam_file
        for i in [tumour_bam_file]:
            bam_files.append(
                str(wrkdir / wildcards.batch_output / "alignments" / i.split("/")[-1])
            )
        # print("Hi")
        # print(bam_files)
    elif "nofilter" in wildcards.batch_output:
        bam_files = [tumour_bam_file] + normal_bam_file

    # print(wildcards.sample)
    for i in bam_files:
        # print(i.split("/")[-1].split(".")[0])
        # print(i)
        if i.split("/")[-1].split(".")[0] == wildcards.sample:
            return i


rule autoBin:
    input:
        bam=normal_bam_file + [tumour_bam_file],
        mapping_file=mapping_file,
        target_file=target_file,
    output:
        target=wrkdir / "{batch_output}" / "target.bed",
        antitarget=wrkdir / "{batch_output}" / "antitarget.bed",
    conda:
        "../envs/cnvkit.yaml"
    log:
        stdout=wrkdir / "logs" / ("autoBin.{batch_output}.log"),
        stderr=wrkdir / "logs" / ("autoBin.{batch_output}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py autobin {input.bam} -g {input.mapping_file} -t {input.target_file}  --target-output-bed {output.target} --antitarget-output-bed {output.antitarget}"


rule createCoverage:
    input:
        bam=getBam,
        target=wrkdir / "{batch_output}" / "{target}.bed",
    output:
        coverage=wrkdir / "{batch_output}" / "{sample}.{target}coverage.cnn",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("createCoverag.{batch_output}.{sample}.{target}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py coverage {input.bam} {input.target} -o {output.coverage}"


rule reference:
    input:
        normals=expand(
            wrkdir / "{{batch_output}}" / "{normal}.{target}coverage.cnn",
            normal=[i.split("/")[-1].split(".")[0] for i in normal_bam_file],
            target=["target", "antitarget"],
        ),
        genome=genome,
    output:
        reference=wrkdir / "{batch_output}" / "reference.cnn",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("referemce.{batch_output}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py reference {input.normals} --fasta {input.genome} -o {output.reference}"


rule fix:
    input:
        target_cnn=wrkdir / "{batch_output}" / "{sample}.targetcoverage.cnn",
        antitarget_cnn=wrkdir / "{batch_output}" / "{sample}.antitargetcoverage.cnn",
        reference=wrkdir / "{batch_output}" / "reference.cnn",
    output:
        cnr=wrkdir / "{batch_output}" / "{sample}.cnr",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("fix.{batch_output}.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py fix {input.target_cnn} {input.antitarget_cnn} {input.reference} -o {output.cnr}"


rule segment:
    input:
        cnr=wrkdir / "{batch_output}" / "{sample}.cnr",
        tumor_vcf=wrkdir / "germline" / "germline.vcf",
    params:
        rg_normal=("-n " + rg_normal) if rg_normal else "",
        rg_tumour=rg_tumour,
        threshold=0.00001,
    output:
        cns=wrkdir / "{batch_output}" / "{sample}.cns",
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("segment.{batch_output}.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py segment {input.cnr} -o {output.cns} "
        "-v {input.tumor_vcf} "
        "-t 1e-09"
        "{params.rg_normal} "
        "-i {params.rg_tumour} -z "
        "--drop-low-coverage --smooth-cbs "
        "--drop-outliers 10"


rule ciMetrics:
    input:
        cnr=wrkdir / "{sample}.{filteration}.cnr",
        cns=wrkdir / "{sample}_base.{filteration}.cns",
    output:
        cns=temp(wrkdir / "{sample}.{filteration}.segmetrics.cns.tmp"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("segmetrics.{sample}.{filteration}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py segmetrics {input.cnr} -s {input.cns} --ci --alpha 0.5 --smooth-bootstrap -o {output.cns}"


rule filterCI:
    input:
        cns=wrkdir / "{sample}.segmetrics.cns.tmp",
    output:
        cns=temp(wrkdir / "{sample}.call.cns.tmp"),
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


rule Ttest:
    input:
        cnr=wrkdir / "{sample}.cnr",
        cns=wrkdir / "{sample}.call.cns.tmp",
    output:
        cns=temp(wrkdir / "{sample}.segmetrics.cns.tmp2"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("filterCI.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py segmetrics {input.cnr} -s {input.cns} --t-test -o {output.cns}"


rule medianCenter:
    input:
        cns=wrkdir / "{sample}.{filteration}.segmetrics.cns.tmp2",
    output:
        cns=temp(wrkdir / "{sample}_uncalibrated.{filteration}.cns"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("filterCI.{sample}.{filteration}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py call {input.cns} --center median -o {output.cns}"


rule Bintest:
    input:
        cnr=wrkdir / "{sample}.cnr",
        cns=wrkdir / "{sample}.call.cns.tmp",
    output:
        cns=temp(wrkdir / "{sample}.bintest.cns"),
    conda:
        "../envs/cnvkit.yaml"
    log:
        wrkdir / "logs" / ("bintest.{sample}.log"),
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    shell:
        "cnvkit.py bintest {input.cnr} -s {input.cns} --target -o {output.cns}"


rule createseg:
    input:
        cns=wrkdir / "{sample}.cns",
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
        purity_file = (
            wrkdir / ("purecn." + wildcards.filteration) / (wildcards.tumour + ".csv")
        )
        title = wildcards.tumour + " " + get_purity(purity_file).replace("--", "")

        # "--purity " + purity + " --ploidy " + str(ploidy)"
    else:
        title = wildcards.tumour
    return "--title '" + title + "'"


rule plot:
    input:
        cnr=wrkdir / ("{tumour}_uncalibrated.{filteration}.cnr"),
        calibrated_cns=wrkdir / ("{tumour}_{calibrate}.{filteration}.cns"),
        tumor_vcf=wrkdir / "germline" / "germline.vcf",
        # purity_file=wrkdir / "purecn.{filteration}" / ("{tumour}.csv") if normal else [],
    output:
        plot=wrkdir / ("{tumour}_{calibrate}.{filteration}.pdf"),
        plot_png=wrkdir / ("{tumour}_{calibrate}.{filteration}.png"),
    params:
        rg_normal=("-n " + rg_normal) if rg_normal else "",
        rg_tumour=rg_tumour,
        title=getTitle,
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("plot_" + "{tumour}_{calibrate}.{filteration}.log"),
    shell:
        "cnvkit.py scatter {input.cnr} -s {input.calibrated_cns} -v {input.tumor_vcf} -o {output.plot} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} -z 0.05 "
        "{params.title} --y-max 4 --y-min -4 --fig-size 10 5 &&"
        "cnvkit.py scatter {input.cnr} -s {input.calibrated_cns} -v {input.tumor_vcf} -o {output.plot_png} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} -z 0.05 "
        "{params.title} --y-max 4 --y-min -4 --fig-size 10 5"
