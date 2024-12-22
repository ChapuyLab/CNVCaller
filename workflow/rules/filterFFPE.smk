def getTumourBam(wildcards):
    print(wildcards.sample)
    for i in [tumour_bam_file]:
        if wildcards.sample in i.split("/")[-1]:
            return i


rule FilterFFPE:
    input:
        tumor=getTumourBam,
    output:
        tumor=wrkdir / "{batch_output}" / "alignments" / "{sample}.bam",
        FFPEReadsFile=wrkdir
        / "{batch_output}"
        / "alignments"
        / "{sample}.FFPEReads.txt",
        dupChimFile=wrkdir / "{batch_output}" / "alignments" / "{sample}.dupChim.txt",
    params:
        outdir=directory(wrkdir / "{batch_output}" / "alignments"),
    conda:
        "../envs/filterFFPE.yaml"
    resources:
        mem_mb=30000,
        runtime=48 * 60,
        nodes=1,
    threads: 8
    log:
        wrkdir / "logs" / "FilterFFpe.{batch_output}.{sample}.log",
    script:
        "../scripts/filterffpe.R"
