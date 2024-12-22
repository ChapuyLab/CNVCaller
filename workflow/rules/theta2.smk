


rule exportTheta:
    input:
        cns=wrkdir / "{tumour}.{filteration}.segmetrics.cns.tmp2",
        germline=wrkdir / "germline" / "germline.vcf",
        reference=lambda wc: getBatchDir(wc, "cnn"),
    params:
        rg_normal=("-n " + rg_normal) if rg_normal else "",
        rg_tumour=rg_tumour,
        outdir=lambda wc: str(wrkdir / ("theta." + wc.filteration)),
    output:
        interval_count=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns.interval_count"),
        tumor_snp=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns.tumor.snp_formatted.txt"),
        normal_snp=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns.normal.snp_formatted.txt"),
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("theta_export_" + "{tumour}.{filteration}.log"),
    shell:
        "mkdir -p {params.outdir} && "
        "cd {params.outdir} && "
        "cnvkit.py export theta "
        "-r {input.reference} "
        "-v {input.germline} "
        "-i {params.rg_tumour} "
        "{params.rg_normal} "
        "{input.cns}"


rule runTheta2:
    input:
        interval_count=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns.interval_count"),
        tumor_snp=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns.tumor.snp_formatted.txt"),
        normal_snp=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns.normal.snp_formatted.txt"),
    params:
        normal=lambda wc: (
            "--NORMAL_FILE "
            + str(
                wrkdir
                / ("theta." + wc.filteration)
                / (wc.tumour + ".segmetrics.cns.normal.snp_formatted.txt")
            )
            if rg_normal
            else ""
        ),
        outdir=lambda wc: str(wrkdir / ("theta." + wc.filteration)),
        prefix=lambda wc: wc.tumour,
    output:
        results=wrkdir / "theta.{filteration}" / ("{tumour}.n2.results"),
    conda:
        "../envs/theta2.yaml"
    threads: 8
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("theta_export_" + "{tumour}.{filteration}.log"),
    shell:
        "RunTHetA.py "
        "{input.interval_count} "
        "--TUMOR_FILE {input.tumor_snp} "
        "--NUM_PROCESS 8 "
        "--FORCE -n 2 "
        "-d {params.outdir} "
        "-p {params.prefix}"


rule importTheta:
    input:
        results=wrkdir / "theta.{filteration}" / ("{tumour}.n2.results"),
        cns=wrkdir / "{tumour}.{filteration}.segmetrics.cns.tmp2",
    output:
        cns=wrkdir
        / "theta.{filteration}"
        / ("{tumour}.{filteration}.segmetrics.cns-1.cns"),
        cns_new=wrkdir / ("{tumour}_theta.{filteration}.cns"),
    params:
        outdir=lambda wc: str(wrkdir / ("theta." + wc.filteration)),
    conda:
        "../envs/cnvkit.yaml"
    threads: 8
    resources:
        mem_mb=4000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("theta_import_" + "{tumour}.{filteration}.log"),
    shell:
        "cnvkit.py import-theta -d {params.outdir} "
        "{input.cns} {input.results} && "
        "cp {output.cns} {output.cns_new}"
