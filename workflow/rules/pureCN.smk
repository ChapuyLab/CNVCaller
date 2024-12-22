

rule purecn:
    input:
        tumor_vcf=config["vcffilepath"],
        cnr=wrkdir / ("{tumour}_base.{filteration}.cnr"),
        seg=wrkdir / ("{tumour}_base.{filteration}.seg"),
    output:
        # out_dir=directory(wrkdir / "purecn{filteration}"),
        purity_file=wrkdir / "purecn.{filteration}" / ("{tumour}.csv"),
    params:
        out_dir=lambda wc: str(wrkdir / ("purecn." + wc.filteration) / (wc.tumour)),
        pid=pid,
        prefix=lambda wc: wc.tumour + "." + wc.filteration,
        genome_ver="hg19" if "genome_ver" not in config else config["genome_ver"],
    conda:
        "../envs/pureCN.yaml"
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("purecn_{tumour}.{filteration}.log"),
    shell:
        "Rscript $CONDA_PREFIX/lib/R/library/PureCN/extdata/PureCN.R "
        "--out {params.out_dir} "
        "--sampleid {params.prefix} "
        "--tumor {input.cnr} "
        "--seg-file {input.seg} "
        "--vcf {input.tumor_vcf} "
        "--genome {params.genome_ver} "
        "--fun-segmentation Hclust "
        "--min-base-quality 20 "
        "--force --post-optimize --seed 123"


def get_purity(purity_file):
    if not os.path.exists(purity_file):
        return "WOOPS"
    with open(purity_file) as f:
        lines = f.readlines()
        purity = lines[1].split(",")[1].strip()
        ploidy = round(float(lines[1].split(",")[2].strip()))
        return "--purity " + purity + " --ploidy " + str(ploidy)


rule calibratePurity:
    input:
        tumor_vcf=wrkdir / "germline" / "germline.vcf",
        cns=wrkdir / "{tumour}.{filteration}.segmetrics.cns.tmp2",
        purity_file=wrkdir / "purecn.{filteration}" / ("{tumour}.csv"),  #if normal else [],
    params:
        purity_ploidy=lambda wildcards, input: get_purity(input.purity_file),  # if normal else "",
        rg_normal="-n " + rg_normal if rg_normal else "",
        rg_tumour=rg_tumour,
    output:
        calibrated_cns=wrkdir / ("{tumour}_purecn.{filteration}.cns"),
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=72 * 60,
        nodes=1,
    log:
        wrkdir / "logs" / ("calibrate_calls_" + "{tumour}.{filteration}.log"),
    shell:
        "cnvkit.py call {input.cns} "
        "-v {input.tumor_vcf} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} "
        "{params.purity_ploidy} "
        "-o {output.calibrated_cns} "
        "-z 0.05 "
        "--drop-low-coverage "
        "--center median "
