

rule purecn:
    input:
        tumor_vcf=vcffilepath,
        cnr=wrkdir / ("{tumour}.filterchrom.cnr"),
        seg=wrkdir / ("{tumour}.filterchrom.seg"),
    output:
        # out_dir=directory(wrkdir / "purecn{filteration}"),
        purity_file=wrkdir / "purecn" / ("{tumour}.csv"),
        rds_file=wrkdir / "purecn" / ("{tumour}.rds"),
    params:
        out_dir=lambda wc: str(wrkdir / "purecn" / (wc.tumour)),
        pid=pid,
        prefix=lambda wc: wc.tumour,
        genome_ver="hg19" if "genome_ver" not in config else config["genome_ver"],
        ploidy=(
            "--max-ploidy " + max_ploidy + " --min-ploidy " + min_ploidy
            if ploidy
            else ""
        ),
        parallel="--parallel --cores 2" if wgs_mode else "",
        purecn_extra=config["purecn_extra"] if "purecn_extra" in config else "",
    conda:
        "../envs/pureCN.yaml"
    resources:
        mem_mb=config["purecn_mem"] if "purecn_mem" in config else 8000,
        runtime=72 * 60,
        nodes=1,
    threads: 1
    log:
        wrkdir / "logs" / ("purecn_{tumour}.log"),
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
        "--force --post-optimize --seed 123 "
        "{params.ploidy}"
        " {params.parallel}"
        " {params.purecn_extra}"


rule purecn_extract_solutions:
    input:
        rds_file=wrkdir / "purecn" / ("{tumour}.rds"),
    output:
        # out_dir=directory(wrkdir / "purecn{filteration}"),
        solutions=wrkdir / "purecn" / ("{tumour}_solutions.tsv"),
    conda:
        "../envs/pureCN.yaml"
    resources:
        mem_mb=config["purecn_mem"] if "purecn_mem" in config else 16000,
        runtime=10,
        nodes=1,
    threads: 1
    log:
        wrkdir / "logs" / ("extract_solutions_{tumour}.log"),
    script:
        "../scripts/extract_solution.R"


def get_purity(purity_file):
    if "purity_ploidy" in config:
        return config["purity_ploidy"]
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
        cns=wrkdir / "{tumour}_uncalibrated.cns",
        purity_file=(
            wrkdir / "purecn" / ("{tumour}.csv")
            if "purity_ploidy" not in config
            else []
        ),
    params:
        purity_ploidy=lambda wildcards, input: get_purity(input.purity_file),  # if normal else "",
        rg_normal="-n " + rg_normal if rg_normal else "",
        rg_tumour=rg_tumour,
    output:
        calibrated_cns=wrkdir / "{tumour}_purecn.cns",
    conda:
        "../envs/cnvkit.yaml"
    resources:
        mem_mb=8000,
        runtime=10,
        nodes=1,
    log:
        wrkdir / "logs" / ("calibrate_calls_" + "{tumour}.log"),
    shell:
        "cnvkit.py call {input.cns} "
        "-v {input.tumor_vcf} "
        "{params.rg_normal} "
        "-i {params.rg_tumour} "
        "{params.purity_ploidy} "
        "-o {output.calibrated_cns} "
        "-m clonal "
        "-z 0.05 "
        "--drop-low-coverage "
        "--center median "
