# =============================================================================
# Chromosome and Germline Heterozygous SNP Filtering Rules (filters.smk)
# =============================================================================
# Single top-level rules parameterized by `{run_pass}` (`pass1` or `high_purity`),
# invoking pure-stdlib Python CLI scripts via `shell:` under the master container.
# All per-pass outputs are marked `temp(...)`; the winning germline VCF is
# promoted to canonical `germline/germline.vcf` by `finalize_germline_vcf`.
# =============================================================================


_FILTER_CHROMS = (
    [str(i) for i in range(1, 23)] + ["X", "Y"]
    if "chromosomes" not in config
    else list(config["chromosomes"])
)


# Disambiguate `wrkdir/{tumour}.filterchrom.cnr` from `rule fix`'s `wrkdir/{sample}.cnr`.
ruleorder: filterChromosomeCnr > fix


# Restrict bin-level `.cnr` table to canonical chromosomes once (shared across passes).
rule filterChromosomeCnr:
    input:
        cnr=wrkdir / "{tumour}.cnr",
        script=workflow.basedir + "/scripts/filter_chromosome.py",
    output:
        cnr=temp(wrkdir / "{tumour}.filterchrom.cnr"),
    params:
        chromosomes=_FILTER_CHROMS,
    group:
        rule_group("segment")
    resources:
        mem_mb=4000,
        runtime=30,
    log:
        logdir / "FilterChromosomes_cnr_{tumour}.log",
    shell:
        "python {input.script} "
        "--cnr-in {input.cnr} "
        "--cnr-out {output.cnr} "
        "--chromosomes {params.chromosomes} "
        "--log {log}"


# Restrict per-pass `_uncalibrated.cns` segments to canonical chromosomes prior to
# purity/ploidy estimation, calibration, and plotting.
rule filterChromosomeCns:
    input:
        cns=wrkdir / "{run_pass}" / "{tumour}_uncalibrated.cns",
        script=workflow.basedir + "/scripts/filter_chromosome.py",
    output:
        cns=temp(wrkdir / "{run_pass}" / "{tumour}.filterchrom.cns"),
    params:
        chromosomes=_FILTER_CHROMS,
    group:
        rule_group("segment")
    resources:
        mem_mb=4000,
        runtime=30,
    log:
        logdir / "FilterChromosomes_{run_pass}_{tumour}.log",
    shell:
        "python {input.script} "
        "--cns-in {input.cns} "
        "--cns-out {output.cns} "
        "--chromosomes {params.chromosomes} "
        "--log {log}"


# Extract high-confidence heterozygous germline SNPs for BAF segmentation & calibration.
# When `{run_pass}` is `high_purity`, automatically widens the tumor-only AF window
# from `(0.15, 0.85)` to `(0.05, 0.95)` to recover clipped LOH hetSNPs.
rule filterGermline:
    input:
        tumor_vcf=vcffilepath if vcffilepath else [],
        germline=germline_file if (germline_file and not rg_normal) else [],
        G1000=G1000 if (wgs_mode and G1000) else [],
        script=workflow.basedir + "/scripts/filter_germline.py",
    output:
        germlineVcf=temp(wrkdir / "{run_pass}" / "germline" / "germline.vcf"),
    params:
        germline_flag=lambda wc, input: (
            "--germline-db {}".format(input.germline) if input.germline else ""
        ),
        g1000_flag=lambda wc, input: (
            "--g1000 {}".format(input.G1000) if input.G1000 else ""
        ),
        rg_normal_flag="--rg-normal {}".format(rg_normal) if rg_normal else "",
        rg_tumor=rg_tumour,
        wgs_flag="--wgs-mode" if wgs_mode else "",
        hp_flag=lambda wc: (
            "--high-purity" if (high_purity or wc.run_pass == "high_purity") else ""
        ),
        cell_line_flag="--cell-line" if cell_line else "",
        recenter_flag="--recenter-baf" if recenter_baf else "",
    group:
        rule_group("segment")
    resources:
        mem_mb=16000 if not rg_normal else 4000,
        runtime=360,
    log:
        logdir / "filterGermline_{run_pass}.log",
    shell:
        "python {input.script} "
        "--tumor-vcf {input.tumor_vcf} "
        "{params.germline_flag} "
        "{params.g1000_flag} "
        "--out-vcf {output.germlineVcf} "
        "--log {log} "
        "--rg-tumor {params.rg_tumor} "
        "{params.rg_normal_flag} "
        "{params.wgs_flag} "
        "{params.hp_flag} "
        "{params.cell_line_flag} "
        "{params.recenter_flag}"
