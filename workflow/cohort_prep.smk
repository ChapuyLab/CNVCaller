# =============================================================================
# Cohort Preprocessing Sub-Workflow: Shared autoBin + mosdepth Coverage + PoN
# (workflow/cohort_prep.smk)
# =============================================================================
# Pre-runs `cnvkit.py autobin` ONCE per cohort/capture-kit, computes mosdepth
# `.targetcoverage.cnn` and `.antitargetcoverage.cnn` for every sample in a
# cohort metadata sheet (`sample_name`, `bam`/`cram`, `sample_type`), and
# optionally builds a shared pooled `reference.cnn` (or `FlatReference.cnn`)
# plus a ready-to-use `cohort_cnn_manifest.tsv` for Entry Point 3 of the main
# `workflow/Snakefile`.
#
# Usage:
#   snakemake --snakefile workflow/cohort_prep.smk \
#       --configfile config/cohort_prep.yaml --use-conda --cores 16
# =============================================================================

import csv
from pathlib import Path


def _cfg_bool(key, default=False):
    val = config.get(key, default)
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        return val.strip().lower() in ("1", "true", "yes", "on")
    return bool(val)


def _cfg_str(key, default=""):
    val = config.get(key, None)
    if val is None or val is False:
        return default
    s = str(val).strip()
    return s if s else default


# --- Core configuration ---
wrkdir = Path(_cfg_str("workdir"))
if not str(wrkdir) or str(wrkdir) == ".":
    raise ValueError("Config requires a valid 'workdir'.")

_raw_logdir = _cfg_str("logdir")
logdir = (
    (Path(_raw_logdir) if Path(_raw_logdir).is_absolute() else (wrkdir / _raw_logdir))
    if _raw_logdir
    else (wrkdir / "logs")
)

samples_sheet = _cfg_str("samples")
if not samples_sheet:
    raise ValueError("Config requires 'samples' (TSV/CSV with 'sample_name', 'bam'/'cram', and 'sample_type').")

genome = _cfg_str("genome")
mapping_file = _cfg_str("map_file")
target_file = _cfg_str("target_file")
wgs_mode = _cfg_bool("wgs_mode", False)
_raw_bin_size = _cfg_str("bin_size")
bin_size = int(float(_raw_bin_size)) if _raw_bin_size else False
autobin_max_bams = max(1, int(_cfg_str("autobin_max_bams", "10")))
build_reference = _cfg_bool("build_reference", True)
build_flat_reference = _cfg_bool("build_flat_reference", False)

if not genome or not mapping_file:
    raise ValueError("Config requires 'genome' and 'map_file'.")
if not wgs_mode and not target_file:
    raise ValueError("WES mode requires 'target_file' (or set 'wgs_mode: true').")


def _load_cohort_samples(sheet_path):
    """Parse cohort TSV/CSV (`sample_name`, `bam`/`cram`, and required `sample_type`)."""
    p = Path(sheet_path)
    if not p.exists():
        raise FileNotFoundError("Cohort sample sheet not found: {}".format(p))
    delimiter = "," if p.suffix.lower() == ".csv" else "\t"
    records = {}
    with open(p, "rt", newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if not reader.fieldnames:
            raise ValueError("Empty sample sheet: {}".format(p))
        fields = [f.strip() for f in reader.fieldnames if f]
        bam_col = next((c for c in ("bam", "cram", "bam_cram", "bam_path", "path") if c in fields), None)
        name_col = next((c for c in ("sample_name", "sample", "sample_id", "id") if c in fields), None)
        if not name_col or not bam_col or "sample_type" not in fields:
            raise ValueError(
                "Sample sheet '{}' must contain 'sample_name', 'bam' (or 'cram'), and "
                "'sample_type' ('control' or 'tumor') columns. Found: {}".format(p, fields)
            )
        for row_idx, row in enumerate(reader, start=2):
            sname = str(row.get(name_col, "")).strip()
            bpath = str(row.get(bam_col, "")).strip()
            if not sname or not bpath or sname.startswith("#"):
                continue
            if sname in records:
                raise ValueError("Duplicate sample_name '{}' in {}".format(sname, p))
            raw_type = str(row.get("sample_type", "")).strip().lower()
            if raw_type not in ("control", "tumor"):
                raise ValueError(
                    "Invalid or missing 'sample_type' ({!r}) for sample '{}' on line {} of '{}'. "
                    "Allowed values are strictly 'control' or 'tumor'.".format(raw_type, sname, row_idx, p)
                )
            records[sname] = {"bam": bpath, "sample_type": raw_type}
    if not records:
        raise ValueError("No valid sample rows found in {}".format(p))
    return records


SAMPLES = _load_cohort_samples(samples_sheet)
ALL_SAMPLE_NAMES = list(SAMPLES.keys())
CONTROL_SAMPLE_NAMES = [s for s, info in SAMPLES.items() if info["sample_type"] == "control"]

# Prefer clean control BAMs for `autobin` (prevents degraded FFPE tumor outliers from
# skewing antitarget bin widths); fall back to first `autobin_max_bams` cohort BAMs.
_autobin_pool = CONTROL_SAMPLE_NAMES if CONTROL_SAMPLE_NAMES else ALL_SAMPLE_NAMES
AUTOBIN_BAMS = [SAMPLES[s]["bam"] for s in _autobin_pool[:autobin_max_bams]]

_has_pooled_ref = bool(build_reference and CONTROL_SAMPLE_NAMES)
_has_flat_ref = bool((not _has_pooled_ref) and build_flat_reference)
REF_TARGET = (
    wrkdir / "reference" / "reference.cnn"
    if _has_pooled_ref
    else (wrkdir / "reference" / "FlatReference.cnn" if _has_flat_ref else None)
)


localrules:
    all,
    cohort_manifest,


rule all:
    input:
        wrkdir / "bins" / "target.bed",
        wrkdir / "bins" / "antitarget.bed",
        expand(wrkdir / "coverage" / "{sample}.targetcoverage.cnn", sample=ALL_SAMPLE_NAMES),
        expand(wrkdir / "coverage" / "{sample}.antitargetcoverage.cnn", sample=ALL_SAMPLE_NAMES),
        [REF_TARGET] if REF_TARGET else [],
        wrkdir / "cohort_cnn_manifest.tsv",


# Step 1: Run `cnvkit.py autobin` ONCE for the cohort so every sample shares identical bins.
rule cohort_autoBin:
    input:
        bam=AUTOBIN_BAMS,
        mapping_file=mapping_file,
        target_file=target_file if (target_file and not wgs_mode) else [],
        genome=genome,
    output:
        target=wrkdir / "bins" / "target.bed",
        antitarget=wrkdir / "bins" / "antitarget.bed",
    params:
        mode_flag="-m wgs" if wgs_mode else "",
        target_flag=lambda wc, input: "-t {}".format(input.target_file) if input.target_file else "",
        bin_size_flag="-b {}".format(bin_size) if bin_size else "",
    conda:
        "envs/cnvkit.yaml"
    log:
        logdir / "cohort_autoBin.log",
    resources:
        mem_mb=4000,
        runtime=120,
    shell:
        """
        mkdir -p "$(dirname {output.target})" "$(dirname {log})"
        cnvkit.py autobin {input.bam} \
            -f {input.genome} \
            -g {input.mapping_file} \
            {params.mode_flag} \
            {params.target_flag} \
            {params.bin_size_flag} \
            --target-output-bed {output.target} \
            --antitarget-output-bed {output.antitarget} \
            > {log} 2>&1 && \
        ([ -f {output.antitarget} ] || : > {output.antitarget}) && \
        python {workflow.basedir}/scripts/remove_contigs.py \
            {output.target} {output.antitarget} \
            >> {log} 2>&1
        """


# Step 2: Run mosdepth coverage in parallel for every sample against the shared cohort bins.
rule cohort_createCoverage:
    input:
        bam=lambda wc: SAMPLES[wc.sample]["bam"],
        target=wrkdir / "bins" / "target.bed",
        antitarget=wrkdir / "bins" / "antitarget.bed",
        genome=genome,
        script=workflow.basedir + "/scripts/createCoverage.py",
    output:
        cov_target=wrkdir / "coverage" / "{sample}.targetcoverage.cnn",
        cov_antitarget=wrkdir / "coverage" / "{sample}.antitargetcoverage.cnn",
        mosdepth_folder=temp(directory(wrkdir / "mosdepth.{sample}")),
    conda:
        "envs/coverage.yaml"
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


# Step 3a (optional): Build one shared pooled control `reference.cnn` when `sample_type == control` rows exist.
rule cohort_reference:
    input:
        normals=expand(
            wrkdir / "coverage" / "{normal}.{kind}coverage.cnn",
            normal=CONTROL_SAMPLE_NAMES,
            kind=["target", "antitarget"] if not wgs_mode else ["target"],
        ),
        genome=genome,
    output:
        reference=wrkdir / "reference" / "reference.cnn",
    params:
        no_edge="--no-edge" if wgs_mode else "",
    conda:
        "envs/cnvkit.yaml"
    log:
        logdir / "cohort_reference.log",
    resources:
        mem_mb=8000,
        runtime=120,
    shell:
        """
        mkdir -p "$(dirname {output.reference})" "$(dirname {log})"
        cnvkit.py reference {input.normals} \
            --fasta {input.genome} \
            -o {output.reference} \
            {params.no_edge} \
            > {log} 2>&1
        """


# Step 3b (optional): Build one shared `FlatReference.cnn` when no normals exist & `build_flat_reference: true`.
rule cohort_flatReference:
    input:
        genome=genome,
        targets=wrkdir / "bins" / "target.bed",
        antitargets=wrkdir / "bins" / "antitarget.bed" if not wgs_mode else [],
    output:
        flatreference=wrkdir / "reference" / "FlatReference.cnn",
    params:
        antitarget_arg=lambda wc, input: "-a {}".format(input.antitargets) if not wgs_mode else "",
    conda:
        "envs/cnvkit.yaml"
    log:
        logdir / "cohort_flatReference.log",
    resources:
        mem_mb=8000,
        runtime=60,
    shell:
        """
        mkdir -p "$(dirname {output.flatreference})" "$(dirname {log})"
        cnvkit.py reference \
            -o {output.flatreference} \
            -f {input.genome} \
            -t {input.targets} \
            {params.antitarget_arg} \
            > {log} 2>&1
        """


# Step 4: Emit a ready-to-use Entry Point 3 manifest mapping each sample to its `.cnn` + `reference`.
rule cohort_manifest:
    input:
        targets=expand(wrkdir / "coverage" / "{sample}.targetcoverage.cnn", sample=ALL_SAMPLE_NAMES),
        antitargets=expand(wrkdir / "coverage" / "{sample}.antitargetcoverage.cnn", sample=ALL_SAMPLE_NAMES),
        ref=[REF_TARGET] if REF_TARGET else [],
    output:
        manifest=wrkdir / "cohort_cnn_manifest.tsv",
    run:
        ref_str = str(REF_TARGET) if REF_TARGET else ""
        with open(output.manifest, "wt", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow(["sample_name", "sample_type", "tumour_target_cnn", "tumour_antitarget_cnn", "reference"])
            for sname in ALL_SAMPLE_NAMES:
                w.writerow([
                    sname,
                    SAMPLES[sname]["sample_type"],
                    str(wrkdir / "coverage" / f"{sname}.targetcoverage.cnn"),
                    str(wrkdir / "coverage" / f"{sname}.antitargetcoverage.cnn"),
                    ref_str,
                ])
