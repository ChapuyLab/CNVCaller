# =============================================================================
# Shared Configuration Parsing and Helper Utilities (common.smk)
# =============================================================================
# Loaded first by Snakefile; parses & validates configuration keys, resolves
# pipeline entry points (BAM, flat reference, or direct tumour .cnn + reference),
# and provides sex-detection / PAR-X flag helpers shared across rules.
# =============================================================================

import os
from pathlib import Path


# -----------------------------------------------------------------------------
# Config Coercion Helpers
# -----------------------------------------------------------------------------

def cfg_bool(key, default=False):
    """Safely interpret a config key as a boolean (handles YAML bools and strings)."""
    val = config.get(key, default)
    if val is None:
        return default
    if isinstance(val, bool):
        return val
    if isinstance(val, str):
        return val.strip().lower() in ("1", "true", "yes", "on")
    return bool(val)


def cfg_str(key, default=""):
    """Safely interpret a config key as a stripped string, returning default if empty/None."""
    val = config.get(key, None)
    if val is None or val is False:
        return default
    if isinstance(val, list):
        return str(val[0]).strip() if len(val) == 1 else default
    s = str(val).strip()
    return s if s else default


def cfg_list(key):
    """Normalize a config key to a list of non-empty strings."""
    val = config.get(key, None)
    if val is None or val is False or val == "":
        return []
    if isinstance(val, (list, tuple)):
        return [str(x).strip() for x in val if x is not None and str(x).strip()]
    return [str(val).strip()]


def getoutputprefix(bam_file):
    """Extract a collision-resistant sample prefix from a BAM/CRAM path using Path.stem."""
    return str(bam_file).split("/")[-1].split(".")[0]


# -----------------------------------------------------------------------------
# Sample, Directory & Entry-Point Configuration
# -----------------------------------------------------------------------------

# Normalize `tumour_sample` to a list for expand() calls in rule all.
tumour = cfg_list("tumour_sample")
if not tumour:
    raise ValueError("Config requires a non-empty 'tumour_sample'.")

# Root output directory for this sample run
wrkdir = Path(cfg_str("workdir"))
if not str(wrkdir) or str(wrkdir) == ".":
    raise ValueError("Config requires a valid 'workdir'.")

# Log directory: relative `logdir` values resolve under `wrkdir`; defaults to `wrkdir/logs`.
_raw_logdir = cfg_str("logdir")
if _raw_logdir:
    _ld = Path(_raw_logdir)
    logdir = _ld if _ld.is_absolute() else (wrkdir / _ld)
else:
    logdir = wrkdir / "logs"

# Patient identifier used in plot titles and fallback prefix
pid = cfg_str("pid", tumour[0])

# Reference genome FASTA (optional when starting directly from tumour .cnn + reference)
genome = cfg_str("genome")

# Bait/target BED file (optional in WGS mode or when starting from .cnn/.cnr)
target_file = cfg_str("target_file")

# CNVkit mappable-regions access BED file (optional when starting from .cnn + reference)
mapping_file = cfg_str("map_file")

# Tumour and pooled-normal BAM/CRAM paths
tumour_bam_file = cfg_str("tumour_bam_file")
normal_bam_file = cfg_list("normal_bam_file")

# Direct `.cnn` entry-point inputs (allows starting the pipeline at `rule fix` -> `.cnr`):
#   - `tumour_target_cnn` (or alias `tumour_cnn`): pre-computed tumour target coverage `.cnn`
#   - `tumour_antitarget_cnn`: pre-computed tumour antitarget coverage `.cnn` (WES)
#   - `reference`: pre-built CNVkit reference `.cnn` (pooled or flat)
tumour_target_cnn = cfg_str("tumour_target_cnn") or cfg_str("tumour_cnn")
tumour_antitarget_cnn = cfg_str("tumour_antitarget_cnn")
reference = cfg_str("reference")
from_cnn = bool(tumour_target_cnn)

# Determine whether a matched/pooled normal control is configured
normal = cfg_str("normal_sample") or bool(normal_bam_file)

# Derive tumour BAM prefix for `.targetcoverage.cnn` lookup when starting from BAM
tumour_prefix = getoutputprefix(tumour_bam_file) if tumour_bam_file else pid

# Variant / germline database configuration (decoupled so tumor-normal runs do not
# silently break when `germline` is omitted, and template `germline` without VCF works).
vcffilepath = cfg_str("vcffilepath")
germline_file = cfg_str("germline")
rg_normal = cfg_str("rg_normal")
rg_tumour = cfg_str("rg_tumour")

if vcffilepath:
    if not rg_tumour:
        raise ValueError("Config requires 'rg_tumour' when 'vcffilepath' is provided.")
    if not rg_normal:
        if germline_file:
            _gp = Path(germline_file)
            if not _gp.is_absolute():
                _repo_gp = Path(workflow.basedir).parent / _gp
                if _repo_gp.exists():
                    germline_file = str(_repo_gp)
            if not (str(germline_file).endswith(".txt") or ".txt." in str(germline_file)):
                _gv_tag = "hg38" if "38" in cfg_str("genome_ver", "hg19").lower() else "hg19"
                print(
                    "Note: 'germline' points to a VCF ({}). For ~20x faster tumor-only "
                    "filterGermline runs, build a one-time pre-stripped lookup via "
                    "`python workflow/scripts/build_germline_lookup.py --vcf {} "
                    "--out referenceFiles/1000g_{}_af001.txt.gz` (used automatically when "
                    "'germline' is omitted).".format(germline_file, germline_file, _gv_tag)
                )
        else:
            _gv_tag = "hg38" if "38" in cfg_str("genome_ver", "hg19").lower() else "hg19"
            _default_germline = (
                Path(workflow.basedir).parent / "referenceFiles" / f"1000g_{_gv_tag}_af001.txt.gz"
            )
            if _default_germline.exists():
                germline_file = str(_default_germline)
            else:
                raise ValueError(
                    "Tumor-only mode ('vcffilepath' without 'rg_normal') requires 'germline' "
                    "in config, or the default pre-stripped lookup at '{}' "
                    "(build once via `workflow/scripts/build_germline_lookup.py`).".format(
                        _default_germline
                    )
                )
else:
    print("Running without VCF: LOH segmentation and PureCN calibration disabled.")

# Optional target bin size (passed to `autoBin` when starting from BAM)
_raw_bin_size = cfg_str("bin_size")
bin_size = int(float(_raw_bin_size)) if _raw_bin_size else False

# -----------------------------------------------------------------------------
# Optional Pipeline Behavior Flags
# -----------------------------------------------------------------------------

# Whole-genome sequencing (WGS) mode switch
wgs_mode = cfg_bool("wgs_mode", False)

# Cell-line mode widens germline AF bounds and lowers CNVkit `-z` threshold to 0.01
cell_line = cfg_bool("cellline", False)

# Opt-in reference-allele capture-bias BAF recentering in `filterGermline` (disabled by default)
recenter_baf = cfg_bool("recenter_baf", False)

# If True, bypass `filterCI` segment merging on the non-PSCBS path
notfilterCI = cfg_bool("notfilterCI", False)

# High-purity toggle widens tumor-only germline AF window in `filterGermline`
high_purity = cfg_bool("high_purity", False)
_raw_purity = cfg_str("purity")
if _raw_purity and float(_raw_purity) > 0.8:
    print("High Purity detected")
    high_purity = True

# Manual `--purity ... --ploidy ...` override string
purity_ploidy_override = cfg_str("purity_ploidy")
has_purity_ploidy_override = bool(purity_ploidy_override)


def _extract_override_float(flag_str, names):
    """Extract float value for any CLI flag in `names` from `purity_ploidy_override`."""
    if not flag_str:
        return None
    toks = flag_str.split()
    for idx, tok in enumerate(toks):
        for nm in names:
            if tok == nm and idx + 1 < len(toks):
                try:
                    return float(toks[idx + 1])
                except ValueError:
                    return None
            if tok.startswith(nm + "="):
                try:
                    return float(tok.split("=", 1)[1])
                except ValueError:
                    return None
    return None


manual_purity_val = _extract_override_float(purity_ploidy_override, ("--purity",))
manual_ploidy_val = _extract_override_float(purity_ploidy_override, ("--ploidy",))
_man_parts = []
if manual_purity_val is not None:
    _man_parts.append("--manual-purity {}".format(manual_purity_val))
if manual_ploidy_val is not None:
    _man_parts.append("--manual-ploidy {}".format(manual_ploidy_val))
manual_override_flags = " ".join(_man_parts)

# Optional ASCAT G1000 loci whitelist for WGS mode (accepts both `G1000` and `1000G`)
G1000 = cfg_str("G1000") or cfg_str("1000G")
if wgs_mode and vcffilepath and not G1000:
    print(
        "Note: WGS mode without 'G1000' loci whitelist; all filtered germline SNPs "
        "will be retained."
    )

# Validate direct `.cnn` entry-point requirements upfront
if from_cnn:
    if not reference and not normal_bam_file:
        raise ValueError(
            "Starting from tumour .cnn ('tumour_target_cnn'/'tumour_cnn') requires "
            "'reference' (or 'normal_bam_file') in config."
        )
    if not wgs_mode and not tumour_antitarget_cnn:
        print(
            "Note: 'tumour_antitarget_cnn' not provided in WES .cnn mode; "
            "using an empty antitarget coverage file for 'cnvkit.py fix'."
        )

# Temporary scratch directory passed as `tmpdir` to segmentation jobs
# (created lazily inside the rule shell rather than at DAG parse time).
scratch_dir = cfg_str("scratch_dir") or str(wrkdir / "scratch")

# Segmentation method (`cbs`, `pscbs`, `flasso`, `haar`, etc.)
seg_method = cfg_str("seg_met", "cbs")

# Extra CLI flags passed to segmentation (when unset in PSCBS mode, segmentPSCBS.py
# uses weighted WES PSCBS + wave-adaptive undoTCN by default; set e.g. `extra: "-t 2.0"`
# or `extra: "--unweighted-pscbs"` to override)
seg_extra = cfg_str("extra")

# Post-`cnvkit.py fix` modal-masked multiscale GC LOESS drift correction (WES only;
# auto-disabled in WGS mode). Fits strictly on autosomal modal on-target windows and
# transfers the Target-fitted 100 kb + 1 Mb regional GC curves to Antitarget bins.
loess_denoise = cfg_bool("loess_denoise", True) and (not wgs_mode)
loess_mode = cfg_str("loess_mode", "multiscale_gc").lower()
if loess_mode not in ("multiscale_gc", "multiscale_soft", "local_gc"):
    raise ValueError(
        "Unsupported 'loess_mode': {!r}. Use 'multiscale_gc', 'multiscale_soft', or 'local_gc'.".format(
            loess_mode
        )
    )
loess_apply_broad_to_antitarget = cfg_bool("loess_apply_broad_to_antitarget", True)

# Pre-computed 100 kb / 1 Mb FASTA GC tracks NPZ (auto-discovered for hg19/hg38 in referenceFiles/;
# falls back cleanly to `genome` FASTA or rolling reference.cnn GC when absent).
_raw_gc_tracks = cfg_str("gc_tracks")
if _raw_gc_tracks:
    _gtp = Path(_raw_gc_tracks)
    if not _gtp.is_absolute():
        _repo_gtp = Path(workflow.basedir).parent / _gtp
        gc_tracks_file = str(_repo_gtp) if _repo_gtp.exists() else str(_gtp)
    else:
        gc_tracks_file = str(_gtp)
else:
    _gv_gc = "hg38" if "38" in cfg_str("genome_ver", "hg19").lower() else "hg19"
    _default_gc_tracks = (
        Path(workflow.basedir).parent / "referenceFiles" / f"gc_tracks_{_gv_gc}.npz"
    )
    gc_tracks_file = str(_default_gc_tracks) if _default_gc_tracks.exists() else ""

# Purity/ploidy estimator selection:
#   - `fast` (default): `estimate_purity_ploidy.py` (~1.5 s/sample, anchored on DLBCL GSM gene bodies)
#   - `purecn` (optional): legacy `PureCN.R` + `extract_solution.R`
purity_method = cfg_str("purity_method", "fast").lower()
if purity_method not in ("fast", "purecn"):
    raise ValueError(
        "Unsupported 'purity_method': {!r}. Use 'fast' (default) or 'purecn'.".format(purity_method)
    )
use_purecn = (purity_method == "purecn") or cfg_bool("use_purecn", False)
# Canonical output folder for purity/ploidy estimator deliverables:
#   - `purity_ploidy_optimiser/` when running the default fast estimator
#   - `purecn/` only when explicitly opting into legacy `purity_method: purecn`
purity_out_subdir = "purecn" if use_purecn else "purity_ploidy_optimiser"

# Curated anchor-gene coordinates TSV/BED used by the default fast estimator.
# Defaults to bundled `referenceFiles/DLBCL_genes.tsv` (97 DLBClass GSM gene bodies: GENCODE v19 + hg38).
# Set `anchor_genes: false` or `""` in config to disable anchor-gene scoring.
_default_anchor_genes = Path(workflow.basedir).parent / "referenceFiles" / "DLBCL_genes.tsv"
if "anchor_genes" not in config:
    anchor_genes_file = str(_default_anchor_genes) if _default_anchor_genes.exists() else ""
else:
    _raw_anchor = cfg_str("anchor_genes")
    if not _raw_anchor:
        anchor_genes_file = ""
    else:
        _ap = Path(_raw_anchor)
        if not _ap.is_absolute():
            _repo_ap = Path(workflow.basedir).parent / _ap
            anchor_genes_file = str(_repo_ap) if _repo_ap.exists() else str(_ap)
        else:
            anchor_genes_file = str(_ap)

# Optional purity bounds for the fast estimator
min_purity = cfg_str("min_purity")
max_purity = cfg_str("max_purity")

# Automatic two-pass LOH-rescue rerun for tumor-only samples:
# When enabled (default) in tumor-only mode without manual `high_purity`/`cellline`/override,
# pass 1 checks effective tumor DNA fraction f_DNA = p*psi / (p*psi + 2*(1-p)) (and DLBCL
# anchor-gene clipped-LOH signature). If triggered, Snakemake automatically reruns
# `filterGermline` with widened AF bounds (0.05 < AF < 0.95), re-segments, re-estimates
# purity/ploidy, and calibrates copy number.
# Supports backwards-compatible fallback aliases `auto_high_purity` & `high_purity_threshold`.
auto_loh_rescue = cfg_bool("auto_loh_rescue", cfg_bool("auto_high_purity", True))
auto_loh_purity_rescue_threshold = float(
    cfg_str("auto_loh_purity_rescue_threshold")
    or cfg_str("high_purity_threshold")
    or "0.65"
)
auto_high_purity = auto_loh_rescue
high_purity_threshold = auto_loh_purity_rescue_threshold
enable_auto_hp = bool(
    vcffilepath
    and (not rg_normal)
    and (not high_purity)
    and (not cell_line)
    and (not has_purity_ploidy_override)
    and auto_loh_rescue
)

# Optional export of calibrated `.cns`, `.seg`, `.png`, and `.csv` for runner-up solutions (#2-#5)
# into `{wrkdir}/alternatives/rank{r}_p{p}_psi{psi}/`:
#   - "off" (default): skip alternative exports
#   - "manual_review": export when QC warnings fired, Flagged=TRUE, or Purity <= low_purity_review_threshold
#   - "all": always export #2-#5 for every sample
export_alternative_solutions = cfg_str("export_alternative_solutions", "off").lower()
if export_alternative_solutions not in ("off", "manual_review", "all"):
    raise ValueError(
        "Unsupported 'export_alternative_solutions': {!r}. Use 'off', 'manual_review', or 'all'.".format(
            export_alternative_solutions
        )
    )
low_purity_review_threshold = float(cfg_str("low_purity_review_threshold", "0.30"))

# Cluster job grouping toggle (default: True). Set `enable_job_grouping: false`
# in config to submit each rule as an independent cluster job, or override
# individual rule groups via Snakemake `--groups` CLI flags.
enable_job_grouping = cfg_bool("enable_job_grouping", True)


def rule_group(name):
    """Return Snakemake group name when job grouping is enabled, else None."""
    return name if enable_job_grouping else None


# Optional ploidy search window (applies to both `fast` and `purecn`):
#   - When `ploidy` is configured, centers the window at [ploidy - 0.5, ploidy + 0.5]
#     (explicit `min_ploidy` / `max_ploidy` override either bound if also given).
#   - Otherwise optional `min_ploidy` / `max_ploidy` bounds apply directly
#     (default upper bound: 6.0; fast estimator default lower bound: 1.60).
_raw_ploidy = cfg_str("ploidy")
_raw_min_ploidy = cfg_str("min_ploidy")
_raw_max_ploidy = cfg_str("max_ploidy")
if _raw_ploidy:
    ploidy = True
    min_ploidy = _raw_min_ploidy if _raw_min_ploidy else str(float(_raw_ploidy) - 0.5)
    max_ploidy = _raw_max_ploidy if _raw_max_ploidy else str(float(_raw_ploidy) + 0.5)
else:
    ploidy = bool(_raw_min_ploidy or _raw_max_ploidy)
    min_ploidy = _raw_min_ploidy
    max_ploidy = _raw_max_ploidy


def is_detected_high_purity(wildcards=None):
    """Query `checkpoint check_high_purity` to decide whether pass-2 high-purity outputs are used."""
    if not enable_auto_hp:
        return False
    tumour_name = (
        getattr(wildcards, "tumour", None)
        if wildcards is not None
        else None
    ) or tumour[0]
    flag_path = checkpoints.check_high_purity.get(tumour=tumour_name).output.flag
    return Path(flag_path).read_text().strip().upper().startswith("HIGH_PURITY")


def get_selected_pass(wildcards=None):
    """Return 'high_purity' when Pass-2 auto high-purity triggered, else 'pass1'."""
    return "high_purity" if is_detected_high_purity(wildcards) else "pass1"


def get_final_germline_vcf(wildcards=None):
    """Return winning pass germline VCF (`pass1` or widened `high_purity`) for promotion."""
    return wrkdir / get_selected_pass(wildcards) / "germline" / "germline.vcf"


def get_calibrated_input_cns(wildcards):
    """Return winning pass `.filterchrom.cns` (`pass1` or re-segmented `high_purity`)."""
    return wrkdir / get_selected_pass(wildcards) / (wildcards.tumour + ".filterchrom.cns")


# -----------------------------------------------------------------------------
# Static Chromosomal Sex Config & Pseudoautosomal Region (PAR) Helpers
# -----------------------------------------------------------------------------
# Note: Chromosomal sex inference from `.cns` files and estimator CSVs is
# performed at runtime inside `cnvkit_call.py` and `format_plot_title.py`
# (never inside Snakemake `params:` lambdas), so rule `params` stay 100% static
# across parent DAG construction, cluster group jobs, and reruns.


def get_configured_sex_value():
    """Return static 'male', 'female', or '' from config keys (never reads output files)."""
    for key in ("sex", "sample_sex", "gender"):
        raw = cfg_str(key)
        if raw:
            s = raw.upper()
            if s in ("M", "MALE", "Y"):
                return "male"
            if s in ("F", "FEMALE", "X"):
                return "female"
    return ""


def get_configured_sex_flag(allow_purity_override=False):
    """Return static '-x male', '-x female', or '' strictly from config (zero file I/O)."""
    if allow_purity_override and has_purity_ploidy_override:
        if any(
            tok in purity_ploidy_override.split()
            for tok in ("-x", "--sample-sex", "-g", "--gender")
        ):
            return ""
    sex_val = get_configured_sex_value()
    return "-x {}".format(sex_val) if sex_val else ""


def get_parx_flag():
    """Return '--diploid-parx-genome grch37|grch38' matching genome_ver when recognized."""
    gv = cfg_str("genome_ver", "hg19").lower()
    if "38" in gv:
        return "--diploid-parx-genome grch38"
    if "19" in gv or "37" in gv:
        return "--diploid-parx-genome grch37"
    return ""
