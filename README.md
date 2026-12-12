# CNV Calling Pipeline

Author: Shashwat Sahay (shashwat.sahay@charite.de)

A Snakemake pipeline built on CNVkit that implements `mosdepth`-based bin coverage counting, wave-adaptive run-aware PSCBS joint total copy-number and BAF segmentation, fast joint CN+BAF+somatic purity/ploidy estimation anchored on DLBCL GSM driver gene bodies (with legacy PureCN available as an opt-in option), automatic tumor-only two-pass LOH-rescue re-filtering/re-segmentation/re-calibration, optional runner-up (`#2`–`#5`) solution exports, and sex-chromosome-aware float-ploidy copy-number calibration (`--center linear_mean`).

Currently tested extensively on WES cohorts (frozen & FFPE, tumor-only & tumor-normal) and supporting WGS mode. Planned scientific enhancements (mode-specific PSCBS `tauA`/Paired PSCBS/WES weight deduplication, low-memory indexed 1000G lookup, calibrated plot bin alignment, etc.) are tracked in [FUTURE_TODO.md](FUTURE_TODO.md). For interpreting the QC summary plots, see [docs/calibrated_summary_plot_guide.md](docs/calibrated_summary_plot_guide.md) (PDF: [docs/calibrated_summary_plot_guide.pdf](docs/calibrated_summary_plot_guide.pdf)).

## Prerequisites

Install Snakemake in a Conda/Mamba environment (we recommend [Miniforge3](https://github.com/conda-forge/miniforge)):

```bash
git clone https://github.com/ChapuyLab/CNVCaller.git
cd CNVCaller
mamba env create -f workflow/envs/cnvkit-base.yaml
```

### One-Time Setup: Pre-Stripped 1000G Germline Lookup (Recommended for Tumor-Only Mode)

In tumor-only mode, `filterGermline` cross-references tumor variants against common 1000 Genomes SNPs (`AF > 0.001`). Parsing a full 2,504-sample 1000G VCF takes several minutes per sample. Instead, run the standalone helper script `workflow/scripts/build_germline_lookup.py` **once during setup** (it is never run from inside the Snakemake pipeline) to build a compact `chrom:pos:ref:alt` `.txt.gz` lookup table:

```bash
# Run once on a compute node (adjust paths / filename for hg38 -> 1000g_hg38_af001.txt.gz):
srun -p compute --cpus-per-task=2 --mem=4G --time=00:30:00 \
  python workflow/scripts/build_germline_lookup.py \
    --vcf /path/to/ALL.chrALL.SNP.phase3_integrated_v5a.20130502.genotypes.vcf.gz \
    --out referenceFiles/1000g_hg19_af001.txt.gz
```

Once `referenceFiles/1000g_hg19_af001.txt.gz` (or `referenceFiles/1000g_hg38_af001.txt.gz` when `genome_ver: hg38`) is in place, you can omit `germline:` from `config.yaml` and tumor-only runs will load it automatically by default (~20x faster).

## Supported Entry Points

1. **Full BAM/CRAM + pooled normals (recommended):** Provide `tumour_bam_file`, `normal_bam_file` (list of matched/pooled controls from the same kit), `genome`, `map_file`, and `target_file` (WES).
2. **Tumour BAM/CRAM without normals (flat reference):** Leave `normal_bam_file: []` (or omit it) and omit `reference`; the pipeline automatically runs `createFlatReference` using the exact bins produced by `autoBin`.
3. **Start directly at the `.cnr` (`fix`) stage from pre-computed `.cnn` + `reference` (recommended for multi-sample cohorts):** Pre-run the bundled cohort prep sub-workflow (`workflow/cohort_prep.smk`) once per capture kit to generate shared `autobin` bins, per-sample mosdepth `.targetcoverage.cnn` / `.antitargetcoverage.cnn` files, and a pooled `reference.cnn`. Then pass `tumour_target_cnn` (or alias `tumour_cnn`), `tumour_antitarget_cnn` (for WES; optional in WGS or target-only mode), and `reference` to the main pipeline — `autoBin`, `createCoverage`, and `reference`/`createFlatReference` are skipped automatically, and `tumour_bam_file`, `normal_bam_file`, `target_file`, `map_file`, and `genome` are not required.
4. **Start from pre-existing `{tumour}.cnr`:** Place `{tumour}.cnr` in `workdir/` and omit BAM/`.cnn` inputs.

## Configuration (`config/config.yaml`)

Create a per-sample config YAML based on `config/config.yaml`:

### Required core keys
1. `pid`: Patient ID (string).
2. `tumour_sample`: Output sample name.
3. `workdir`: Absolute path to the working directory.

### BAM / Reference inputs (required when starting from BAM/CRAM)
4. `genome`: Reference genome FASTA.
5. `map_file`: CNVkit accessible-regions BED (version-matched to `genome`).
6. `target_file`: Capture kit bait BED (omit when `wgs_mode: true`).
7. `tumour_bam_file`: Tumour BAM or CRAM path.
8. `normal_bam_file`: List of control BAM/CRAM paths (leave empty `[]` to build `FlatReference.cnn` automatically).

### Direct `.cnn` + `reference` entry point (start at `.cnr` stage)
9. `tumour_target_cnn` (or alias `tumour_cnn`): Pre-computed tumour target `.cnn` file.
10. `tumour_antitarget_cnn`: Pre-computed tumour antitarget `.cnn` file (optional in WGS/target-only mode).
11. `reference`: Pre-built CNVkit `.cnn` reference (pooled or flat) to reuse across samples.

### Variant / BAF / Purity-Ploidy inputs (optional — omit `vcffilepath` to run without LOH/calibration)
12. `vcffilepath`: Combined germline+somatic VCF (Mutect2, Strelka, HaplotypeCaller, or bcftools).
13. `rg_tumour`: Tumour sample column name in the VCF `#CHROM` header.
14. `rg_normal`: Matched normal sample column name in the VCF header (omit for tumor-only mode).
15. `germline`: 1000G germline lookup (`.txt.gz` or `.vcf.gz`) for tumor-only VCF mode. Optional when the pre-stripped default `referenceFiles/1000g_<hg19|hg38>_af001.txt.gz` has been built via `workflow/scripts/build_germline_lookup.py`.

### Purity & ploidy estimation flags
- `purity_method`: `fast` (**default**, runs `estimate_purity_ploidy.py` in ~2.5 s/sample across ploidy `1.6`–`6.0`, emitting PureCN-compatible `purity_ploidy_optimiser/{tumour}.csv`, `purity_ploidy_optimiser/{tumour}_solutions.tsv`, `purity_ploidy_optimiser/{tumour}_anchor_variants.tsv`, and the 2D `(ploidy, purity)` grid-search heatmap with top-ranked candidate dots in `purity_ploidy_optimiser/{tumour}_grid_search.png`) or `purecn` (optional legacy `PureCN.R` + `extract_solution.R`, writing under `purecn/`). Also accepts `use_purecn: true`.
- `anchor_genes`: Path to curated driver-gene coordinates TSV/BED used as somatic anchors by the default `fast` estimator. Defaults to bundled `referenceFiles/DLBCL_genes.tsv` (97 unique DLBClass GSM mutation genes using GENCODE v19 gene-body definitions for hg19 plus hg38 gene bodies; excludes hyperpolymorphic `HLA-A/B/C` automatically in tumor-only mode). Set `anchor_genes: false` or `""` to disable, or point to another cohort's BED/TSV.
- `auto_loh_rescue` (alias `auto_high_purity`): `true` (**default**) — in tumor-only mode (when `high_purity`, `cellline`, and `purity_ploidy` are not set), if Pass 1 detects high tumor DNA fraction (`f_DNA >= auto_loh_purity_rescue_threshold`) or a clipped-LOH anchor-gene signature, a Snakemake `checkpoint` (`check_high_purity`) automatically reruns `filterGermline` with `high_purity=True` (`0.05 < AF < 0.95`), re-segments (`high_purity/`), re-estimates purity/ploidy, promotes the winning deliverables to `germline/germline.vcf` and `purity_ploidy_optimiser/` (automatically removing per-pass `temp` intermediates), and calibrates `{tumour}_calibrated.{cns,seg,png}` (plus `{tumour}_calibrated_summary.png`) from the Pass-2 outputs. Set `false` to disable.
- `auto_loh_purity_rescue_threshold` (alias `high_purity_threshold`): Effective tumor DNA fraction `f_DNA = p*psi / (p*psi + 2*(1-p))` cutoff triggering the automatic tumor-only Pass-2 LOH rescue (default: `0.65`; equals purity for diploid and catches WGD LOH clipping at lower cellularity).
- `min_purity` / `max_purity`: Optional purity search bounds for the `fast` estimator (defaults: `0.14` / `1.00`).
- `min_ploidy` / `max_ploidy`: Optional ploidy search bounds (defaults: `1.60` / `6.0` for `fast`; `max_ploidy: 6` for `purecn`).
- `ploidy`: Centers the ploidy search window to `[ploidy - 0.5, ploidy + 0.5]` (applies to both `fast` and `purecn`; overridden if explicit `min_ploidy`/`max_ploidy` are also set).
- `purity_ploidy`: Manual override string (e.g. `"--purity 0.8 --ploidy 2"`). In `fast` mode, `estimate_purity_ploidy.py` still runs with `--manual-purity`/`--manual-ploidy` so `purity_ploidy_optimiser/{tumour}_{solutions.tsv,anchor_variants.tsv,grid_search.png}` and `{tumour}_calibrated_summary.png` are generated with the override pinned as `#1`; in legacy `purecn` mode, PureCN estimation is skipped.
- `export_alternative_solutions`: `"off"` (**default**), `"manual_review"` (exports when QC warnings fired, `Flagged=TRUE`, or `Purity <= low_purity_review_threshold`), or `"all"`. Exports calibrated `.cns`, `.seg`, `.png`, and `.csv` for runner-up solutions (`#2`–`#5`) into `alternatives/rank{r}_p{p}_psi{psi}/` plus `alternatives/{tumour}_alternatives_manifest.tsv` (`fast` mode without manual override).
- `low_purity_review_threshold`: Purity cutoff triggering alternative solution export in `"manual_review"` mode (default: `0.30`).
- `purecn_mem` / `purecn_extra`: Optional resource and CLI overrides used only when `purity_method: purecn`.
- Calibrated & summary plots: `{tumour}_calibrated.png` automatically displays sample ID, actual purity and ploidy, chromosomal sex (`M`/`F`), and the purity assessment method / fallback plus mode (`TN` or `TO`), e.g. `Method: CN_BAF_GRID (TO)`, `Method: CN_BAF_GRID+SOMATIC (TO, HP-Pass2)`, `Method: CNLOH_ONLY (TN)`, `Method: SOMATIC_PEAK (TO)`, `Method: DRIVER_ANCHOR (TO)`, `Method: LOW_ABERRATION_GRID (TO)`, `Method: UNIDENTIFIABLE_SILENT (TO)`, `Method: PureCN (TN)`, or `Method: MANUAL_OVERRIDE (TO)`. In `fast` mode, `combine_summary_plot` also generates `{tumour}_calibrated_summary.png` vertically stacking `purity_ploidy_optimiser/{tumour}_grid_search.png` (top) above `{tumour}_calibrated.png` (bottom).

### Optional tuning flags
- `logdir`: Log directory (relative paths resolve under `workdir`; default `workdir/logs`).
- `genome_ver`: Genome build (`hg19`/`grch37` or `hg38`/`grch38`, default `hg19`).
- `seg_met`: Segmentation method (`cbs` default, `pscbs`, `flasso`, `haar`).
- `extra`: Extra CLI flags forwarded to the segmenter. In `pscbs` mode, `segmentPSCBS.py` uses **wave-adaptive `undoTCN` by default** (base `1.5`, max `6.0`, scaling per sample with 50-bin wave ratio and short-range target noise); pass e.g. `extra: "-t 1.0"` to force a fixed `undoTCN` instead (**lower** `undoTCN` produces **more** segments; **higher** `undoTCN` produces **fewer** segments).
- `notfilterCI`: Set `true` to bypass `filterCI` merging on the non-PSCBS path.
- `wgs_mode`: Set `true` for whole-genome sequencing mode.
- `G1000` (alias `1000G`): Optional ASCAT germline loci whitelist TSV (`chrom\tpos`) for WGS mode.
- `high_purity` / `purity`: Manually enables tumor-only germline AF window `(0.05, 0.95)` from Pass 1 (bypassing two-pass auto-rescue).
- `cellline`: Set `true` for cell lines (germline AF `(0.01, 0.99)`, CNVkit `-z 0.01`).
- `recenter_baf`: `false` (**default**) — opt-in log-odds recentering of the heterozygous SNP BAF cloud to `0.50` inside `filterGermline` for capture kits with strong short-fragment reference-allele bias (`|median AF - 0.50| > 0.015`).
- `sex` (aliases `sample_sex`, `gender`): Explicit sample sex (`male` or `female`); otherwise inferred at runtime from estimator CSV `Sex` or `.cns` coverage/BAF.
- `bin_size`: Optional target bin size passed to `cnvkit.py autobin`.
- `chromosomes`: Custom list of chromosomes to retain in `filterChromosomeCnr`/`filterChromosomeCns` (default: `1..22, X, Y`).
- `scratch_dir`: Scratch directory for segmentation tmpdir (default: `workdir/scratch`).
- `enable_job_grouping`: `true` (**default**) — groups connected rules into fewer cluster jobs (`bin_and_ref`, `coverage`, `segment`, `postprocess`, `purecn`) while running sub-second bookkeeping/checkpoint/finalizer rules locally (`localrules`). Set `false` to submit per-rule jobs, or pack parallel `coverage` BAM jobs via `--group-components coverage=4` / `profile/config.yaml`.

## Final Outputs (`workdir/`)

Per-pass intermediates (`pass1/`, `high_purity/`, `{tumour}.filterchrom.cnr`) are marked `temp(...)` and automatically cleaned up after promotion, leaving:

- `{tumour}.cnr`: Bin-level normalized $\log_2$ copy ratios.
- `germline/germline.vcf`: Winning heterozygous germline SNP VCF (Pass 1 or widened Pass 2).
- `{tumour}_uncalibrated.{cns,seg,png}`: Pass-1 median-centered uncalibrated segments, IGV/GISTIC SEG export, and genome plot.
- `{tumour}_calibrated.{cns,seg,png}`: Purity/ploidy-calibrated absolute copy-number calls (`cn`, `cn1`, `cn2`, `baf`), SEG export, and genome plot.
- `{tumour}_calibrated_summary.png`: Combined vertical QC plot (`grid_search.png` on top + `_calibrated.png` below; `fast` mode).
- `purity_ploidy_optimiser/` (or `purecn/` when `purity_method: purecn`):
  - `{tumour}.csv`: Selected purity, ploidy, sex, fit method, high-purity flag, and QC diagnostics.
  - `{tumour}_solutions.tsv`: Top-5 ranked `(purity, ploidy)` candidates.
  - `{tumour}_anchor_variants.tsv`: Curated driver-gene variants with local segment CN/LOH context (`fast` mode).
  - `{tumour}_grid_search.png`: 2D `(ploidy, purity)` loss surface with `#1`–`#5` match overlay and QC box (`fast` mode).
- `alternatives/` (when `export_alternative_solutions` is `"manual_review"` or `"all"`): `{tumour}_alternatives_manifest.tsv` plus calibrated `#2`–`#5` subdirectories.

## Cohort Preprocessing Sub-Workflow (`workflow/cohort_prep.smk`)

For multi-sample cohorts (especially tumor-only FFPE), run the bundled cohort prep sub-workflow **once per capture kit and genome build** so every sample shares identical `autobin` bin coordinates and a single pooled normal `reference.cnn`:

1. Create a TSV (or `.csv`) cohort metadata sheet with required columns `sample_name`, `bam` (accepts BAM or CRAM), and `sample_type` (strictly `control` or `tumor`):
   ```tsv
   sample_name	bam	sample_type
   CTRL_01	/path/to/ctrl01.bam	control
   CTRL_02	/path/to/ctrl02.cram	control
   TUM_01	/path/to/tum01.bam	tumor
   ```
2. Configure `config/cohort_prep.yaml` and run:
   ```bash
   snakemake --snakefile workflow/cohort_prep.smk --configfile config/cohort_prep.yaml --use-conda --cores 16
   ```
3. Outputs in `workdir/`:
   - `bins/target.bed` & `bins/antitarget.bed` (from one shared `cnvkit.py autobin` run, preferring `control` BAMs)
   - `coverage/{sample_name}.{target,antitarget}coverage.cnn` (parallel `mosdepth` coverage for all samples)
   - `reference/reference.cnn` (pooled control PoN when `sample_type == control` rows exist, or `FlatReference.cnn` if `build_flat_reference: true`)
   - `cohort_cnn_manifest.tsv` (ready-to-use `tumour_target_cnn`, `tumour_antitarget_cnn`, and `reference` paths for Entry Point 3)

## Running the Pipeline

See `helper.ipynb` for SLURM batch script generation examples, or run Snakemake directly:

```bash
snakemake --snakefile workflow/Snakefile --configfile config/config.yaml --use-conda --cores 4
```

On SLURM with job grouping (using the group-aware profile at `/home/sahays/snakemake/eils-smk-profile-v0.1/`):

```bash
snakemake \
  --profile /home/sahays/snakemake/eils-smk-profile-v0.1/ \
  --workflow-profile profile/ \
  --snakefile workflow/Snakefile \
  --configfile config/config.yaml \
  --use-conda --use-singularity -j 10
```
