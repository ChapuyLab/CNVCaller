# Future TODO & Planned Enhancements

Deferred scientific, architectural, and workflow improvements identified during pipeline code review. Kept separate from active fixes so they can be designed, benchmarked, and validated deliberately on cohorts.

---

## 1. Paired PSCBS, Mode-Specific `tauA` & WES SNP-Row Weighting (`PSCBS.py` + `segmentPSCBS.py`)

**Current behavior (kept intentionally for now):**
- `PSCBS.py` calls `segmentByNonPairedPSCBS(..., tauA = 0.04, ...)` on `tbl[, c("chromosome", "x", "CT", "betaT")]` (already lowered from `0.10` to `0.04` to preserve Pass-2 LOH-Rescue hetSNPs down to `0.05`/`0.95`).
- `merge_logR_baf_wes` emits one row per heterozygous SNP inside each WES bin (preserving full bin `weight` per row), and `tbl$w` is used only post-segmentation in `weighted.mean` (not passed into `segmentByNonPairedPSCBS`).

**Why revisit in a future version:**
1. **Mode-specific `tauA` tuning (cell lines & tumor-normal):**
   - `tauA = 0.04` preserves high-purity Pass-2 LOH SNPs (`0.05 < AF < 0.95`), but cell lines (`0.01 < AF < 0.99`) and pre-filtered matched tumor-normal pairs (`rg_normal` set) can still lose extreme clonal LOH SNPs near `0.01–0.04` / `0.96–0.99`.
2. **Matched-normal Paired PSCBS:**
   - When `rg_normal` is provided, germline heterozygosity is already known from the matched normal, so `segmentByPairedPSCBS` (or `tauA = 0.0` since `germline.vcf` is pre-filtered) avoids calling clonal LOH SNPs homozygous.
3. **WES bin multiplicity & weights:**
   - A bin with $k$ hetSNPs currently gets $k \times \text{weight}$ in `weighted.mean`, counts as $k$ loci toward `min.width = 5` and `tcnNbrOfLoci` (`probes`), and can be split across adjacent segments (requiring the overlap-snapping patch).
   - `tbl$w` is assigned in `PSCBS.py` but dropped by `tbl[, c("chromosome", "x", "CT", "betaT")]` before `segmentByNonPairedPSCBS`.

**Planned solution:**
- [ ] Make `tauA` CLI-configurable by mode (e.g., `0.0` when `rg_normal` is set, `0.01` for `cellline`, `0.04` default for tumor-only).
- [ ] Evaluate `segmentByPairedPSCBS` for matched tumor-normal cohorts.
- [ ] Normalize per-SNP row weights (`weight / k`) or deduplicate bins by `(bin_start, bin_end)` when computing `seg.mean` and `probes` in `PSCBS.py`, and benchmark weighted (`w = tbl$w`) vs unweighted PSCBS segmentation.
- [ ] Evaluate WGS folded-BAF upward bias in diploid regions ($\mathbb{E}[|\mathcal{N}(0.5, \sigma^2)|] > 0$) and compare against un-folded per-SNP subsampling or `PSCBS` DH diagnostics.

---

## 2. Additional Deferred Improvements

- [ ] **Low-memory indexed 1000G lookup (`filter_germline.py`):** Pre-stripped `referenceFiles/1000g_<hg19|hg38>_af001.txt.gz` (`build_germline_lookup.py`) resolved the parse bottleneck, but `filter_germline.py` still loads all entries into an in-memory Python `set`. Replacing the in-memory `set` with `bcftools isec` / `tabix` region queries would cut RAM from several GB to `<200 MB`.
- [ ] **Male reference (`-y` / `--male-reference`) support:** Add a `male_reference: bool` config option wired into `reference`, `createFlatReference`, `_infer_sex_from_cnarr`, `medianCenter`, and `calibratePurity`.
- [ ] **Sex-inference LOY vs female monosomy-X disambiguation (`cnvkit_call.py` / `format_plot_title.py` / `estimate_purity_ploidy.py`):** Revisit the fallback clause `(xr < 0.60 and xl_rel <= -0.80)` so female tumors with clonal monosomy X (`yr ≈ 0`) are not misclassified as male when estimator `Sex` and `config["sex"]` are unavailable (and keep `estimate_purity_ploidy.py:_infer_sex` synced with `cnvkit_call.py`).
- [ ] **Calibrated plot visual alignment (`plotting.smk`):** On `{tumour}_calibrated.png`, purity-rescaled `_calibrated.cns` segments are currently overlaid on raw unrescaled `.filterchrom.cnr` bins (which visually diverge at low/moderate purity). Consider either plotting rescaled bin points or annotating copy-number state lines on raw log2 coordinates.
- [ ] **Single-workdir multi-tumor mode:** Shared cohort `autobin` + coverage + PoN is handled by `workflow/cohort_prep.smk`; remaining work is wildcarding `germline.vcf` by `{tumour}` and mapping `tumour_sample` -> inputs via a sample sheet in `Snakefile` if multiple tumors ever need to share one `workdir`.
- [ ] **Snakemake config JSON/YAML schema validation:** Add `workflow/schemas/config.schema.yaml` and `validate(config, ...)` in `Snakefile`.
- [ ] **hg38 PureCN TxDb support (legacy opt-in path):** Add `bioconductor-txdb.hsapiens.ucsc.hg38.knowngene` (or a genome-specific PureCN env) when running `purity_method: purecn` with `genome_ver: hg38`.
- [ ] **Automated CI smoke test:** Add a tiny synthetic WES + WGS test dataset (1 male, 1 female) running end-to-end on GitHub Actions / SLURM.
