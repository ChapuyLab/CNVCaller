# How to Read the Calibrated Summary Plot (`*_calibrated_summary.png`)

*A practical, plain-English manual for reviewing tumor purity, ploidy, copy-number, and allele-balance quality control — no math or bioinformatics background required.*

> Also available as a formatted PDF: [calibrated_summary_plot_guide.pdf](calibrated_summary_plot_guide.pdf) (source: [calibrated_summary_plot_guide.tex](calibrated_summary_plot_guide.tex)).

---

## 1. The Big Picture: What Is This Plot Telling You?

When we sequence a tumor biopsy, the sample is never 100% pure cancer cells — it is always a mixture of **tumor cells** and **normal healthy cells** (blood vessels, immune cells, connective tissue). On top of that, cancer cells often gain extra copies of chromosomes, lose copies, or double their entire genome.

Before trusting downstream copy-number calls (such as gene deletions or amplifications), we must answer two core questions for every sample:
1. **Tumor Purity:** What percentage of the cells in the biopsy are cancer cells? *(Example: `Purity = 0.70` means 70% cancer cells and 30% normal cells.)*
2. **Tumor Ploidy:** On average, how many copies of each chromosome does a single cancer cell carry? *(Normal human cells carry 2 copies — one from each parent — so normal ploidy is `2.0`. A tumor that doubled its entire genome has ploidy around `3.5–4.0`.)*

The **Calibrated Summary Plot** stacks two views into one image so you can check at a glance whether the computer's Purity and Ploidy estimate matches the raw sequencing data:

![Anatomy of the Calibrated Summary Plot](images/plot_anatomy.png)

- **Quick Map:** **1** 2D Grid Search map of candidate Purity/Ploidy pairs; **2** Color-coded Diagnostics Box (start here!); **3** Ranked Top-5 Candidate Solutions table; **4** Genome-wide Copy Ratio (`log2`); **5** Genome-wide Allele Balance (`BAF`); **6** Sex chromosomes (`chrX` & `chrY`) on the far right.

---

## 2. Reading the Top-Left: The 2D Purity & Ploidy Search Map

Think of the top-left panel like a **topographic weather map** where the computer tested thousands of combinations of **Ploidy** (left-to-right, `1.6` to `6.0`) and **Purity** (bottom-to-top, `0.14` to `1.00`):

- **Dark purple / deep blue "valleys"** = combinations of Purity and Ploidy that fit the data **very well** (low error).
- **Green / bright yellow "hills"** = combinations that fit **poorly** (high error).
- **Red Star (`#1 Selected`):** The winning Purity and Ploidy chosen by the pipeline. Ideally sits cleanly inside a tight, dark valley.
- **Colored Circles (`#2–#5`):** The next-best alternative solutions found in other valleys (e.g., diploid ~`2.0` vs. doubled ~`4.0`).
- **Dashed White Horizontal Line (`Somatic peak`):** An independent purity estimate derived solely from cancer mutations (somatic SNVs). When the Red Star sits near this line, two independent lines of evidence agree.

---

## 3. Reading the Top-Right: The Candidate Solutions Table

Row `#1` (shaded pink) is the selected solution; rows `#2–#5` are the runner-up candidates.

| Column | Plain-English Meaning | What to Look For |
| :--- | :--- | :--- |
| **Rank** | `#1` (selected) through `#5`. | `#1` is used to calibrate the genome plot below. |
| **Purity** | Estimated fraction of cancer cells (`0.00–1.00`). | Multiply by 100 for percentage (`0.680` = 68% tumor). |
| **Ploidy** | Average chromosome copies per cancer cell. | Most lymphomas/DLBCL are near `2.00` (diploid); `>2.60` means whole-genome doubling (WGD) or triploidy. |
| **Grid L** | *Grid Loss* — how well this solution fits Copy Ratio + BAF alone. **Lower is better.** | If `#1` says `fallback`, the genome was too flat for the grid and purity came from somatic mutations instead. |
| **Comb L** | *Combined Loss* — Grid Loss plus agreement with somatic mutations and driver genes. **Lower is better.** | A large gap between `#1` and `#2` means a clear winner; nearly identical values mean a close tie worth checking. |
| **AncImp** | *Anchor Impossible Fraction* — fraction of known cancer-driver mutations (e.g., *MYD88*, *CD79B*, *TP53*) whose VAF is mathematically impossible under this solution. | **Lower is better (ideally `0.00–0.15`).** High values (`>= 0.50`) often mean purity is underestimated. |

---

## 4. The Traffic-Light Diagnostics Box (Start Here!)

- **BLUE BOX (Standard Fit — No Warnings):** The main 2D grid model worked cleanly and all automated QC checks passed. Do a quick 10-second visual check of the bottom plot and **accept**.
- **YELLOW / AMBER BOX (Fallback Method — No Red Warnings):** The genome is very quiet/flat, so the pipeline fell back cleanly to an alternative method (usually `SOMATIC_PEAK` or `CNLOH_ONLY`). Check `SomPeak` (`n` and `ΔBIC`) and confirm the bottom plot looks flat — usually **acceptable**.
- **RED BOX (`[MANUAL REVIEW]`):** One or more QC warnings triggered. **Red does not automatically mean the call is wrong** (for example, genuine tetraploid WGD tumors always turn red for human confirmation). Read the `Warnings:` line and check the table below.

### Every Possible Red Warning (`Warnings:` Line)

| Warning Text on Plot | What Triggered It (Plain English) | Recommended Action |
| :--- | :--- | :--- |
| `Non-diploid ploidy (...)` | Ploidy `> 2.60` (triploid/tetraploid) or `< 1.60` (haploid). | Check bottom plot: real WGD has crisp multi-level copy steps and 3:1 / 2:1 BAF bands. If mostly flat, check diploid runner-ups (`#2–#5`). |
| `Quiet genome (CNV purity unidentifiable)` | `< 2%` of genome has any CNV or BAF split and no somatic peak formed. | Purity cannot be reliably measured; flag as unidentifiable / low-confidence. |
| `Low purity conflicts w/ anchors (AncImp=...)` | Very low purity (`<= 0.20`), yet `>= 50%` of known driver mutations have VAFs too high to be possible at that purity. | Check `Anchors` VAF median (`2 × med`) and `alternatives/` for a higher-purity solution with low `AncImp`. |
| `Somatic overrode better CN+BAF fit` | Somatic mutations pulled `#1` away from a much cleaner Copy Ratio + BAF fit (`Grid L > 1.5×` worse). | Compare `#1` vs. the lowest-`Grid L` candidate. In tumor-only FFPE, private germline SNPs can occasionally inflate `SomPeak` — prefer the cleaner CN+BAF fit if they disagree. |
| `High FFPE seg noise (segs=...)` | `> 250` autosomal segments (or `> 170` with `targ_sd >= 0.23`). | Inspect for jagged "sawtooth" oversegmentation; if orange lines look clean, the warning is harmless. |
| `BAF shifted (mu_ref=...; consider recenter_baf: true)` | Balanced germline SNPs sit off-center (`|mu_ref - 0.50| > 0.035`, common in FFPE short-fragment capture) with `recenter_baf` off. | Enable `recenter_baf: true` in config and re-run. |
| `High f_DNA=... (LOH rescue needed)` | High tumor DNA fraction (`>= 0.65`) in tumor-only mode without Pass 2. | Enable `auto_loh_rescue: true` so Pass 2 widens the germline filter and rescues clipped LOH bands. |

---

## 5. Reading the Bottom Half: Copy Ratio & BAF Tracks

- **Upper Track — Copy Ratio (`log2`):** Grey dots are raw DNA bin measurements; orange horizontal lines are smoothed segments. `0.0` is neutral diploid; above `0` = gains; below `0` = deletions; deep drops far below `-1.8` = homozygous deletions (`cn = 0`).
- **Lower Track — B-Allele Frequency (`BAF`):** Grey dots are inherited heterozygous SNPs (`hetSNPs`). A **single band at `0.50`** means balanced maternal + paternal copies (`1+1` or `2+2`). **Two mirrored bands** mean allelic imbalance / LOH — and the **wider the split**, the **higher the tumor purity**.

### Visual Cheat Sheet: Matching Copy Ratio + BAF Together

| Biological Event | Copy Ratio (`log2`) | Allele Balance (`BAF`) | Plain-English Meaning |
| :--- | :--- | :--- | :--- |
| **Normal Diploid (`1+1`)** | Flat at `0.0` | Single band at `0.50` | One maternal + one paternal copy. Unchanged. |
| **Heterozygous Deletion (`1+0`)** | Drops below `0.0` | Splits into 2 wide bands | One parental copy lost; 1 copy remains. |
| **Homozygous Deletion (`0+0`)** | Sharp deep drop (`<< -1.8`) | Sparse/noisy or missing | Both copies lost in tumor cells (normally tiny/focal, e.g. *CDKN2A*). |
| **Single-Copy Gain (`2+1`)** | Rises above `0.0` | Splits into 2 moderate bands | One parental copy duplicated (`3` copies total, `2:1`). |
| **Copy-Neutral LOH (`2+0`)** | **Flat at `0.0`** | **Splits into 2 wide bands** | Lost one parent's copy and duplicated the other (still `2` copies total). |
| **Balanced Doubling (`2+2`)** | Flat at `0.0` (if whole genome doubled) | Single band at `0.50` | Both parental copies doubled equally. |

### Important Note on Sex Chromosomes (`chrX` and `chrY`)
- **Females (`XX`):** `chrX` sits near `log2 = 0.0` (`2` copies) with a `0.50` BAF band; `chrY` drops far below `-2.0`.
- **Males (`XY`):** `chrX` sits near `log2 = -1.0` (`1` copy vs. 2-copy reference) with no non-PAR hetSNPs. **`chrY` sits near `log2 = 0.0`** because CNVkit normalizes `chrY` against a **1-copy male baseline** — so a `chrY` line around `0.0` in a male is **normal `CN = 1`, NOT an amplification!**

---

## 6. 60-Second Review Flowchart & Six Practical Checks

![60-Second Sample Review Flowchart](images/review_flowchart.png)

1. **Do Copy Ratio and BAF tell the same story?** A real chromosome-arm deletion should show split BAF bands directly underneath. If BAF stays flat at `0.50` while `log2` waves gently, that wave is likely FFPE technical noise.
2. **Watch for "impossible broad homdels" (classic sign purity is too low!):** Real homozygous deletions (`cn = 0`, `log2 < -1.8`) are **tiny and focal** (e.g., *CDKN2A*). If a **large chromosome arm or 20–30 Mb block** plunges to `log2 ≈ -2.0` (`cn = 0`), purity is almost certainly **underestimated** (often because subclonal deletions pulled the average purity down). Check the `Anchors` VAF median (`2 × med` estimates diploid purity) and inspect higher-purity candidates in `alternatives/` where that broad drop snaps back to a normal heterozygous deletion (`log2 ≈ -1.0`, `cn = 1`).
3. **Check if `LOH-Resc: TRIGGERED` ran Pass 2:** In high-purity Tumor-Only (`TO`) samples (`f_DNA >= 0.65`), Pass 2 automatically widens the germline filter (`0.05 < AF < 0.95`) to recover extreme LOH bands — this is a *good* sign.
4. **Verify Sex against clinical records:** If a known male is called `Female`, check `chrY` — older male patients can have genuine *somatic loss of chromosome Y* (`chrY` drops while `chrX` stays at `-1.0`).
5. **Watch out for Tumor-Only FFPE quirks:** FFPE DNA has shorter fragments, causing wider dot clouds (higher `targ_sd`) and downward BAF drift (`μ_ref < 0.50`), handled via adaptive `undoTCN` and optional `recenter_baf`.
6. **When to override `#1` with a runner-up (`#2–#5`):** Only override if `#1` has a red warning or an impossible broad `cn = 0` deletion, AND another candidate clearly explains both Copy Ratio and BAF better with lower `AncImp` and plausible ploidy.

---

## 7. Complete Plain-English Glossary of Every Term on the Plot

### A. Header & Selected Solution Fields
- **`Purity` (`p`):** Fraction of cells in the biopsy that are cancer cells (`0.20–0.95` typical).
- **`f_DNA`:** *Effective Tumor DNA Fraction* — share of DNA molecules coming from tumor cells (equals Purity for diploid tumors; higher for WGD tumors since tetraploid cells carry twice as much DNA). `>= 0.65` triggers Pass 2 LOH-Rescue in tumor-only mode.
- **`Ploidy` (`ψ`):** Average chromosome copies per cancer cell (`2.00` = normal diploid; `3.2–4.2` = whole-genome doubled).
- **`Sex`:** Inferred from `chrX`/`chrY` (`Male` or `Female`).
- **`(TO)` vs. `(TN)`:** `TO` = Tumor-Only (no matched normal); `TN` = Tumor-Normal (matched normal available).
- **`Pass 1` / `Pass 2 LOH-Rescue` (`LOH-Resc`):** Two-pass tumor-only rescue that widens germline AF bounds from `0.15–0.85` to `0.05–0.95` when `f_DNA >= 0.65` or clipped-LOH anchors are detected.

### B. Estimation Methods (`Method:` Line)
- **`CN_BAF_GRID`** *(Blue)*: Main Copy Ratio + BAF 2D grid search found the best fit cleanly.
- **`CN_BAF_GRID+SOMATIC`** *(Blue)*: Main 2D grid search plus somatic SNV frequencies broke a tie or refined the fit.
- **`CNLOH_ONLY`** *(Yellow)*: Copy Ratio was flat; purity inferred from copy-neutral LOH bands in BAF.
- **`SOMATIC_PEAK`** *(Yellow)*: Genome too flat for CNVs; purity estimated from the main cluster of clonal somatic mutations (ploidy = `2.0`).
- **`DRIVER_ANCHOR`** *(Yellow)*: Flat genome with no genome-wide peak; purity rescued from curated driver-gene VAFs.
- **`LOW_ABERRATION_GRID`** *(Yellow)*: Very few CNVs (`2–4%`) and no mutation rescue; wide purity uncertainty.
- **`UNIDENTIFIABLE_SILENT`** *(Red)*: Flat genome (`< 2%` aberrant) with no usable mutation peak; purity cannot be determined.

### C. Genome, Noise & Segmentation Diagnostics
- **`Aberrant: CN / BAF / Any`:** Percentage of genome showing copy-number changes (`CN`), BAF splits (`BAF`), or either (`Any`).
- **`Δp` (Valley Width):** Purity uncertainty width across the dark valley (`< 0.15` tight; `> 0.35` wide).
- **`σ(log2R)`:** Residual noise of segment copy ratios around the fitted model (`< 0.10` clean; `> 0.18` noisy FFPE).
- **`μ_ref`:** Observed center of balanced germline hetSNPs (ideal `0.485–0.515`; FFPE capture bias can shift down to `0.41–0.46` unless recentered).
- **`undoTCN`:** Adaptive PSCBS smoothing threshold (automatically scales up ~`2.0–6.0` on noisy FFPE samples).
- **`targ_sd`:** Short-range bin-to-bin jitter across target regions (`< 0.18` clean; `>= 0.23` noisy FFPE).
- **`wave50`:** Medium-scale 50-bin coverage wave drift (`< 0.06` flat; `> 0.10` wavy).
- **`segs`:** Total autosomal copy-number segments (`50–180` healthy; `> 250` oversegmented).

### D. Variant, Driver-Anchor & Biological Terms
- **`hetSNPs`:** Common inherited heterozygous SNPs used to draw the BAF track.
- **`somatic SNVs`:** Candidate cancer-specific point mutations used for `SomPeak`.
- **`Anchors`:** Mutations inside curated lymphoma/cancer driver genes (e.g., *MYD88*, *CD79B*, *TP53*, *BCL2*, *CDKN2A*), reported with their VAF range (`min–max`, `med`, `IQR`). In a diploid tumor, `2 × med` gives a quick purity sanity check against `SomPeak` and `#1`.
- **`SomPeak`:** Independent purity estimate from the main clonal somatic SNV cluster, tagged `[overall SNVs]` or `[anchor genes]`.
- **`ΔBIC`:** Confidence score measuring how strongly a clonal mutation peak stands out above noise (`> 10` solid; `> 50` very strong).
- **`LOH` / `CN-LOH`:** Loss of one parental chromosome copy; in Copy-Neutral LOH (`2+0`), the remaining copy is duplicated so total copies stay at `2`.
- **`WGD`:** Whole-Genome Doubling (ploidy jumps from ~`2` to ~`3.5–4.0`).
- **`FFPE`:** Formalin-Fixed Paraffin-Embedded tissue preservation (short fragmented DNA → higher noise, handled by adaptive `undoTCN`, `recenter_baf`, and outlier dropping).

---

## 8. How to Apply a Manual Purity & Ploidy Override

If visual review shows a runner-up (`#2–#5`) or custom `(purity, ploidy)` fits better than `#1`, use one of two options:

### Option A — Instant Swap from `alternatives/` (No Re-Run Needed)
1. Check `{sample_dir}/alternatives/{tumour}_alternatives_manifest.tsv`.
2. If your chosen rank (`#2–#5`) is exported and its `loh_rescue_note` column is **empty**, copy its 4 files into the sample directory:
   ```bash
   ALT="{sample_dir}/alternatives/rank2_p0.530_psi1.99"
   cp "$ALT"/{tumour}_calibrated.{cns,seg,png} "{sample_dir}/"
   cp "$ALT"/{tumour}.csv "{sample_dir}/purity_ploidy_optimiser/"
   ```
   *(If `loh_rescue_note` warns that Pass 1 ran while your chosen alternative has `f_DNA >= 0.65`, use Option B with `high_purity: true` so clipped LOH bands are rescued.)*

### Option B — Custom Override via `config.yaml` (Re-Run Sample)
Add `purity_ploidy` to that sample's `config.yaml` (or notebook config dict) and re-run Snakemake for that sample:
```yaml
purity_ploidy: "--purity 0.30 --ploidy 2.0"
# Optional: if tumor-only with f_DNA >= 0.65 and only Pass 1 ran:
# high_purity: true
# Optional: if biological sex was miscalled due to somatic loss of chrY:
# sex: male
```
Snakemake will skip automatic purity/ploidy estimation and directly calibrate `{tumour}_calibrated.cns`, `{tumour}_calibrated.seg`, and `{tumour}_calibrated.png` to your specified values.

---

## 9. When to Escalate a Sample to a Bioinformatician
- A **Red `[MANUAL REVIEW]`** box where `#1` and `#2–#5` have very different ploidies (e.g., `2.0` vs. `3.8`) and it's unclear which fits better.
- An **impossible broad `cn = 0` deletion** (20–30 Mb+) suggesting underestimated purity.
- A **Sex mismatch** against clinical records *not* explained by male somatic loss of `chrY` (possible sample swap).
- **Severe oversegmentation** (`segs > 250`) or `BAF shifted` warning when `recenter_baf: true` was not enabled.
- A sample flagged **`UNIDENTIFIABLE_SILENT`** to decide whether to exclude it from purity-dependent downstream analyses.
