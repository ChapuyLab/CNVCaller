# Extension to CNVkit's `call` command supporting non-integer (float) tumor ploidy,
# mixed-sample autosomal/sex-chromosome scaling, and copy-number-weighted BAF rescaling.
"""Call copy number variants from segmented log2 ratios."""

from __future__ import annotations
import argparse
import csv
import logging
import math
import numpy as np
from numpy import ndarray
from pandas.core.frame import DataFrame
from pandas.core.series import Series
from skgenome import tabio

from cnvlib import segfilters
from cnvlib.cmdutil import load_het_snps, read_cna, verify_sample_sex
from cnvlib.cnary import CopyNumArray
from cnvlib.vary import VariantArray


def _weighted_median_col(sub_df: DataFrame, col: str) -> float | None:
    """Compute probe/length-weighted median of `col` in a segment DataFrame."""
    if sub_df.empty or col not in sub_df.columns:
        return None
    vals = sub_df[col].to_numpy(dtype=float)
    if "probes" in sub_df.columns:
        w = sub_df["probes"].to_numpy(dtype=float)
    else:
        w = (sub_df["end"].to_numpy(dtype=float) - sub_df["start"].to_numpy(dtype=float))
    mask = np.isfinite(vals) & np.isfinite(w) & (w > 0.0)
    if not np.any(mask):
        return None
    v, wt = vals[mask], w[mask]
    order = np.argsort(v)
    v, wt = v[order], wt[order]
    idx = int(np.searchsorted(np.cumsum(wt), 0.5 * wt.sum()))
    return float(v[min(idx, len(v) - 1)])


def _is_high_confidence_female_for_y_clamp(
    cnarr: CopyNumArray,
    variants: VariantArray | None,
    is_sample_female: bool,
    diploid_parx_genome: str | None,
) -> bool:
    """Return True ONLY when multi-modal evidence unambiguously confirms female sex.

    Prevents clamping chrY to 0 copies on ambiguous samples, noisy FFPE chrY profiles,
    or complete/partial somatic loss-of-Y (LOY) males misclassified as female.
    Requires ALL of:
      1. `is_sample_female` is True.
      2. chrY/autosome weighted-median depth ratio <= 0.03 (female cross-mapping floor).
      3. Positive diploid-X confirmation:
         - With VCF (`variants`): >= 10 non-PAR chrX hetSNPs (3-154 Mb) with
           0.10 <= AF <= 0.90 AND >= 3 SNPs on each side of 0.50 (symmetric
           heterozygous bands, impossible in hemizygous males), plus chrX/auto >= 0.55.
         - Without VCF: chrX/autosome weighted-median depth ratio >= 0.75.
    """
    if not is_sample_female:
        return False

    y_all_mask = cnarr.chr_y_filter(None).to_numpy(dtype=bool)
    if not np.any(y_all_mask):
        return False

    df = cnarr.data
    if "depth" not in df.columns:
        logging.info("Leaving chrY unclamped: missing 'depth' column to confirm female sex.")
        return False

    auto_df = cnarr.autosomes(diploid_parx_genome=diploid_parx_genome).data
    x_df = df[cnarr.chr_x_filter(diploid_parx_genome).to_numpy(dtype=bool)]
    y_df = df[y_all_mask]

    ad = _weighted_median_col(auto_df, "depth")
    xd = _weighted_median_col(x_df, "depth")
    yd = _weighted_median_col(y_df, "depth")
    if ad is None or ad <= 0.0 or yd is None:
        logging.info("Leaving chrY unclamped: insufficient autosomal/chrY depth to confirm female sex.")
        return False

    yr = yd / ad
    xr = (xd / ad) if (xd is not None) else None

    if yr > 0.03:
        logging.info(
            "Leaving chrY unclamped: chrY/auto depth ratio %.4f > 0.03 (not unambiguously female).",
            yr,
        )
        return False

    if variants is not None and len(variants) > 0:
        vdf = variants.data
        ch_norm = (
            vdf["chromosome"]
            .astype(str)
            .str.replace(r"^chr", "", case=False, regex=True)
            .str.upper()
        )
        x_nonpar = vdf[
            (ch_norm == "X") & (vdf["start"] > 3_000_000) & (vdf["end"] < 154_000_000)
        ]
        if "alt_freq" in x_nonpar.columns:
            afs = x_nonpar["alt_freq"].to_numpy(dtype=float)
            afs = afs[np.isfinite(afs) & (afs >= 0.10) & (afs <= 0.90)]
            n_x_het = int(len(afs))
            n_lo = int(np.sum(afs < 0.50))
            n_hi = int(np.sum(afs > 0.50))
        else:
            n_x_het = len(x_nonpar)
            n_lo = n_hi = n_x_het // 2

        if n_x_het >= 10 and n_lo >= 3 and n_hi >= 3 and (xr is None or xr >= 0.55):
            logging.info(
                "Clamping chrY to 0 copies for high-confidence female "
                "(chrY/auto=%.4f, chrX/auto=%s, non-PAR chrX hetSNPs=%d [%d<0.5, %d>0.5]).",
                yr,
                f"{xr:.3f}" if xr is not None else "NA",
                n_x_het,
                n_lo,
                n_hi,
            )
            return True

        logging.info(
            "Leaving chrY unclamped: sex not 100%% confirmed female "
            "(chrY/auto=%.4f, chrX/auto=%s, non-PAR chrX hetSNPs=%d [%d<0.5, %d>0.5]).",
            yr,
            f"{xr:.3f}" if xr is not None else "NA",
            n_x_het,
            n_lo,
            n_hi,
        )
        return False

    # VCF-free fallback: require unambiguous diploid chrX depth alongside absent chrY
    if xr is not None and xr >= 0.75:
        logging.info(
            "Clamping chrY to 0 copies for high-confidence female (VCF-free: chrY/auto=%.4f, chrX/auto=%.3f).",
            yr,
            xr,
        )
        return True

    logging.info(
        "Leaving chrY unclamped: VCF-free sex not 100%% confirmed female (chrY/auto=%.4f, chrX/auto=%s).",
        yr,
        f"{xr:.3f}" if xr is not None else "NA",
    )
    return False


def do_call(
    cnarr: CopyNumArray,
    variants: VariantArray | None = None,
    method: str = "threshold",
    ploidy: float = 2,
    purity: float | None = None,
    is_haploid_x_reference: bool = False,
    is_sample_female: bool = False,
    diploid_parx_genome: str | None = None,
    filters: list[str] | None = None,
    thresholds: tuple[float, float, float, float] | ndarray = (
        -1.1,
        -0.25,
        0.2,
        0.7,
    ),
) -> CopyNumArray:
    """Convert segmented log2 ratios (and optional hetSNP BAFs) to absolute CN calls.

    Supports `clonal` (continuous purity/ploidy inversion rounded to integer CN),
    `threshold` (hard log2 cutoffs around ploidy), and `none` (rescaling/filtering only).
    """
    if method not in ("threshold", "clonal", "none"):
        raise ValueError("Argument `method` must be one of: clonal, threshold, none")

    outarr = cnarr.copy()
    if filters:
        for filt in ("ci", "sem"):
            if filt in filters:
                logging.info("Applying filter '%s'", filt)
                outarr = getattr(segfilters, filt)(outarr)

    if variants:
        outarr["baf"] = variants.baf_by_ranges(outarr)

    # Only clamp female chrY to 0 copies when multi-modal chrY+chrX evidence is 100% conclusive;
    # leave ambiguous/uncertain sex samples completely unclamped.
    clamp_female_y = _is_high_confidence_female_for_y_clamp(
        outarr, variants, is_sample_female, diploid_parx_genome
    )

    # Always compute reference/expect and continuous absolute copy numbers once
    abs_df = absolute_dataframe(
        outarr,
        ploidy,
        purity if (purity and purity < 1.0) else 1.0,
        is_haploid_x_reference,
        diploid_parx_genome,
        is_sample_female,
        clamp_female_y=clamp_female_y,
    )
    absolutes = abs_df["absolute"]

    if purity and purity < 1.0:
        logging.info("Rescaling sample with purity %g, ploidy %g", purity, ploidy)
        # Recalculate sample log2 ratios after rescaling for purity
        outarr["log2"] = log2_ratios(
            outarr, absolutes, ploidy, is_haploid_x_reference, diploid_parx_genome
        )
        if variants:
            # Rescale B-allele frequencies using copy-number-weighted purity adjustment,
            # clipped to [0, 1] to prevent spurious LOH on amplified segments.
            outarr["baf"] = rescale_baf(
                purity,
                outarr["baf"],
                tumor_cn=absolutes,
                normal_cn=abs_df["expect"],
            )

    if method == "threshold":
        tokens = ["%g" % t for t in thresholds]
        logging.info("Setting copy numbers from thresholds: %s", ", ".join(tokens))
        cn_series = absolute_threshold(
            outarr, ploidy, thresholds, is_haploid_x_reference, diploid_parx_genome
        )
        if clamp_female_y:
            y_all_mask = outarr.chr_y_filter(None).to_numpy(dtype=bool)
            cn_series = cn_series.where(~y_all_mask, 0.0)
        outarr["cn"] = _safe_round_int(cn_series)
    elif method == "clonal":
        outarr["cn"] = _safe_round_int(absolutes)

    if method != "none" and "baf" in outarr:
        # Calculate major and minor allelic copy numbers (s.t. cn1 >= cn2 >= 0)
        baf_clipped = outarr["baf"].clip(lower=0.0, upper=1.0)
        upper_baf = ((baf_clipped - 0.5).abs() + 0.5).fillna(1.0).to_numpy()
        cn_num = outarr["cn"].astype(float)
        cn1_float = (absolutes * upper_baf).round().clip(lower=0.0, upper=cn_num)
        cn2_float = (cn_num - cn1_float).clip(lower=0.0)

        is_null = outarr["baf"].isna() & (cn_num > 0)
        cn1_float = cn1_float.mask(is_null, np.nan)
        cn2_float = cn2_float.mask(is_null, np.nan)

        outarr["cn1"] = cn1_float
        outarr["cn2"] = cn2_float

    if filters:
        for filt in ("ampdel", "cn"):
            if filt in filters:
                logging.info("Applying filter '%s'", filt)
                outarr = getattr(segfilters, filt)(outarr)

    outarr.sort_columns()
    return outarr


def _safe_round_int(values: Series) -> Series:
    """Round non-negative numeric copy numbers to ints, preserving NaNs safely if present."""
    rounded = values.round().clip(lower=0)
    if rounded.isna().any():
        return rounded.astype("Int64")
    return rounded.astype("int")


def absolute_threshold(
    cnarr: CopyNumArray,
    ploidy: float,
    thresholds: tuple[float, ...] | ndarray,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
) -> Series:
    """Call integer copy numbers by comparing log2 ratios against hard cutoffs."""
    absolutes = np.zeros(len(cnarr), dtype=float)
    log2_vals = cnarr["log2"].to_numpy(dtype=float)
    # Center around diploid thresholds shifted for ploidy != 2
    shift = np.log2(float(ploidy) / 2.0)
    adj_thresholds = np.asarray(thresholds, dtype=float) + shift
    for idx, val in enumerate(log2_vals):
        if np.isnan(val):
            absolutes[idx] = np.nan
            continue
        cn = 0
        for thr in adj_thresholds:
            if val >= thr:
                cn += 1
        absolutes[idx] = float(cn)
    return Series(absolutes, index=cnarr.data.index)


def log2_ratios(
    cnarr: CopyNumArray,
    absolutes: Series,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    min_abs_val: float = 1e-3,
    round_to_int: bool = False,
) -> Series:
    """Convert absolute copy numbers to log2 ratios, accounting for sex-chromosome reference."""
    if round_to_int:
        absolutes = absolutes.round()

    # Avoid a logarithm domain error
    ratios = np.log2(np.maximum(absolutes / float(ploidy), min_abs_val))
    # Adjust sex chromosomes to be relative to the reference
    if is_haploid_x_reference:
        ratios[(cnarr.chr_x_filter(diploid_parx_genome)).to_numpy()] += 1.0
    ratios[(cnarr.chr_y_filter(diploid_parx_genome)).to_numpy()] += 1.0
    return ratios


def absolute_clonal(
    cnarr: CopyNumArray,
    ploidy: float,
    purity: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> Series:
    """Calculate absolute copy number values from segment or bin log2 ratios."""
    df = absolute_dataframe(
        cnarr,
        ploidy,
        purity,
        is_haploid_x_reference,
        diploid_parx_genome,
        is_sample_female,
    )
    return df["absolute"]


def absolute_dataframe(
    cnarr: CopyNumArray,
    ploidy: float,
    purity: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    clamp_female_y: bool = False,
) -> DataFrame:
    """Compute vectorized absolute, expected, and reference copy numbers in a DataFrame."""
    df = get_as_dframe_and_set_reference_and_expect_copies(
        cnarr,
        ploidy,
        is_haploid_x_reference,
        diploid_parx_genome,
        is_sample_female,
        purity=purity,
    )
    log2_vals = df["log2"].to_numpy(dtype=float)
    ref_vals = df["reference"].to_numpy(dtype=float)
    exp_vals = df["expect"].to_numpy(dtype=float)

    if purity and purity < 1.0:
        ncopies = (ref_vals * np.exp2(log2_vals) - exp_vals * (1.0 - purity)) / purity
    else:
        ncopies = ref_vals * np.exp2(log2_vals)

    # Clamp finite negative values to 0.0 while preserving NaNs
    ncopies = np.where(np.isnan(ncopies), np.nan, np.maximum(0.0, ncopies))
    if clamp_female_y:
        # Only reached when multi-modal evidence conclusively confirms female sex
        y_all_mask = cnarr.chr_y_filter(None).to_numpy(dtype=bool)
        ncopies = np.where(y_all_mask, 0.0, ncopies)
    df["absolute"] = ncopies
    return df[["absolute", "expect", "reference"]]


def get_as_dframe_and_set_reference_and_expect_copies(
    cnarr: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
    purity: float | None = None,
) -> DataFrame:
    """Determine effective mixed-sample reference scale and normal-cell expected copies.

    With `--center median` on autosomes, autosomal `2**log2 = 1.0` corresponds to
    the mixed tumor+normal autosomal copy number:
        D_auto = purity * ploidy + 2 * (1 - purity)   (or `ploidy` when purity >= 1 / None).
    Normal contaminating cells always carry germline diploid/hemizygous copy numbers:
      - Autosomes & chrX PAR1/PAR2: expect = 2.0
      - Non-PAR chrX: expect = 2.0 (female) or 1.0 (male)
      - Non-PAR chrY: expect = 0.0 (female) or 1.0 (male)
    Using float `D_auto / 2.0` (instead of integer floor division `ploidy // 2`)
    prevents odd-ploidy (e.g. ploidy=3) male chrX/chrY inflation.
    """
    df = cnarr.copy().data
    p = float(purity) if (purity is not None and 0.0 < float(purity) < 1.0) else 1.0
    d_auto = p * float(ploidy) + 2.0 * (1.0 - p)

    # Defaults for autosomes (and PAR1/PAR2 when diploid_parx_genome is set)
    df["reference"] = np.repeat(d_auto, len(df))
    df["expect"] = np.repeat(2.0, len(df))

    x_mask = cnarr.chr_x_filter(diploid_parx_genome)
    y_mask = cnarr.chr_y_filter(diploid_parx_genome)

    df.loc[x_mask, "reference"] = (d_auto / 2.0) if is_haploid_x_reference else d_auto
    df.loc[x_mask, "expect"] = 2.0 if is_sample_female else 1.0

    df.loc[y_mask, "reference"] = d_auto / 2.0
    df.loc[y_mask, "expect"] = 0.0 if is_sample_female else 1.0

    if diploid_parx_genome is not None:
        # PAR1/2 are not covered on Y at all.
        pary_mask = cnarr.pary_filter(diploid_parx_genome)
        df.loc[pary_mask, "reference"] = 0.0
        df.loc[pary_mask, "expect"] = 0.0
    return df


def _log2_ratio_to_absolute(
    log2_ratio: float,
    ref_copies: float,
    expect_copies: float,
    purity: float | None = None,
) -> float:
    """Transform a scalar log2 ratio to absolute linear scale (clamped >= 0)."""
    if purity and purity < 1.0:
        ncopies = (ref_copies * 2**log2_ratio - expect_copies * (1 - purity)) / purity
    else:
        ncopies = _log2_ratio_to_absolute_pure(log2_ratio, ref_copies)
    if not np.isnan(ncopies):
        ncopies = max(0.0, float(ncopies))
    return ncopies


def _log2_ratio_to_absolute_pure(log2_ratio: float, ref_copies: float) -> float:
    """Transform a scalar log2 ratio to absolute linear scale (pure sample)."""
    return ref_copies * 2**log2_ratio


def rescale_baf(
    purity: float,
    observed_baf: Series,
    normal_baf: float = 0.5,
    tumor_cn: Series | None = None,
    normal_cn: Series | float = 2.0,
) -> Series:
    """Adjust B-allele frequencies for sample purity (with optional CN weighting) and clip to [0, 1].

    When `tumor_cn` ($C_T$) and `normal_cn` ($C_N$) are supplied, uses the exact
    DNA-fraction mixture model:
        obs_baf = (p * C_T * t_baf + (1 - p) * C_N * n_baf) / (p * C_T + (1 - p) * C_N)
        t_baf   = (obs_baf * (p * C_T + (1 - p) * C_N) - (1 - p) * C_N * n_baf) / (p * C_T)
    Results are clipped to [0, 1] so amplified segments or slight purity underestimates
    cannot produce `upper_baf > 1.0` and call spurious LOH (`cn2 = 0`).
    """
    if tumor_cn is not None:
        c_t = Series(tumor_cn, index=observed_baf.index, dtype=float)
        c_n = Series(normal_cn, index=observed_baf.index, dtype=float)
        total_dna = purity * c_t + (1.0 - purity) * c_n
        num = observed_baf * total_dna - (1.0 - purity) * c_n * normal_baf
        denom = purity * c_t
        tumor_baf = num / denom.where(denom > 0.0, np.nan)
        # On hemizygous normal chromosomes (C_N <= 1, e.g., male X/Y), germline is
        # non-heterozygous; keep observed BAF clipped rather than dividing by normal_baf=0.5.
        tumor_baf = tumor_baf.where(c_n >= 2.0, observed_baf)
    else:
        tumor_baf = (observed_baf - normal_baf * (1.0 - purity)) / purity

    return tumor_baf.clip(lower=0.0, upper=1.0)


def center_autosomes_weighted(
    cnarr: CopyNumArray,
    skip_low: bool = False,
    verbose: bool = False,
    diploid_parx_genome: str | None = None,
) -> None:
    """Re-center log2 ratios in-place using the genomic-length-weighted autosomal median.

    Unlike CNVkit's default `center_all("median")` (an unweighted median of per-chromosome
    medians over segment rows, which drifts upward whenever short focal homozygous deletions
    are segmented), weighting autosomal segments by genomic span (`end - start`) makes the
    baseline invariant to focal event count.
    """
    sub = cnarr.drop_low_coverage(verbose=verbose) if skip_low else cnarr
    auto = sub.autosomes(diploid_parx_genome=diploid_parx_genome)
    if not len(auto):
        return

    log2_vals = auto.data["log2"].to_numpy(dtype=float)
    weights = (
        auto.data["end"].to_numpy(dtype=float)
        - auto.data["start"].to_numpy(dtype=float)
    )
    valid = np.isfinite(log2_vals) & np.isfinite(weights) & (weights > 0.0)
    if not np.any(valid):
        cnarr.center_all(
            "median",
            skip_low=skip_low,
            verbose=verbose,
            diploid_parx_genome=diploid_parx_genome,
        )
        return

    vals = log2_vals[valid]
    w = weights[valid]
    order = np.argsort(vals, kind="mergesort")
    vals = vals[order]
    w = w[order]
    cum_w = np.cumsum(w)
    half = cum_w[-1] * 0.5
    idx = int(np.searchsorted(cum_w, half, side="left"))
    idx = min(idx, len(vals) - 1)
    if cum_w[idx] == half and idx + 1 < len(vals):
        center = 0.5 * float(vals[idx] + vals[idx + 1])
    else:
        center = float(vals[idx])

    shift = -center
    if verbose:
        logging.info(
            "Shifting log2 values by %f (length-weighted autosomal median)", shift
        )
    cnarr.data["log2"] += shift


def center_autosomes_linear_mean(
    cnarr: CopyNumArray,
    skip_low: bool = False,
    verbose: bool = False,
    diploid_parx_genome: str | None = None,
) -> None:
    """Re-center log2 ratios in-place so length-weighted autosomal mean(2**log2) == 1.0.

    Matches the exact physical definition of tumor ploidy (genome-wide mean copy
    number) so `D_auto = p * ploidy + 2 * (1 - p)` avoids median-centering bias on
    skewed/bimodal WGD genomes.
    """
    sub = cnarr.drop_low_coverage(verbose=verbose) if skip_low else cnarr
    auto = sub.autosomes(diploid_parx_genome=diploid_parx_genome)
    if not len(auto):
        return

    log2_vals = auto.data["log2"].to_numpy(dtype=float)
    weights = (
        auto.data["end"].to_numpy(dtype=float)
        - auto.data["start"].to_numpy(dtype=float)
    )
    valid = np.isfinite(log2_vals) & np.isfinite(weights) & (weights > 0.0)
    if not np.any(valid):
        center_autosomes_weighted(
            cnarr,
            skip_low=skip_low,
            verbose=verbose,
            diploid_parx_genome=diploid_parx_genome,
        )
        return

    # Cap extreme artifactual log2 > 4.0 when computing the genome-wide mean
    lin_vals = np.exp2(np.minimum(log2_vals[valid], 4.0))
    w = weights[valid]
    mean_ratio = float(np.sum(w * lin_vals) / np.sum(w))
    if mean_ratio > 0.0 and np.isfinite(mean_ratio):
        shift = -float(np.log2(mean_ratio))
        if verbose:
            logging.info(
                "Shifting log2 values by %f (length-weighted autosomal linear_mean)",
                shift,
            )
        cnarr.data["log2"] += shift


def _infer_sex_from_cnarr(cnarr: CopyNumArray) -> str:
    """Infer 'male' or 'female' directly from a CopyNumArray (.cns/.cns-seg).

    Mirrors the pipeline's weighted-median autosomal/chrX/chrY depth & log2 and
    non-PAR chrX BAF heterozygosity decision hierarchy so sex inference runs
    deterministically inside `cnvkit_call.py` rather than inside dynamic
    Snakemake `params:` lambdas. Assumes inputs were normalized to a diploid-X
    (female) reference.
    """
    df = cnarr.data
    if df.empty or "chromosome" not in df.columns:
        return "female"

    autosomes = {str(i) for i in range(1, 23)}

    def _to_float(val) -> float | None:
        if val is None:
            return None
        try:
            v = float(val)
            return v if math.isfinite(v) else None
        except (TypeError, ValueError):
            return None

    def _wmed(vw: list[tuple[float, float]]) -> float | None:
        vw = [(v, w) for v, w in vw if v is not None and w is not None and w > 0.0]
        if not vw:
            return None
        vw.sort(key=lambda item: item[0])
        half = sum(w for _, w in vw) / 2.0
        cum = 0.0
        for v, w in vw:
            cum += w
            if cum >= half:
                return v
        return vw[-1][0]

    has_st = "start" in df.columns
    has_en = "end" in df.columns
    has_l2 = "log2" in df.columns
    has_dp = "depth" in df.columns
    has_baf = "baf" in df.columns
    has_pr = "probes" in df.columns
    has_wt = "weight" in df.columns

    auto_d, x_d, y_d = [], [], []
    auto_l, x_l, y_l = [], [], []
    x_het_w, x_baf_w = 0.0, 0.0

    for row in df.itertuples(index=False):
        ch = str(getattr(row, "chromosome", "")).strip()
        if ch.lower().startswith("chr"):
            ch = ch[3:]
        ch = ch.upper()
        if ch == "23":
            ch = "X"
        elif ch == "24":
            ch = "Y"
        if ch not in autosomes and ch not in ("X", "Y"):
            continue

        st = _to_float(getattr(row, "start", None)) if has_st else None
        en = _to_float(getattr(row, "end", None)) if has_en else None
        w = _to_float(getattr(row, "probes", None)) if has_pr else None
        if w is None or w <= 0.0:
            w = _to_float(getattr(row, "weight", None)) if has_wt else None
        if w is None or w <= 0.0:
            w = max(1.0, en - st) if (st is not None and en is not None) else 1.0

        l2 = _to_float(getattr(row, "log2", None)) if has_l2 else None
        d = _to_float(getattr(row, "depth", None)) if has_dp else None
        if d is not None and d < 0.0:
            d = None
        baf = _to_float(getattr(row, "baf", None)) if has_baf else None

        if ch in autosomes:
            if l2 is not None:
                auto_l.append((l2, w))
            if d is not None:
                auto_d.append((d, w))
        elif ch == "X":
            if l2 is not None:
                x_l.append((l2, w))
            if d is not None:
                x_d.append((d, w))
            if baf is not None and 0.0 <= baf <= 1.0:
                in_nonpar = True
                if st is not None and en is not None:
                    in_nonpar = (st > 3_000_000) and (en < 154_000_000)
                if in_nonpar:
                    x_baf_w += w
                    if 0.25 <= baf <= 0.75:
                        x_het_w += w
        elif ch == "Y":
            if l2 is not None:
                y_l.append((l2, w))
            if d is not None:
                y_d.append((d, w))

    ad, xd, yd = _wmed(auto_d), _wmed(x_d), _wmed(y_d)
    al, xl, yl = _wmed(auto_l), _wmed(x_l), _wmed(y_l)
    xr = (xd / ad) if (ad is not None and ad > 0.0 and xd is not None) else None
    yr = (yd / ad) if (ad is not None and ad > 0.0 and yd is not None) else None
    yx = (yd / xd) if (xd is not None and xd > 0.0 and yd is not None) else None
    xl_rel = (xl - al) if (al is not None and xl is not None) else None
    yl_rel = (yl - al) if (al is not None and yl is not None) else None
    x_het = (x_het_w / x_baf_w) if x_baf_w > 0.0 else None

    if yr is not None:
        if yr >= 0.10 and (yx is None or yx >= 0.05):
            return "male"
        if (
            yr >= 0.06
            and (yx is None or yx >= 0.05)
            and (yl_rel is None or yl_rel >= -2.5)
            and (x_het is None or x_het < 0.2)
        ):
            return "male"
        if (
            xr is not None
            and xl_rel is not None
            and (x_het is None or x_het < 0.2)
            and (
                (xr < 0.65 and xl_rel <= -0.60 and yr >= 0.04)
                or (xr < 0.60 and xl_rel <= -0.80)
            )
        ):
            return "male"
        return "female"
    if xr is not None:
        return "male" if (xr < 0.72 and (x_het is None or x_het < 0.2)) else "female"
    if yl_rel is not None and yl_rel >= -1.0 and (x_het is None or x_het < 0.2):
        return "male"
    if xl_rel is not None and xl_rel <= -0.5 and (x_het is None or x_het < 0.2):
        return "male"
    return "female"


def _read_purity_file_csv(purity_file: str) -> tuple[float, float, str | None]:
    """Read `(purity, max(1.0, ploidy), sex_or_None)` from a fast-estimator or PureCN CSV."""
    raw_purity = None
    raw_ploidy = None
    raw_sex = ""
    with open(purity_file, "rt", newline="") as fh:
        reader = csv.DictReader(fh)
        row = next(reader, None)
        if row and "Purity" in row and "Ploidy" in row:
            raw_purity = (row.get("Purity") or "").strip()
            raw_ploidy = (row.get("Ploidy") or "").strip()
            raw_sex = (row.get("Sex") or row.get("sex") or "").strip()
        else:
            fh.seek(0)
            lines = fh.readlines()
            if len(lines) >= 2:
                cols = lines[1].split(",")
                if len(cols) >= 3:
                    raw_purity = cols[1].strip()
                    raw_ploidy = cols[2].strip()
                if len(cols) >= 4:
                    raw_sex = cols[3].strip()

    try:
        purity_val = float(raw_purity)
        ploidy_val = float(raw_ploidy)
        if not (
            math.isfinite(purity_val)
            and math.isfinite(ploidy_val)
            and 0.0 < purity_val <= 1.0
            and ploidy_val > 0.0
        ):
            raise ValueError("out of range")
    except (TypeError, ValueError) as exc:
        raise ValueError(
            f"Invalid Purity ({raw_purity!r}) or Ploidy ({raw_ploidy!r}) in "
            f"estimator output '{purity_file}'. Check purity/ploidy fit or set "
            f"'purity_ploidy' manually."
        ) from exc

    sex_norm = raw_sex.upper()
    if sex_norm in ("M", "MALE", "Y"):
        sex_val: str | None = "male"
    elif sex_norm in ("F", "FEMALE", "X"):
        sex_val = "female"
    else:
        sex_val = None

    return purity_val, max(1.0, ploidy_val), sex_val


def _cmd_call(args: argparse.Namespace) -> None:
    """Call copy number variants from segmented log2 ratios."""
    cnarr = read_cna(args.filename)

    # Resolve purity, ploidy, and chromosomal sex cleanly at runtime:
    #   CLI flags (--purity, --ploidy, -x) > --purity-file CSV > CNS sex inference.
    purity = args.purity
    ploidy = args.ploidy
    sample_sex = args.sample_sex

    if args.purity_file:
        csv_purity, csv_ploidy, csv_sex = _read_purity_file_csv(args.purity_file)
        if purity is None:
            purity = csv_purity
        if ploidy is None:
            ploidy = csv_ploidy
        if sample_sex is None and csv_sex is not None:
            sample_sex = csv_sex
        logging.info(
            "Loaded purity/ploidy metadata from %s (purity=%.4f, ploidy=%.4f, csv_sex=%s)",
            args.purity_file,
            csv_purity,
            csv_ploidy,
            csv_sex or "unset",
        )

    if ploidy is None:
        ploidy = 2.0

    if sample_sex is None:
        sample_sex = _infer_sex_from_cnarr(cnarr)
        logging.info("Inferred chromosomal sex from input CNS: %s", sample_sex)

    if args.center_at is not None:
        logging.info("Shifting log2 ratios by %f", -args.center_at)
        cnarr["log2"] -= args.center_at
    elif args.center == "linear_mean":
        center_autosomes_linear_mean(
            cnarr,
            skip_low=args.drop_low_coverage,
            verbose=True,
            diploid_parx_genome=args.diploid_parx_genome,
        )
    elif args.center == "median":
        center_autosomes_weighted(
            cnarr,
            skip_low=args.drop_low_coverage,
            verbose=True,
            diploid_parx_genome=args.diploid_parx_genome,
        )
    elif args.center:
        cnarr.center_all(
            args.center,
            skip_low=args.drop_low_coverage,
            verbose=True,
            diploid_parx_genome=args.diploid_parx_genome,
        )

    varr = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        args.min_variant_depth,
        args.zygosity_freq,
    )
    is_sample_female = verify_sample_sex(
        cnarr, sample_sex, args.male_reference, args.diploid_parx_genome
    )
    cnarr = do_call(
        cnarr,
        varr,
        args.method,
        ploidy,
        purity,
        args.male_reference,
        is_sample_female,
        args.diploid_parx_genome,
        args.filters,
        args.thresholds,
    )
    tabio.write(cnarr, args.output or cnarr.sample_id + ".call.cns")


def csvstring(text):
    """Parse a comma-separated string of floats for `-t/--thresholds`."""
    return tuple(map(float, text.split(",")))


def purity_value(text: str) -> float:
    """Argparse type: tumor purity/cellularity, must be in (0, 1]."""
    value = float(text)
    if not 0.0 < value <= 1.0:
        raise argparse.ArgumentTypeError(f"purity must be in (0, 1], got {value}")
    return value


def ploidy_value(text: str) -> float:
    """Argparse type: sample ploidy, must be >= 1."""
    value = float(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"ploidy must be >= 1, got {value}")
    return value


def add_sample_sex(P: argparse._ActionsContainer) -> None:
    """Register `-x/--sample-sex` (alias `-g/--gender`) argument."""
    P.add_argument(
        "-x",
        "--sample-sex",
        "-g",
        "--gender",
        dest="sample_sex",
        choices=("m", "y", "male", "Male", "f", "x", "female", "Female"),
        help="""Specify the sample's chromosomal sex as male or female. (Otherwise
                guessed from X and Y coverage).""",
    )


def add_snp_vcf_args(
    P: argparse._ActionsContainer, *, short_min_depth: bool = False
) -> None:
    """Add --normal-id, --min-variant-depth, and --zygosity-freq arguments."""
    P.add_argument(
        "-n",
        "--normal-id",
        help="Corresponding normal sample ID in the input VCF.",
    )

    min_depth_flags = (
        ["-m", "--min-variant-depth"] if short_min_depth else ["--min-variant-depth"]
    )
    P.add_argument(
        *min_depth_flags,
        type=int,
        default=20,
        help="""Minimum read depth for a SNV to be used in the b-allele frequency calculation. [Default: %(default)s]""",
    )
    P.add_argument(
        "-z",
        "--zygosity-freq",
        metavar="ALT_FREQ",
        nargs="?",
        type=float,
        const=0.25,
        help="""Ignore VCF's genotypes (GT field) and instead infer zygosity from allele frequencies. [Default if used without a number: %(const)s]""",
    )


def add_diploid_parx_genome(P: argparse._ActionsContainer) -> None:
    """Register `--diploid-parx-genome` flag to treat chrX PAR1/PAR2 as autosomal."""
    P.add_argument(
        "--diploid-parx-genome",
        type=str,
        help="Considers the given human genome's PAR of chromosome X as autosomal. Example: 'grch38'",
    )


def add_haploid_x_reference(P: argparse._ActionsContainer) -> None:
    """Register `-y/--male-reference/--haploid-x-reference` flag."""
    P.add_argument(
        "-y",
        "--male-reference",
        "--haploid-x-reference",
        action="store_true",
        help="""Assume inputs were normalized to a male reference (i.e. female samples
                will have +1 log-CNR of chrX; otherwise male samples would have -1
                chrX).""",
    )


P_call = argparse.ArgumentParser(
    description="CNVkit, a command-line toolkit for copy number analysis.",
)

P_call.add_argument("filename", help="Copy ratios (.cnr or .cns).")
P_call.add_argument(
    "--center",
    nargs="?",
    const="median",
    choices=("mean", "median", "mode", "biweight", "linear_mean"),
    help="""Re-center the log2 ratio values using this estimator of the center or
            average value. ('median' if no argument given.)""",
)
P_call.add_argument(
    "--center-at",
    type=float,
    help="""Subtract a constant number from all log2 ratios. For "manual" re-centering,
            in case the --center option gives unsatisfactory results.""",
)
P_call.add_argument(
    "--filter",
    action="append",
    default=[],
    dest="filters",
    choices=(
        "ampdel",
        "cn",
        "ci",
        "sem",
    ),
    help="""Merge segments flagged by the specified filter(s) with the adjacent
            segment(s).""",
)
P_call.add_argument(
    "-m",
    "--method",
    choices=("threshold", "clonal", "none"),
    default="threshold",
    help="""Calling method. [Default: %(default)s]""",
)
P_call.add_argument(
    "-t",
    "--thresholds",
    type=csvstring,
    default="-1.1,-0.25,0.2,0.7",
    help="""Hard thresholds for calling each integer copy number, separated by commas.
            Use the '=' sign on the command line, e.g.: -t=-1,0,1
            [Default: %(default)s]""",
)
P_call.add_argument(
    "--ploidy",
    type=ploidy_value,
    default=None,
    help="Ploidy of the sample cells. [Default: 2, or value from --purity-file]",
)
P_call.add_argument(
    "--purity",
    type=purity_value,
    help="Estimated tumor cell fraction, a.k.a. purity or cellularity.",
)
P_call.add_argument(
    "--purity-file",
    metavar="CSV",
    help="""Estimator output CSV (fast estimator or PureCN format) supplying
            Purity, Ploidy, and optional Sex when not explicitly overridden on CLI.""",
)
P_call.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop very-low-coverage bins before centering to avoid bias in
            poor-quality tumor samples.""",
)
P_call.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output table file name (CNR-like table of segments, .cns).",
)

P_call_vcf = P_call.add_argument_group(
    "To additionally process SNP b-allele frequencies for allelic copy number"
)
P_call_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="FILENAME",
    help="""VCF file name containing variants for calculation of b-allele
            frequencies.""",
)
P_call_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Name of the sample in the VCF (-v/--vcf) to use for b-allele
            frequency extraction.""",
)

add_sample_sex(P_call)
add_haploid_x_reference(P_call)
add_snp_vcf_args(P_call_vcf)
add_diploid_parx_genome(P_call)
P_call.set_defaults(func=_cmd_call)

if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    args = P_call.parse_args()
    _cmd_call(args)
