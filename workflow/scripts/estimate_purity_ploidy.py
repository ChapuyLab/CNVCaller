#!/usr/bin/env python3
"""Fast Purity & Ploidy Estimator for CNVkit + PSCBS Segments (WES & WGS).

Replaces slow PureCN runs with a sub-second joint probabilistic estimator combining:
  1. Unbiased symmetric Beta-Binomial BAF MLE per autosomal segment from `germline.vcf`
     (calibrating sample-specific FFPE reference-allele mapping bias and overdispersion).
  2. Vectorized 2D `(purity, ploidy)` forward-space grid fit over autosomal `.cns`
     segments using robust Student-t LogR loss, exact Beta-Binomial BAF profile
     likelihood, self-consistent mean ploidy, negative-copy & homdel penalties,
     basin-diverse local optima extraction (diploid, triploid, WGD), and a WGD
     parsimony prior.
  3. Somatic SNV clonal VAF mixture model (3-component Beta-Binomial: fixed germline
     at sample `mu_ref` + free clonal somatic at `mu_S` + low-VAF tail, with an FFPE
     non-C>T/G>A consistency guard) used both as a silent-genome fallback and as a
     physics-based multiplicity tie-breaker (`v_u = p*u / (p*C0 + 2*(1-p))`, cleanly
     separating diploid `p/2` from pre-WGD `p/(1+p)`).

Outputs:
  - `<out_prefix>.csv`: PureCN-compatible 1-row summary (`Sampleid,Purity,Ploidy,Sex,FitMethod,...`)
  - `<out_prefix>_solutions.tsv`: Top ranked candidate solutions with per-component scores
  - Optional 2D `(ploidy, purity)` grid-search heatmap + top-match dot plot when `--grid-plot` is passed
  - Optional timing breakdown JSON when `--profile` is passed.
"""

from __future__ import annotations

import argparse
import bisect
import csv
import gzip
import json
import math
import time
from collections import defaultdict
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy.special import betaln, gammaln

AUTOSOMES = {str(i) for i in range(1, 23)}
BAF_GRID = np.linspace(0.50, 0.99, 50)  # 0.01 step for exact unfolded BB BAF profile


# -----------------------------------------------------------------------------
# Helpers
# -----------------------------------------------------------------------------

def _norm_chrom(chrom: str) -> str:
    c = str(chrom).strip()
    if len(c) >= 3 and (c[:3] == "chr" or c[:3] == "CHR" or c[:3].lower() == "chr"):
        c = c[3:]
    cu = c.upper()
    if cu == "23":
        return "X"
    if cu == "24":
        return "Y"
    return cu


def _smart_open(path: str | Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path, "rt")


def _betabinom_logpmf(k: np.ndarray, n: np.ndarray, p: np.ndarray, m_conc: float) -> np.ndarray:
    """Vectorized Beta-Binomial log PMF for alt counts `k`, depth `n`, mean `p`, conc `m_conc`."""
    p_c = np.clip(p, 1e-4, 1.0 - 1e-4)
    a = p_c * m_conc
    b = (1.0 - p_c) * m_conc
    log_comb = gammaln(n + 1.0) - gammaln(k + 1.0) - gammaln(n - k + 1.0)
    return log_comb + betaln(k + a, (n - k) + b) - betaln(a, b)


def _parse_ad_af_fast(
    fmt_str: str,
    sample_str: str,
    ref: str,
    alt: str,
    fmt_cache: dict[str, tuple[int, int, int]],
) -> tuple[int | None, int | None, float | None]:
    """Fast cached parser for `(dp, alt_cnt, af)` from a VCF sample column."""
    cached = fmt_cache.get(fmt_str)
    if cached is None:
        parts = fmt_str.split(":")
        ad_i = parts.index("AD") if "AD" in parts else -1
        af_i = parts.index("AF") if "AF" in parts else -1
        dp_i = parts.index("DP") if "DP" in parts else -1
        cached = (ad_i, af_i, dp_i)
        fmt_cache[fmt_str] = cached

    ad_i, af_i, dp_i = cached
    vals = sample_str.split(":")
    n_vals = len(vals)

    dp = alt_cnt = None
    if ad_i >= 0 and ad_i < n_vals:
        ad = vals[ad_i]
        if ad and ad != ".":
            comma = ad.find(",")
            if comma > 0:
                second = ad.find(",", comma + 1)
                s_ref = ad[:comma]
                s_alt = ad[comma + 1 : second] if second > 0 else ad[comma + 1 :]
                if s_ref != "." and s_alt != ".":
                    try:
                        ref_cnt = int(s_ref)
                        alt_cnt = int(s_alt)
                        dp = ref_cnt + alt_cnt
                    except ValueError:
                        return None, None, None

    if dp is None and len(ref) == 1 and len(alt) == 1:
        # Strelka tier-1 AU/CU/GU/TU fallback
        fparts = fmt_str.split(":")
        rk, ak = ref.upper() + "U", alt.upper() + "U"
        if rk in fparts and ak in fparts:
            ri, ai = fparts.index(rk), fparts.index(ak)
            if ri < n_vals and ai < n_vals:
                try:
                    ref_cnt = int(vals[ri].split(",", 1)[0])
                    alt_cnt = int(vals[ai].split(",", 1)[0])
                    dp = ref_cnt + alt_cnt
                except ValueError:
                    return None, None, None

    if dp and dp > 0 and alt_cnt is not None:
        return dp, alt_cnt, alt_cnt / float(dp)

    af = None
    if af_i >= 0 and af_i < n_vals:
        af_s = vals[af_i]
        if af_s and af_s != "." and "," not in af_s:
            try:
                af = float(af_s)
            except ValueError:
                af = None
    if dp is None and dp_i >= 0 and dp_i < n_vals:
        dp_s = vals[dp_i]
        if dp_s and dp_s != ".":
            try:
                dp = int(dp_s)
                if af is not None:
                    alt_cnt = int(round(dp * af))
            except ValueError:
                return None, None, None

    if dp is None or alt_cnt is None or af is None or dp <= 0:
        return None, None, None
    return dp, alt_cnt, af


def _parse_info_kv(info_str: str) -> tuple[dict[str, str], set[str]]:
    kv: dict[str, str] = {}
    flags: set[str] = set()
    for tok in info_str.split(";"):
        eq = tok.find("=")
        if eq > 0:
            kv[tok[:eq]] = tok[eq + 1 :]
        elif tok:
            flags.add(tok)
    return kv, flags


# -----------------------------------------------------------------------------
# Stage 1: Load CNS Segments & Sex Inference
# -----------------------------------------------------------------------------

def load_cns_segments(cns_path: str | Path) -> tuple[pd.DataFrame, str]:
    """Load autosomal segments from a CNVkit `.cns` file and infer sample sex."""
    df = pd.read_csv(cns_path, sep="\t")
    cmap = {c.strip().lower(): c for c in df.columns}
    col_chr = cmap.get("chromosome") or cmap.get("chrom") or cmap.get("chr")
    col_st = cmap.get("start") or cmap.get("start.bp")
    col_en = cmap.get("end") or cmap.get("end.bp")
    col_l2 = cmap.get("log2")
    col_dp = cmap.get("depth")
    col_pr = cmap.get("probes") or cmap.get("n_probes")
    col_wt = cmap.get("weight")
    col_baf = cmap.get("baf")

    if not col_chr or not col_st or not col_en or not col_l2:
        raise ValueError(f"CNS file '{cns_path}' missing required columns.")

    out = pd.DataFrame(
        {
            "chrom": df[col_chr].map(_norm_chrom),
            "start": pd.to_numeric(df[col_st], errors="coerce"),
            "end": pd.to_numeric(df[col_en], errors="coerce"),
            "log2": pd.to_numeric(df[col_l2], errors="coerce"),
            "depth": pd.to_numeric(df[col_dp], errors="coerce") if col_dp else np.nan,
            "probes": pd.to_numeric(df[col_pr], errors="coerce") if col_pr else np.nan,
            "weight": pd.to_numeric(df[col_wt], errors="coerce") if col_wt else np.nan,
            "cns_baf": pd.to_numeric(df[col_baf], errors="coerce") if col_baf else np.nan,
        }
    )
    out = out.dropna(subset=["start", "end", "log2"]).copy()
    out["start"] = out["start"].astype(np.int64)
    out["end"] = out["end"].astype(np.int64)
    out["length"] = np.maximum(1, out["end"] - out["start"])

    sex, sex_metrics = _infer_sex_with_metrics(out)
    auto = out[out["chrom"].isin(AUTOSOMES)].copy()
    auto = auto.sort_values(["chrom", "start"]).reset_index(drop=True)
    auto.attrs["sex_metrics"] = sex_metrics
    return auto, sex


def _infer_sex(df: pd.DataFrame) -> str:
    """Fast weighted-median sex inference from CNS depth/log2/non-PAR chrX BAF (synced with common.smk)."""
    return _infer_sex_with_metrics(df)[0]


def _infer_sex_with_metrics(df: pd.DataFrame) -> tuple[str, dict[str, float | None]]:
    """Infer sample sex from CNS depth/log2/BAF and return key chrX/chrY depth ratios."""
    def wmed(sub: pd.DataFrame, col: str, use_length: bool = False) -> float | None:
        v = sub[col].to_numpy(dtype=float)
        w = (
            sub["length"].to_numpy(dtype=float)
            if use_length
            else sub["probes"].fillna(sub["length"]).to_numpy(dtype=float)
        )
        m = np.isfinite(v) & np.isfinite(w) & (w > 0)
        if not m.any():
            return None
        v, w = v[m], w[m]
        o = np.argsort(v)
        v, w = v[o], w[o]
        idx = int(np.searchsorted(np.cumsum(w), 0.5 * w.sum()))
        return float(v[min(idx, len(v) - 1)])

    auto = df[df["chrom"].isin(AUTOSOMES)]
    cx = df[df["chrom"] == "X"]
    cy = df[df["chrom"] == "Y"]
    ad, xd, yd = wmed(auto, "depth"), wmed(cx, "depth"), wmed(cy, "depth")
    al, xl, yl = wmed(auto, "log2"), wmed(cx, "log2"), wmed(cy, "log2")
    xr = (xd / ad) if (ad and ad > 0 and xd is not None) else None
    yr = (yd / ad) if (ad and ad > 0 and yd is not None) else None
    yx = (yd / xd) if (xd and xd > 0 and yd is not None) else None
    xl_rel = (xl - al) if (al is not None and xl is not None) else None
    yl_rel = (yl - al) if (al is not None and yl is not None) else None

    # Unique MSY (6.5-56.8 Mb) length-weighted chrY/auto avoids FFPE XTR cross-mapping
    ad_len = wmed(auto, "depth", use_length=True)
    cy_msy = cy[(cy["start"] >= 6_500_000) & (cy["end"] <= 56_800_000)]
    yd_msy_len = wmed(cy_msy if len(cy_msy) else cy, "depth", use_length=True)
    yr_msy_len = (
        (yd_msy_len / ad_len)
        if (ad_len and ad_len > 0 and yd_msy_len is not None)
        else yr
    )
    metrics: dict[str, float | None] = {
        "yr": yr,
        "yr_msy_len": yr_msy_len,
        "xr": xr,
        "yx": yx,
    }

    x_het = None
    if len(cx) and "cns_baf" in cx.columns:
        nonpar = cx[(cx["start"] > 3_000_000) & (cx["end"] < 154_000_000)]
        baf_v = nonpar["cns_baf"].to_numpy(dtype=float)
        w_v = nonpar["probes"].fillna(nonpar["length"]).to_numpy(dtype=float)
        ok = np.isfinite(baf_v) & (baf_v >= 0.0) & (baf_v <= 1.0) & np.isfinite(w_v) & (w_v > 0)
        if ok.any():
            het = ok & (baf_v >= 0.25) & (baf_v <= 0.75)
            x_het = float(np.sum(w_v[het]) / np.sum(w_v[ok]))

    if yr is not None:
        if yr >= 0.10 and (yx is None or yx >= 0.14):
            return "M", metrics
        if (
            xr is not None
            and xl_rel is not None
            and (
                (xr < 0.65 and xl_rel <= -0.60 and yr >= 0.04)
                or (xr < 0.60 and xl_rel <= -0.80)
            )
        ):
            return "M", metrics
        return "F", metrics
    if xr is not None:
        return ("M" if (xr < 0.72 and (x_het is None or x_het < 0.2)) else "F"), metrics
    if yl_rel is not None and yl_rel >= -1.0 and (x_het is None or x_het < 0.2):
        return "M", metrics
    if xl_rel is not None and xl_rel <= -0.5 and (x_het is None or x_het < 0.2):
        return "M", metrics
    return "F", metrics


def _refine_sex_with_germline_vcf(
    sex: str,
    sex_metrics: dict[str, float | None],
    baf_info: dict[str, Any],
    n_auto_germline: int,
) -> str:
    """Rescue Loss-of-Y (LOY) males misclassified as 'F' by CNS depth alone.

    A male tumor with somatic LOY plus chrX gain/WGD can pull CNS chrY/auto below
    depth thresholds and chrX/auto into the female range, while remaining strictly
    hemizygous on non-PAR chrX. Requires four orthogonal checks before F -> M:
      1. Informative germline VCF with >=500 autosomal sites and >=1 chrX site
         (prevents false flips if chrX was stripped from the VCF).
      2. Hemizygous non-PAR chrX (<10 hetSNPs at DP>=15, 0.10<=AF<=0.90),
         mutually exclusive with cnvkit_call.py diploid-X female clamping tiers.
      3. Residual probe-weighted chrY/auto >= 0.035 AND unique MSY (6.5-56.8 Mb)
         length-weighted chrY/auto >= 0.015 (blocks FFPE PAR/XTR bleed-through
         and high-purity females with somatic whole-chrX LOH).
      4. Never flips M -> F (preserves XXY / contaminated males).
    """
    if sex != "F" or n_auto_germline < 500:
        return sex
    if int(baf_info.get("x_any_sites", 0)) < 1:
        return sex
    yr = sex_metrics.get("yr")
    yr_msy = sex_metrics.get("yr_msy_len")
    if yr is None or yr < 0.035:
        return sex
    if yr_msy is not None and yr_msy < 0.015:
        return sex
    if int(baf_info.get("x_nonpar_het", 0)) < 10:
        return "M"
    return sex


# -----------------------------------------------------------------------------
# Stage 2: Germline hetSNP Parsing + Unbiased Symmetric Beta-Binomial BAF MLE
# -----------------------------------------------------------------------------

def load_germline_snps_and_baf_profiles(
    auto_df: pd.DataFrame,
    germline_vcf: str | Path | None,
    rg_tumor: str | None,
    max_snps_per_seg: int = 300,
) -> tuple[dict[str, Any], set[tuple[str, int]]]:
    """Compute unbiased Beta-Binomial BAF profiles per segment + calibrate FFPE bias/dispersion."""
    n_segs = len(auto_df)
    baf_mle = np.full(n_segs, np.nan, dtype=float)
    baf_lrt = np.zeros(n_segs, dtype=float)
    n_snps = np.zeros(n_segs, dtype=int)
    ll_curves = np.zeros((n_segs, len(BAF_GRID)), dtype=float)
    germline_sites: set[tuple[str, int]] = set()

    mu_ref = 0.49
    m_conc = 80.0
    recenter_bias_b = 1.0

    if not germline_vcf or not Path(germline_vcf).exists():
        if "cns_baf" in auto_df and auto_df["cns_baf"].notna().any():
            raw_b = auto_df["cns_baf"].to_numpy(dtype=float)
            folded = 0.5 + np.abs(raw_b - 0.5)
            valid = np.isfinite(folded) & (folded >= 0.5) & (folded <= 1.0)
            baf_mle[valid] = folded[valid]
            n_snps[valid] = 20
            for idx in np.where(valid)[0]:
                ll_curves[idx] = -0.5 * ((BAF_GRID - baf_mle[idx]) / 0.03) ** 2
                baf_lrt[idx] = 2.0 * 20.0 * (0.5 * ((baf_mle[idx] - 0.5) / 0.03) ** 2)
        return {
            "baf_mle": baf_mle,
            "baf_lrt": baf_lrt,
            "n_snps": n_snps,
            "ll_curves": ll_curves,
            "mu_ref": mu_ref,
            "m_conc": m_conc,
            "recenter_bias_b": recenter_bias_b,
            "x_any_sites": 0,
            "x_nonpar_het": 0,
            "x_nonpar_lo": 0,
            "x_nonpar_hi": 0,
        }, germline_sites

    chrom_snps: dict[str, list[tuple[int, int, int]]] = {}
    fmt_cache: dict[str, tuple[int, int, int]] = {}
    tumor_idx = None
    x_any_sites = 0
    x_nonpar_het = 0
    x_nonpar_lo = 0
    x_nonpar_hi = 0

    with _smart_open(germline_vcf) as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == "#":
                if line.startswith("##CNVKIT_BAF_RECENTER="):
                    for tok in line.split("=", 1)[1].strip().split(";"):
                        if tok.startswith("bias_b="):
                            try:
                                _b = float(tok.split("=", 1)[1])
                                if np.isfinite(_b):
                                    recenter_bias_b = float(np.clip(_b, 0.65, 1.35))
                            except ValueError:
                                pass
                elif line.startswith("#CHROM"):
                    hdr = line.strip().split("\t")
                    if rg_tumor and rg_tumor in hdr:
                        tumor_idx = hdr.index(rg_tumor)
                    elif len(hdr) > 9:
                        tumor_idx = 9
                continue
            if tumor_idx is None:
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) <= tumor_idx:
                continue
            ch = _norm_chrom(cols[0])
            if ch == "X":
                x_any_sites += 1
                pos = int(cols[1])
                if 3_000_000 < pos < 154_000_000:
                    dp, _alt_c, af = _parse_ad_af_fast(cols[8], cols[tumor_idx], cols[3], cols[4], fmt_cache)
                    if dp is not None and dp >= 15 and af is not None and 0.10 <= af <= 0.90:
                        x_nonpar_het += 1
                        if af < 0.50:
                            x_nonpar_lo += 1
                        elif af > 0.50:
                            x_nonpar_hi += 1
                continue
            if ch not in AUTOSOMES:
                continue
            pos = int(cols[1])
            germline_sites.add((ch, pos))
            dp, alt_c, _af = _parse_ad_af_fast(cols[8], cols[tumor_idx], cols[3], cols[4], fmt_cache)
            if dp is None or dp < 10:
                continue
            chrom_snps.setdefault(ch, []).append((pos, alt_c, dp))

    seg_snps: list[tuple[np.ndarray, np.ndarray] | None] = [None] * n_segs
    neutral_afs = []
    neutral_dp = []

    l2_all = auto_df["log2"].to_numpy(dtype=float)
    l2_med = float(np.median(l2_all)) if len(l2_all) else 0.0

    for ch, grp in auto_df.groupby("chrom", sort=False):
        s_list = chrom_snps.get(ch)
        if not s_list:
            continue
        arr = np.asarray(s_list, dtype=np.int64)
        positions = arr[:, 0]
        alts = arr[:, 1]
        dps = arr[:, 2]

        seg_starts = grp["start"].to_numpy(dtype=np.int64)
        seg_ends = grp["end"].to_numpy(dtype=np.int64)
        seg_global_idx = grp.index.to_numpy()

        idx = np.searchsorted(seg_starts, positions, side="right") - 1
        valid = (idx >= 0) & (idx < len(seg_starts))
        safe = np.where(valid, idx, 0)
        in_seg = valid & (positions <= seg_ends[safe])

        mapped_seg = seg_global_idx[idx[in_seg]]
        m_alts = alts[in_seg]
        m_dps = dps[in_seg]
        if len(mapped_seg) == 0:
            continue

        order = np.argsort(mapped_seg, kind="mergesort")
        mapped_seg = mapped_seg[order]
        m_alts = m_alts[order]
        m_dps = m_dps[order]
        uniq_segs, split_pts = np.unique(mapped_seg, return_index=True)
        alt_chunks = np.split(m_alts, split_pts[1:])
        dp_chunks = np.split(m_dps, split_pts[1:])

        for g_idx, a_ch, d_ch in zip(uniq_segs, alt_chunks, dp_chunks):
            n_snps[g_idx] = len(a_ch)
            if abs(l2_all[g_idx] - l2_med) < 0.12 and len(a_ch) >= 10:
                af_ch = a_ch / d_ch.astype(float)
                mid = (af_ch > 0.25) & (af_ch < 0.75)
                if mid.sum() >= 5 and float(np.median(np.abs(af_ch[mid] - 0.5))) < 0.08:
                    neutral_afs.append(af_ch[mid])
                    neutral_dp.append(d_ch[mid])
            if len(a_ch) > max_snps_per_seg:
                stride_idx = np.linspace(0, len(a_ch) - 1, max_snps_per_seg, dtype=int)
                a_ch = a_ch[stride_idx]
                d_ch = d_ch[stride_idx]
            seg_snps[g_idx] = (a_ch.astype(float), d_ch.astype(float))

    # Calibrate sample reference mapping bias (`mu_ref`) and Beta-Binomial concentration (`m_conc`)
    if neutral_afs:
        all_naf = np.concatenate(neutral_afs)
        all_ndp = np.concatenate(neutral_dp).astype(float)
        if len(all_naf) >= 30:
            mu_ref = float(np.clip(np.median(all_naf), 0.45, 0.51))
            emp_var = float(np.var(all_naf))
            bin_var = float(np.mean(mu_ref * (1.0 - mu_ref) / np.maximum(all_ndp, 1.0)))
            excess = max(0.0, emp_var - bin_var)
            rho = excess / max(mu_ref * (1.0 - mu_ref), 1e-6)
            m_conc = float(np.clip((1.0 - rho) / rho, 15.0, 200.0)) if rho > 1e-4 else 200.0

    # Batch all segment SNPs into one vectorized Beta-Binomial evaluation across BAF_GRID
    shift = mu_ref - 0.5
    q_hi = np.clip(BAF_GRID + shift, 0.005, 0.995)[None, :]
    q_lo = np.clip((1.0 - BAF_GRID) + shift, 0.005, 0.995)[None, :]

    all_k_list = []
    all_n_list = []
    seg_slices: list[tuple[int, int, int]] = []
    cursor = 0
    for i in range(n_segs):
        entry = seg_snps[i]
        if entry is None or len(entry[0]) == 0:
            continue
        cnt = len(entry[0])
        all_k_list.append(entry[0])
        all_n_list.append(entry[1])
        seg_slices.append((i, cursor, cursor + cnt))
        cursor += cnt

    if all_k_list:
        k_all = np.concatenate(all_k_list)[:, None]
        n_all = np.concatenate(all_n_list)[:, None]
        # Compute log-Beta-Binomial without repeating log_comb across BAF_GRID columns
        log_comb = gammaln(n_all + 1.0) - gammaln(k_all + 1.0) - gammaln(n_all - k_all + 1.0)
        a_hi, b_hi = q_hi * m_conc, (1.0 - q_hi) * m_conc
        a_lo, b_lo = q_lo * m_conc, (1.0 - q_lo) * m_conc
        lp_hi = log_comb + betaln(k_all + a_hi, (n_all - k_all) + b_hi) - betaln(a_hi, b_hi)
        lp_lo = log_comb + betaln(k_all + a_lo, (n_all - k_all) + b_lo) - betaln(a_lo, b_lo)
        mx = np.maximum(lp_hi, lp_lo)
        log_mix_all = mx + np.log(0.5 * np.exp(lp_hi - mx) + 0.5 * np.exp(lp_lo - mx))

        for seg_i, s0, s1 in seg_slices:
            mean_ll = np.mean(log_mix_all[s0:s1], axis=0)
            ll_curves[seg_i] = mean_ll
            best_j = int(np.argmax(mean_ll))
            baf_mle[seg_i] = float(BAF_GRID[best_j])
            baf_lrt[seg_i] = float(2.0 * n_snps[seg_i] * max(0.0, mean_ll[best_j] - mean_ll[0]))

    return {
        "baf_mle": baf_mle,
        "baf_lrt": baf_lrt,
        "n_snps": n_snps,
        "ll_curves": ll_curves,
        "mu_ref": mu_ref,
        "m_conc": m_conc,
        "recenter_bias_b": recenter_bias_b,
        "x_any_sites": x_any_sites,
        "x_nonpar_het": x_nonpar_het,
        "x_nonpar_lo": x_nonpar_lo,
        "x_nonpar_hi": x_nonpar_hi,
    }, germline_sites


# -----------------------------------------------------------------------------
# Stage 3: Vectorized 2D (Purity, Ploidy) Grid Search + Basin-Diverse Refinement
# -----------------------------------------------------------------------------

def _eval_grid_batch(
    p_vec: np.ndarray,
    psi_vec: np.ndarray,
    log2_norm: np.ndarray,
    r_norm: np.ndarray,
    w_seg: np.ndarray,
    baf_mle: np.ndarray,
    has_baf: np.ndarray,
    baf_rel_w: np.ndarray,
    ll_curves: np.ndarray,
    ll_max: np.ndarray,
    sigma_logr: float,
    logr_offset: float = 0.0,
) -> tuple[np.ndarray, dict[str, np.ndarray]]:
    """Evaluate vectorized forward-space CN+BAF objective across `G` candidate `(p, psi)` points."""
    G = len(p_vec)
    S = len(r_norm)
    p = p_vec[:, None]
    psi = psi_vec[:, None]
    D = p * psi + 2.0 * (1.0 - p)

    scale = 2.0 ** (-logr_offset)
    r_eff = (r_norm * scale)[None, :]
    l2_eff = (log2_norm - logr_offset)[None, :]

    c_hat = (D * r_eff - 2.0 * (1.0 - p)) / p
    b_obs = np.where(has_baf, baf_mle, 0.5)[None, :]
    m_maj_hat = (b_obs * D * r_eff - (1.0 - p)) / p
    m_min_hat = c_hat - m_maj_hat

    neg_c = np.maximum(0.0, -0.35 - c_hat)
    neg_m = np.where(has_baf[None, :], np.maximum(0.0, -0.35 - m_min_hat), 0.0)
    neg_pen = np.sum(w_seg[None, :] * (neg_c ** 2 + 1.5 * neg_m ** 2), axis=1)

    m_maj_fl = np.maximum(0.0, np.floor(np.clip(m_maj_hat, 0.0, 14.0)))
    m_min_fl = np.maximum(0.0, np.floor(np.clip(m_min_hat, 0.0, 14.0)))
    c_rnd = np.maximum(0.0, np.round(np.clip(c_hat, 0.0, 18.0)))

    best_seg_cost = np.full((G, S), np.inf, dtype=float)
    best_C = np.zeros((G, S), dtype=float)
    best_M = np.zeros((G, S), dtype=float)
    best_m = np.zeros((G, S), dtype=float)

    nu = 4.0
    inv_sig2 = 1.0 / (sigma_logr ** 2)
    baf_cap = 3.5
    baf_step = BAF_GRID[1] - BAF_GRID[0]
    n_bgrid = len(BAF_GRID)
    seg_idx_row = np.arange(S)[None, :]

    for dm_maj in (0.0, 1.0):
        for dm_min in (0.0, 1.0):
            M_cand = np.maximum(m_maj_fl + dm_maj, m_min_fl + dm_min)
            m_cand = m_min_fl + dm_min
            C_cand = np.where(has_baf[None, :], M_cand + m_cand, c_rnd)
            M_eff = np.where(has_baf[None, :], M_cand, np.ceil(C_cand / 2.0))
            m_eff = C_cand - M_eff

            denom_dna = p * C_cand + 2.0 * (1.0 - p)
            r_pred = np.maximum(denom_dna / D, 1e-4)
            err_l2 = l2_eff - np.log2(r_pred)
            logr_loss = 0.5 * (nu + 1.0) * np.log1p((err_l2 ** 2) * inv_sig2 / nu)

            b_pred = np.where(
                C_cand > 0.0,
                (p * M_eff + (1.0 - p)) / np.maximum(denom_dna, 1e-6),
                0.5,
            )
            b_pred = np.clip(b_pred, 0.50, 0.99)
            pos_f = (b_pred - 0.50) / baf_step
            j0 = np.clip(np.floor(pos_f).astype(int), 0, n_bgrid - 2)
            frac = pos_f - j0
            ll_pred = (1.0 - frac) * ll_curves[seg_idx_row, j0] + frac * ll_curves[seg_idx_row, j0 + 1]
            dnll_baf = np.maximum(0.0, ll_max[None, :] - ll_pred)
            baf_loss = np.where(
                has_baf[None, :],
                np.minimum(baf_cap, 18.0 * baf_rel_w[None, :] * dnll_baf),
                0.0,
            )

            high_cn_pen = np.where(C_cand >= 8.0, 0.14 * (C_cand - 7.0), 0.0)
            seg_cost = logr_loss + baf_loss + high_cn_pen

            better = seg_cost < best_seg_cost
            best_seg_cost = np.where(better, seg_cost, best_seg_cost)
            best_C = np.where(better, C_cand, best_C)
            best_M = np.where(better, M_eff, best_M)
            best_m = np.where(better, m_eff, best_m)

    data_loss = np.sum(w_seg[None, :] * best_seg_cost, axis=1)

    # Self-consistency between grid ploidy `psi` and genome-mean rounded CN
    mean_cn = np.sum(w_seg[None, :] * best_C, axis=1)
    ploidy_consistency = 2.0 * (mean_cn - psi_vec) ** 2

    # Homozygous deletion fraction cap (>2% genome at CN=0 is rare)
    homdel_frac = np.sum(w_seg[None, :] * (best_C == 0.0), axis=1)
    homdel_pen = (
        45.0 * np.maximum(0.0, homdel_frac - 0.02) ** 2
        + 8.0 * np.maximum(0.0, homdel_frac - 0.02)
        + 2.5 * np.maximum(0.0, homdel_frac - 0.01)
    )

    # WGD / High-ploidy parsimony prior (calibrated to separate true WGD & 5n-6n polyploids
    # from noisy FFPE diploid): higher ploidy packs more integer levels per unit LogR; require
    # strong data support AND genuine major>=2 (WGD) / major>=3 (5n-6n) + odd-state evidence.
    wgd_major2_frac = np.sum(w_seg[None, :] * (best_M >= 2.0), axis=1)
    hex_major3_frac = np.sum(w_seg[None, :] * (best_M >= 3.0), axis=1)
    odd_state_frac = np.sum(w_seg[None, :] * ((best_C == 3.0) | (best_C == 5.0)), axis=1)

    high_ploidy_prior = (
        0.26 * np.maximum(0.0, psi_vec - 2.35) ** 1.35
        + 0.55 * np.maximum(0.0, psi_vec - 4.05) ** 1.50
    )
    weak_wgd_pen = np.where(
        psi_vec >= 2.75,
        0.25 * np.maximum(0.0, 0.45 - wgd_major2_frac)
        + 0.14 * np.maximum(0.0, 0.08 - odd_state_frac),
        0.0,
    )
    weak_hex_pen = np.where(
        psi_vec >= 4.65,
        0.35 * np.maximum(0.0, 0.40 - hex_major3_frac),
        0.0,
    )
    low_ploidy_prior = 0.35 * np.maximum(0.0, 1.75 - psi_vec) ** 1.5

    # Noise-aware low-purity grid-packing prior: at low purity, adjacent integer CN levels
    # pack closely in log2R (`step_l2 = (1/ln2) * p / (p*psi + 2*(1-p))`), allowing noisy
    # segments to snap onto spurious non-mode CN states (CN != round(psi)). Weighting by
    # `cn_non_mode_frac` leaves flat/silent genomes untouched (preventing tumor-only drift
    # toward p=1.0), and capping `psi_eff <= 2.40` avoids double-penalizing true WGD fits.
    c_mode = np.maximum(1.0, np.round(psi_vec))[:, None]
    cn_non_mode_frac = np.sum(w_seg[None, :] * (best_C != c_mode), axis=1)
    psi_eff_pack = np.minimum(psi_vec, 2.40)
    step_l2 = (p_vec / np.maximum(p_vec * psi_eff_pack + 2.0 * (1.0 - p_vec), 1e-4)) / math.log(2.0)
    pack_ratio = float(sigma_logr) / np.maximum(step_l2, 1e-4)
    pack_taper = np.clip((0.38 - p_vec) / 0.10, 0.0, 1.0)
    low_purity_packing_prior = (
        2.2 * cn_non_mode_frac * pack_taper * np.maximum(0.0, pack_ratio - 0.25) ** 1.5
    )

    total_loss = (
        data_loss
        + ploidy_consistency
        + 6.0 * neg_pen
        + homdel_pen
        + high_ploidy_prior
        + weak_wgd_pen
        + weak_hex_pen
        + low_ploidy_prior
        + low_purity_packing_prior
    )
    details = {
        "data_loss": data_loss,
        "mean_cn": mean_cn,
        "homdel_frac": homdel_frac,
        "wgd_major2_frac": wgd_major2_frac,
        "neg_pen": neg_pen,
        "best_C": best_C,
        "best_M": best_M,
        "best_m": best_m,
    }
    return total_loss, details


def run_2d_grid_search(
    auto_df: pd.DataFrame,
    baf_info: dict[str, Any],
    min_ploidy: float = 1.60,
    max_ploidy: float = 6.00,
    min_purity: float = 0.14,
    max_purity: float = 1.00,
) -> dict[str, Any]:
    """Run fast coarse 2D grid + basin-diverse continuous local refinement."""
    len_arr = auto_df["length"].to_numpy(dtype=float)
    probes_arr = auto_df["probes"].fillna(0).to_numpy(dtype=float)
    keep = (len_arr >= 500_000.0) | (probes_arr >= 10.0)
    if keep.sum() < 5:
        keep = np.ones(len(auto_df), dtype=bool)

    idx_keep = np.where(keep)[0]
    sub = auto_df.iloc[idx_keep].reset_index(drop=True)
    l2_raw = sub["log2"].to_numpy(dtype=float)
    w_raw = np.minimum(sub["length"].to_numpy(dtype=float), 80e6)
    w_seg = w_raw / np.sum(w_raw)

    non_ext = np.abs(l2_raw) < 2.0
    if non_ext.sum() >= 3:
        r_mean = float(np.sum(w_seg[non_ext] * np.exp2(l2_raw[non_ext])) / np.sum(w_seg[non_ext]))
    else:
        r_mean = float(np.sum(w_seg * np.exp2(np.clip(l2_raw, -3.0, 3.0))))
    r_mean = max(r_mean, 1e-4)
    r_norm = np.exp2(l2_raw) / r_mean
    log2_norm = np.log2(np.maximum(r_norm, 1e-4))

    baf_mle = baf_info["baf_mle"][idx_keep]
    baf_lrt = baf_info["baf_lrt"][idx_keep]
    n_snps = baf_info["n_snps"][idx_keep]
    ll_curves = baf_info["ll_curves"][idx_keep]
    has_baf = np.isfinite(baf_mle) & (n_snps >= 5)
    baf_rel_w = np.minimum(1.0, n_snps.astype(float) / 15.0)
    ll_max = np.max(ll_curves, axis=1)

    l2_med = float(np.median(log2_norm))
    is_cn_aberrant = np.abs(log2_norm - l2_med) > 0.11
    is_baf_aberrant = has_baf & (baf_mle >= 0.55) & (baf_lrt >= 12.0)
    aberrant_cn_frac = float(np.sum(w_seg[is_cn_aberrant]))
    aberrant_baf_frac = float(np.sum(w_seg[is_baf_aberrant]))
    aberrant_any_frac = float(np.sum(w_seg[is_cn_aberrant | is_baf_aberrant]))

    neutral_seg_l2 = log2_norm[~is_cn_aberrant & ~is_baf_aberrant]
    if len(neutral_seg_l2) >= 5:
        mad = float(np.median(np.abs(neutral_seg_l2 - np.median(neutral_seg_l2))))
        sigma_logr = float(np.clip(1.4826 * mad * 1.15, 0.055, 0.11))
    else:
        sigma_logr = 0.07

    # Fast coarse grid: purity step 0.02 x ploidy step 0.06
    p_lo_grid = max(0.16, float(min_purity))
    p_hi_grid = min(1.00, float(max_purity))
    if p_hi_grid < p_lo_grid:
        p_lo_grid, p_hi_grid = max(0.10, float(min_purity)), min(1.00, max(float(min_purity) + 0.02, float(max_purity)))
    p_axis = np.round(np.arange(p_lo_grid, p_hi_grid + 0.001, 0.02), 2)
    psi_axis = np.round(np.arange(min_ploidy, max_ploidy + 0.001, 0.06), 2)
    P_mesh, PSI_mesh = np.meshgrid(p_axis, psi_axis, indexing="ij")
    p_flat = P_mesh.ravel()
    psi_flat = PSI_mesh.ravel()

    best_grid_loss = np.full(len(p_flat), np.inf, dtype=float)
    best_offset_arr = np.zeros(len(p_flat), dtype=float)
    for off in (-0.04, 0.0, 0.04):
        loss_off, _ = _eval_grid_batch(
            p_flat, psi_flat, log2_norm, r_norm, w_seg,
            baf_mle, has_baf, baf_rel_w, ll_curves, ll_max,
            sigma_logr=sigma_logr, logr_offset=off,
        )
        better = loss_off < best_grid_loss
        best_grid_loss = np.where(better, loss_off, best_grid_loss)
        best_offset_arr = np.where(better, off, best_offset_arr)

    loss_2d = best_grid_loss.reshape(len(p_axis), len(psi_axis))
    off_2d = best_offset_arr.reshape(len(p_axis), len(psi_axis))

    min_loss = float(np.min(loss_2d))
    near_opt_p = p_flat[best_grid_loss <= min_loss + 0.025]
    purity_valley_width = float(np.max(near_opt_p) - np.min(near_opt_p)) if len(near_opt_p) else 1.0

    # Guarantee best optimum from each biological ploidy basin (diploid, triploid, WGD, 5n-6n)
    # so high-ploidy noise valleys can never crowd out the diploid optimum (and vice versa).
    selected: list[tuple[float, float, float, float]] = []
    basins = [
        (min_ploidy, 2.55),
        (2.55, 3.25),
        (3.25, 4.45),
        (4.45, max_ploidy + 0.01),
    ]
    for b_lo, b_hi in basins:
        b_mask = (psi_axis >= b_lo) & (psi_axis < b_hi)
        if not np.any(b_mask):
            continue
        sub_l = loss_2d[:, b_mask]
        sub_off = off_2d[:, b_mask]
        sub_psi = psi_axis[b_mask]
        flat_best = int(np.argmin(sub_l))
        bi_p, bi_psi = divmod(flat_best, sub_l.shape[1])
        selected.append(
            (float(p_axis[bi_p]), float(sub_psi[bi_psi]), float(sub_l[bi_p, bi_psi]), float(sub_off[bi_p, bi_psi]))
        )

    # Also add top distinct 2D local minima overall (up to 7 total candidates)
    n_p, n_psi = loss_2d.shape
    padded = np.pad(loss_2d, 1, mode="constant", constant_values=np.inf)
    is_local_min = np.ones_like(loss_2d, dtype=bool)
    for di in (-1, 0, 1):
        for dj in (-1, 0, 1):
            if di == 0 and dj == 0:
                continue
            is_local_min &= loss_2d <= padded[1 + di : 1 + di + n_p, 1 + dj : 1 + dj + n_psi]

    cand_coords = np.argwhere(is_local_min)
    cand_losses = loss_2d[is_local_min]
    for idx_ord in np.argsort(cand_losses):
        i_p, i_psi = int(cand_coords[idx_ord, 0]), int(cand_coords[idx_ord, 1])
        cand_p = float(p_axis[i_p])
        cand_psi = float(psi_axis[i_psi])
        cand_l = float(loss_2d[i_p, i_psi])
        cand_off = float(off_2d[i_p, i_psi])
        if all(abs(cand_p - sp) >= 0.08 or abs(cand_psi - spsi) >= 0.35 for sp, spsi, _, _ in selected):
            selected.append((cand_p, cand_psi, cand_l, cand_off))
            if len(selected) >= 7:
                break

    # Deduplicate seeds within the same ploidy regime (diploid <2.55, tri/tetraploid 2.55-4.45,
    # pentaploid/hexaploid >=4.45) so high-ploidy seeds never crowd out diploid or WGD seeds.
    def _ploidy_regime(psi_val: float) -> int:
        if psi_val < 2.55:
            return 0
        if psi_val < 4.45:
            return 1
        return 2

    dedup_selected: list[tuple[float, float, float, float]] = []
    for item in sorted(selected, key=lambda x: x[2]):
        item_reg = _ploidy_regime(item[1])
        if all(
            (_ploidy_regime(s[1]) != item_reg) or abs(item[0] - s[0]) >= 0.08 or abs(item[1] - s[1]) >= 0.30
            for s in dedup_selected
        ):
            dedup_selected.append(item)

    # Also keep best local minimum inside the diploid basin with a distinct purity (>=0.15 away)
    dip_mask = psi_axis < 2.50
    if np.any(dip_mask):
        sub_l_dip = loss_2d[:, dip_mask]
        sub_off_dip = off_2d[:, dip_mask]
        sub_psi_dip = psi_axis[dip_mask]
        # Best diploid optimum per purity slice -> find secondary high-purity diploid seed if distinct
        p_best_idx = np.argmin(sub_l_dip, axis=1)
        p_best_l = sub_l_dip[np.arange(len(p_axis)), p_best_idx]
        existing_dip_p = [s[0] for s in dedup_selected if s[1] < 2.55]
        for i_p in np.argsort(p_best_l):
            cand_p = float(p_axis[i_p])
            if all(abs(cand_p - ep) >= 0.16 for ep in existing_dip_p):
                j_psi = int(p_best_idx[i_p])
                dedup_selected.append(
                    (cand_p, float(sub_psi_dip[j_psi]), float(sub_l_dip[i_p, j_psi]), float(sub_off_dip[i_p, j_psi]))
                )
                break

    # Local fine refinement around each selected optimum
    refined_solutions: list[dict[str, Any]] = []
    for sp, spsi, _sl, soff in dedup_selected:
        rp = np.clip(np.round(np.arange(sp - 0.03, sp + 0.031, 0.005), 4), min_purity, max_purity)
        # Keep diploid basin seeds within diploid ploidy bounds during refinement
        psi_lo = min_ploidy
        psi_hi = 2.50 if spsi < 2.50 else max_ploidy
        rpsi = np.clip(np.round(np.arange(spsi - 0.10, spsi + 0.101, 0.02), 4), psi_lo, psi_hi)
        RP, RPSI = np.meshgrid(rp, rpsi, indexing="ij")
        rp_f, rpsi_f = RP.ravel(), RPSI.ravel()

        best_ref_l = np.inf
        best_ref_tuple = (sp, spsi, soff)
        for off in np.round(np.arange(soff - 0.04, soff + 0.041, 0.02), 3):
            rl, _ = _eval_grid_batch(
                rp_f, rpsi_f, log2_norm, r_norm, w_seg,
                baf_mle, has_baf, baf_rel_w, ll_curves, ll_max,
                sigma_logr=sigma_logr, logr_offset=float(off),
            )
            j = int(np.argmin(rl))
            if rl[j] < best_ref_l:
                best_ref_l = float(rl[j])
                best_ref_tuple = (float(rp_f[j]), float(rpsi_f[j]), float(off))

        fp, fpsi, foff = best_ref_tuple
        fl, det = _eval_grid_batch(
            np.array([fp]), np.array([fpsi]), log2_norm, r_norm, w_seg,
            baf_mle, has_baf, baf_rel_w, ll_curves, ll_max,
            sigma_logr=sigma_logr, logr_offset=foff,
        )
        refined_solutions.append(
            {
                "purity": round(fp, 4),
                "ploidy": round(float(det["mean_cn"][0]), 4),
                "grid_ploidy": round(fpsi, 4),
                "logr_offset": round(foff, 4),
                "grid_loss": float(fl[0]),
                "data_loss": float(det["data_loss"][0]),
                "homdel_frac": float(det["homdel_frac"][0]),
                "wgd_major2_frac": float(det["wgd_major2_frac"][0]),
                "seg_C": det["best_C"][0],
                "seg_M": det["best_M"][0],
                "seg_m": det["best_m"][0],
            }
        )

    refined_solutions.sort(key=lambda d: d["grid_loss"])
    return {
        "solutions": refined_solutions,
        "kept_idx": idx_keep,
        "sub_df": sub,
        "w_seg": w_seg,
        "log2_norm": log2_norm,
        "r_norm": r_norm,
        "has_baf": has_baf,
        "baf_mle": baf_mle,
        "aberrant_cn_frac": aberrant_cn_frac,
        "aberrant_baf_frac": aberrant_baf_frac,
        "aberrant_any_frac": aberrant_any_frac,
        "purity_valley_width": purity_valley_width,
        "sigma_logr": sigma_logr,
        "baf_rel_w": baf_rel_w,
        "ll_curves": ll_curves,
        "ll_max": ll_max,
        "p_axis": p_axis,
        "psi_axis": psi_axis,
        "loss_2d": loss_2d,
        "min_loss": min_loss,
    }


def _refine_and_append_candidate(
    grid_res: dict[str, Any],
    target_p: float,
    psi_lo: float,
    psi_hi: float,
    min_purity: float = 0.14,
    max_purity: float = 1.00,
    p_window: float = 0.05,
    psi_step: float = 0.05,
) -> None:
    """Locally refine a single `(purity, ploidy)` seed and append it to `grid_res['solutions']`."""
    sp = float(np.clip(target_p, min_purity, max_purity))
    rp = np.clip(np.round(np.arange(sp - p_window, sp + p_window + 0.001, 0.01), 4), min_purity, max_purity)
    rpsi = np.round(np.arange(psi_lo, psi_hi + 0.001, psi_step), 4)
    if len(rp) == 0 or len(rpsi) == 0:
        return
    RP, RPSI = np.meshgrid(rp, rpsi, indexing="ij")
    rp_f, rpsi_f = RP.ravel(), RPSI.ravel()

    best_l = np.inf
    best_t = (sp, float(rpsi[len(rpsi) // 2]), 0.0)
    for off in (-0.04, 0.0, 0.04):
        rl, _ = _eval_grid_batch(
            rp_f, rpsi_f, grid_res["log2_norm"], grid_res["r_norm"], grid_res["w_seg"],
            grid_res["baf_mle"], grid_res["has_baf"], grid_res["baf_rel_w"],
            grid_res["ll_curves"], grid_res["ll_max"],
            sigma_logr=grid_res["sigma_logr"], logr_offset=off,
        )
        j = int(np.argmin(rl))
        if rl[j] < best_l:
            best_l = float(rl[j])
            best_t = (float(rp_f[j]), float(rpsi_f[j]), float(off))

    fp, fpsi, foff = best_t
    fl, det = _eval_grid_batch(
        np.array([fp]), np.array([fpsi]), grid_res["log2_norm"], grid_res["r_norm"], grid_res["w_seg"],
        grid_res["baf_mle"], grid_res["has_baf"], grid_res["baf_rel_w"],
        grid_res["ll_curves"], grid_res["ll_max"],
        sigma_logr=grid_res["sigma_logr"], logr_offset=foff,
    )
    grid_res["solutions"].append(
        {
            "purity": round(fp, 4),
            "ploidy": round(float(det["mean_cn"][0]), 4),
            "grid_ploidy": round(fpsi, 4),
            "logr_offset": round(foff, 4),
            "grid_loss": float(fl[0]),
            "data_loss": float(det["data_loss"][0]),
            "homdel_frac": float(det["homdel_frac"][0]),
            "wgd_major2_frac": float(det["wgd_major2_frac"][0]),
            "seg_C": det["best_C"][0],
            "seg_M": det["best_M"][0],
            "seg_m": det["best_m"][0],
        }
    )


def add_somatic_guided_diploid_candidate(
    grid_res: dict[str, Any],
    som_peak: dict[str, Any],
    min_ploidy: float = 1.60,
    min_purity: float = 0.14,
    max_purity: float = 1.00,
) -> None:
    """When a valid clonal somatic peak is detected, ensure a diploid candidate near
    `p = som_peak['purity']` is locally refined and scored alongside CN-grid optima.
    """
    if not som_peak.get("valid") or not np.isfinite(som_peak.get("purity", np.nan)):
        return
    sp = float(np.clip(som_peak["purity"], max(0.16, min_purity), min(0.98, max_purity)))
    if any(s["ploidy"] < 2.55 and abs(s["purity"] - sp) < 0.08 for s in grid_res["solutions"]):
        return
    _refine_and_append_candidate(
        grid_res, sp, max(min_ploidy, 1.80), 2.45,
        min_purity=min_purity, max_purity=max_purity,
    )


def add_anchor_guided_candidates(
    grid_res: dict[str, Any],
    anchor_df: pd.DataFrame,
    neutral_seg_mask: np.ndarray,
    min_ploidy: float = 1.60,
    max_ploidy: float = 6.00,
    min_purity: float = 0.14,
    max_purity: float = 1.00,
) -> None:
    """Seed diploid and/or WGD local refinements anchored by curated driver-gene VAFs.

    Crucial for high-purity (>=0.80) tumor-only samples where the unsupervised somatic
    peak collides with private germline variants at 0.50 (`som_peak_valid=False`), and
    for noisy FFPE samples where the true high-purity optimum was missed by coarse seeding.
    """
    if anchor_df.empty or len(anchor_df) < 3:
        return
    neut_idx = set(np.where(neutral_seg_mask)[0].tolist())
    neut_anc = anchor_df[anchor_df["seg_idx"].isin(neut_idx)]
    vafs = (
        neut_anc["vaf"].to_numpy(dtype=float)
        if len(neut_anc) >= 3
        else anchor_df["vaf"].to_numpy(dtype=float)
    )
    # Use 75th percentile (clamped to <=0.52) to reflect clonal driver peak while resisting subclonal tail
    v_est = float(np.clip(np.percentile(vafs, 75), 0.08, 0.52))
    p_dip = float(np.clip(2.0 * v_est, max(0.16, min_purity), max_purity))
    p_wgd = float(np.clip(v_est / max(1.0 - v_est, 0.10), max(0.16, min_purity), max_purity))

    if not any(s["ploidy"] < 2.55 and abs(s["purity"] - p_dip) < 0.08 for s in grid_res["solutions"]):
        _refine_and_append_candidate(
            grid_res, p_dip, max(min_ploidy, 1.75), min(max_ploidy, 2.45),
            min_purity=min_purity, max_purity=max_purity, p_window=0.06,
        )
    if max_ploidy >= 3.0 and v_est >= 0.25:
        if not any(s["ploidy"] >= 2.80 and abs(s["purity"] - p_wgd) < 0.09 for s in grid_res["solutions"]):
            _refine_and_append_candidate(
                grid_res, p_wgd, max(min_ploidy, 3.05), min(max_ploidy, 4.30),
                min_purity=min_purity, max_purity=max_purity, p_window=0.06, psi_step=0.08,
            )


# -----------------------------------------------------------------------------
# Stage 4: Curated Anchor-Gene Loader + Somatic SNV Clonal Peak + Tie-Breaker
# -----------------------------------------------------------------------------

def load_anchor_intervals(
    anchor_path: str | Path | None,
    genome: str = "hg19",
    is_tumor_only: bool = True,
) -> dict[str, tuple[list[int], list[tuple[int, int, str]]]]:
    """Load curated anchor-gene CDS intervals from TSV (`DLBCL_genes.tsv`) or BED.

    In tumor-only mode, intervals labeled `hyperpolymorphic_exclude_to` (e.g., HLA-A/B/C)
    are automatically excluded to prevent MHC germline/alignment artifacts.
    """
    if not anchor_path or not Path(anchor_path).exists():
        return {}
    g_norm = "hg38" if "38" in str(genome).lower() else "hg19"
    by_chr: dict[str, list[tuple[int, int, str]]] = defaultdict(list)

    with open(anchor_path, "rt") as fh:
        first = fh.readline()
        if not first:
            return {}
        hdr_cols = [c.strip().lower() for c in first.rstrip("\n").split("\t")]
        has_header = ("chrom" in hdr_cols or "chromosome" in hdr_cols) and "start" in hdr_cols and "end" in hdr_cols
        if has_header:
            c_ch = hdr_cols.index("chrom") if "chrom" in hdr_cols else hdr_cols.index("chromosome")
            c_st = hdr_cols.index("start")
            c_en = hdr_cols.index("end")
            c_gene = hdr_cols.index("gene") if "gene" in hdr_cols else -1
            c_gen = hdr_cols.index("genome") if "genome" in hdr_cols else -1
            c_tier = hdr_cols.index("anchor_tier") if "anchor_tier" in hdr_cols else -1
            lines_iter = fh
        else:
            # Headerless BED: chrom, start, end[, gene]
            c_ch, c_st, c_en, c_gene, c_gen, c_tier = 0, 1, 2, 3, -1, -1
            lines_iter = [first] + list(fh)

        for raw_line in lines_iter:
            line = raw_line.strip()
            if not line or line.startswith("#"):
                continue
            cols = line.split("\t")
            if len(cols) < 3:
                continue
            if c_gen >= 0 and c_gen < len(cols):
                row_g = "hg38" if "38" in cols[c_gen].lower() else "hg19"
                if row_g != g_norm:
                    continue
            if is_tumor_only and c_tier >= 0 and c_tier < len(cols):
                if cols[c_tier].strip().lower() == "hyperpolymorphic_exclude_to":
                    continue
            ch = _norm_chrom(cols[c_ch])
            if ch not in AUTOSOMES:
                continue
            try:
                st = int(cols[c_st])
                en = int(cols[c_en])
            except ValueError:
                continue
            gene = cols[c_gene].strip() if (c_gene >= 0 and c_gene < len(cols)) else f"{ch}:{st}"
            by_chr[ch].append((st, en, gene))

    indexed: dict[str, tuple[list[int], list[tuple[int, int, str]]]] = {}
    for ch, arr in by_chr.items():
        arr.sort(key=lambda x: x[0])
        indexed[ch] = ([x[0] for x in arr], arr)
    return indexed


def _lookup_anchor_gene(
    anchor_idx: dict[str, tuple[list[int], list[tuple[int, int, str]]]],
    ch: str,
    pos: int,
) -> str | None:
    entry = anchor_idx.get(ch)
    if entry is None:
        return None
    starts, arr = entry
    i = bisect.bisect_right(starts, pos) - 1
    if i >= 0 and arr[i][0] <= pos <= arr[i][1]:
        return arr[i][2]
    return None


def load_somatic_snvs(
    vcf_path: str | Path | None,
    rg_tumor: str | None,
    rg_normal: str | None,
    sub_df: pd.DataFrame,
    germline_sites: set[tuple[str, int]],
    anchor_idx: dict[str, tuple[list[int], list[tuple[int, int, str]]]] | None = None,
    bias_b: float = 1.0,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fast single-pass VCF parser extracting genome-wide somatic SNVs and anchor-gene coding variants."""
    cols_out = ["chrom", "pos", "alt_cnt", "dp", "vaf", "is_ct_ga", "seg_idx"]
    cols_anc = ["chrom", "pos", "ref", "alt", "alt_cnt", "dp", "raw_vaf", "vaf", "is_ct_ga", "seg_idx", "gene"]
    if not vcf_path or not Path(vcf_path).exists():
        return pd.DataFrame(columns=cols_out), pd.DataFrame(columns=cols_anc)

    is_tn = bool(rg_normal)
    tumor_idx = None
    normal_idx = None
    fmt_cache: dict[str, tuple[int, int, int]] = {}
    chrom_snvs: dict[str, list[tuple[int, int, int, float, int]]] = {}
    chrom_anc: dict[str, list[tuple[int, str, str, int, int, float, float, int, str]]] = {}

    with _smart_open(vcf_path) as fh:
        for line in fh:
            if not line:
                continue
            if line[0] == "#":
                if line.startswith("#CHROM"):
                    hdr = line.strip().split("\t")
                    if rg_tumor and rg_tumor in hdr:
                        tumor_idx = hdr.index(rg_tumor)
                    elif len(hdr) > 9:
                        tumor_idx = 9
                    if is_tn and rg_normal in hdr:
                        normal_idx = hdr.index(rg_normal)
                continue
            # C-speed pre-filter: skips ~96-99% of filtered Mutect2 lines instantly!
            if "\tPASS\t" not in line:
                continue
            if tumor_idx is None:
                continue

            cols = line.rstrip("\n").split("\t")
            if len(cols) <= max(tumor_idx, normal_idx or 0):
                continue
            if cols[6] != "PASS":
                continue
            ref, alt = cols[3], cols[4]
            is_snv = (len(ref) == 1 and len(alt) == 1)
            ch = _norm_chrom(cols[0])
            if ch not in AUTOSOMES:
                continue
            pos = int(cols[1])

            anc_gene = _lookup_anchor_gene(anchor_idx, ch, pos) if anchor_idx else None
            # Keep genome-wide SNVs + short coding indels (<=20bp) specifically inside anchor genes
            if (not is_snv) and (anc_gene is None or abs(len(ref) - len(alt)) > 20 or "," in alt):
                continue

            dp, alt_c, af = _parse_ad_af_fast(cols[8], cols[tumor_idx], ref, alt, fmt_cache)
            if dp is None or alt_c < 4 or af < 0.04:
                continue
            raw_af = af
            # When filterGermline applied BAF recentering (recenter_baf=True), apply the
            # same physical capture-bias factor `bias_b` to SNVs in-memory so shifted FFPE
            # private germline SNPs return to ~0.50 and somatic/anchor VAFs are unbiased.
            if is_snv and abs(bias_b - 1.0) > 1e-4:
                _ref_c = max(0, dp - alt_c)
                _alt_adj = alt_c / bias_b
                _den = _ref_c + _alt_adj
                if _den > 0.0:
                    af = _alt_adj / _den
                    alt_c = int(max(0, min(dp, round(dp * af))))
            if anc_gene is None and (dp < 25 or af >= 0.85):
                continue
            if anc_gene is not None and (dp < 20 or af > 0.96):
                continue

            if is_tn and normal_idx is not None:
                n_dp, n_alt, n_af = _parse_ad_af_fast(cols[8], cols[normal_idx], ref, alt, fmt_cache)
                if n_dp is None or n_dp < 10 or n_alt > 1 or n_af >= 0.02:
                    continue

            kv, flags = _parse_info_kv(cols[7])
            if not is_tn:
                if "PON" in flags or (ch, pos) in germline_sites:
                    continue
                popaf_s = kv.get("POPAF")
                if popaf_s is not None and "," not in popaf_s:
                    try:
                        if float(popaf_s) < 4.0:
                            continue
                    except ValueError:
                        pass
                tlod_s = kv.get("TLOD")
                if tlod_s is not None and "," not in tlod_s:
                    try:
                        if float(tlod_s) < 10.0:
                            continue
                    except ValueError:
                        pass
                mmq_s = kv.get("MMQ")
                if mmq_s is not None:
                    try:
                        if float(mmq_s.split(",")[-1]) < 50.0:
                            continue
                    except ValueError:
                        pass
                mpos_s = kv.get("MPOS")
                if mpos_s is not None and "," not in mpos_s:
                    try:
                        if float(mpos_s) < 10.0:
                            continue
                    except ValueError:
                        pass

            is_ct_ga = int(is_snv and ((ref == "C" and alt == "T") or (ref == "G" and alt == "A")))
            if is_ct_ga:
                roq_s = kv.get("ROQ")
                if roq_s is not None and "," not in roq_s:
                    try:
                        if float(roq_s) < 25.0:
                            continue
                    except ValueError:
                        pass

            if is_snv and dp >= 25 and af < 0.85:
                chrom_snvs.setdefault(ch, []).append((pos, alt_c, dp, af, is_ct_ga))
            if anc_gene is not None and af >= 0.05:
                chrom_anc.setdefault(ch, []).append((pos, ref, alt, alt_c, dp, raw_af, af, is_ct_ga, anc_gene))

    records = []
    anc_records = []
    for ch, grp in sub_df.groupby("chrom", sort=False):
        seg_starts = grp["start"].to_numpy(dtype=np.int64)
        seg_ends = grp["end"].to_numpy(dtype=np.int64)
        seg_ids = grp.index.to_numpy()

        s_list = chrom_snvs.get(ch)
        if s_list:
            positions = np.array([x[0] for x in s_list], dtype=np.int64)
            idx = np.searchsorted(seg_starts, positions, side="right") - 1
            valid = (idx >= 0) & (idx < len(seg_starts))
            safe = np.where(valid, idx, 0)
            in_seg = valid & (positions <= seg_ends[safe])
            for row_i in np.where(in_seg)[0]:
                pos, alt_c, dp, af, is_ct_ga = s_list[row_i]
                records.append(
                    {
                        "chrom": ch,
                        "pos": pos,
                        "alt_cnt": alt_c,
                        "dp": dp,
                        "vaf": af,
                        "is_ct_ga": is_ct_ga,
                        "seg_idx": int(seg_ids[idx[row_i]]),
                    }
                )

        a_list = chrom_anc.get(ch)
        if a_list:
            positions = np.array([x[0] for x in a_list], dtype=np.int64)
            idx = np.searchsorted(seg_starts, positions, side="right") - 1
            valid = (idx >= 0) & (idx < len(seg_starts))
            safe = np.where(valid, idx, 0)
            in_seg = valid & (positions <= seg_ends[safe])
            for row_i in np.where(in_seg)[0]:
                pos, ref_a, alt_a, alt_c, dp, raw_af, af, is_ct_ga, anc_gene = a_list[row_i]
                anc_records.append(
                    {
                        "chrom": ch,
                        "pos": pos,
                        "ref": ref_a,
                        "alt": alt_a,
                        "alt_cnt": alt_c,
                        "dp": dp,
                        "raw_vaf": raw_af,
                        "vaf": af,
                        "is_ct_ga": is_ct_ga,
                        "seg_idx": int(seg_ids[idx[row_i]]),
                        "gene": anc_gene,
                    }
                )

    return pd.DataFrame(records, columns=cols_out), pd.DataFrame(anc_records, columns=cols_anc)


def fit_somatic_clonal_peak(
    snv_df: pd.DataFrame,
    neutral_seg_mask: np.ndarray,
    mu_ref: float,
    m_conc: float,
    is_tumor_only: bool,
) -> dict[str, Any]:
    """Fit 3-component Beta-Binomial mixture (Germline@mu_ref + Clonal Somatic@mu_S + Tail)."""
    res: dict[str, Any] = {
        "valid": False,
        "purity": np.nan,
        "mu_s": np.nan,
        "delta_bic": 0.0,
        "n_diploid_snvs": 0,
        "n_clonal_snvs": 0,
        "ffpe_consistent": True,
    }
    if snv_df.empty:
        return res

    neut_indices = set(np.where(neutral_seg_mask)[0].tolist())
    sub = snv_df[snv_df["seg_idx"].isin(neut_indices)]
    n = len(sub)
    res["n_diploid_snvs"] = n
    if n < 10:
        return res

    k = sub["alt_cnt"].to_numpy(dtype=float)
    d = sub["dp"].to_numpy(dtype=float)
    is_ct_ga = sub["is_ct_ga"].to_numpy(dtype=int)

    ll_germ = _betabinom_logpmf(k, d, np.full(n, mu_ref), m_conc)
    ll_tail = _betabinom_logpmf(k, d, np.full(n, 0.08), 10.0)

    def _fit_em(ll_comps: list[np.ndarray], init_w: np.ndarray, n_iter: int = 20) -> tuple[float, np.ndarray, np.ndarray]:
        L = np.vstack(ll_comps)
        w = init_w.copy()
        for _ in range(n_iter):
            log_joint = L + np.log(np.maximum(w[:, None], 1e-8))
            mx = np.max(log_joint, axis=0, keepdims=True)
            log_sum = mx + np.log(np.sum(np.exp(log_joint - mx), axis=0, keepdims=True))
            resp = np.exp(log_joint - log_sum)
            w = np.clip(np.mean(resp, axis=1), 1e-4, 1.0)
            w /= np.sum(w)
        log_joint = L + np.log(np.maximum(w[:, None], 1e-8))
        mx = np.max(log_joint, axis=0, keepdims=True)
        total_ll = float(np.sum(mx + np.log(np.sum(np.exp(log_joint - mx), axis=0, keepdims=True))))
        return total_ll, w, resp

    if is_tumor_only:
        ll_null, _, _ = _fit_em([ll_germ, ll_tail], np.array([0.6, 0.4]))
        k_null = 1
    else:
        ll_null = float(np.sum(ll_tail))
        k_null = 0

    mu_max = 0.43 if is_tumor_only else 0.49
    mu_grid = np.round(np.arange(0.08, mu_max + 0.001, 0.01), 3)
    best_ll = -np.inf
    best_mu = np.nan
    best_resp = None

    for mu_s in mu_grid:
        ll_som = _betabinom_logpmf(k, d, np.full(n, mu_s), m_conc)
        if is_tumor_only:
            ll_alt, _, resp = _fit_em([ll_germ, ll_som, ll_tail], np.array([0.45, 0.35, 0.20]))
        else:
            ll_alt, _, resp = _fit_em([ll_som, ll_tail], np.array([0.65, 0.35]))
        if ll_alt > best_ll:
            best_ll = ll_alt
            best_mu = float(mu_s)
            best_resp = resp

    k_alt = k_null + 2
    delta_bic = float(2.0 * (best_ll - ll_null) - (k_alt - k_null) * math.log(n))
    som_idx = 1 if is_tumor_only else 0
    n_clonal = int(np.sum(best_resp[som_idx] > 0.5)) if best_resp is not None else 0

    # FFPE Guard: verify low-VAF peak (<0.22) in TO mode survives without C>T/G>A transitions
    ffpe_ok = True
    if is_tumor_only and best_mu < 0.22 and np.sum(is_ct_ga == 0) >= 8:
        non_ct = is_ct_ga == 0
        k_nc, d_nc = k[non_ct], d[non_ct]
        ll_g_nc = _betabinom_logpmf(k_nc, d_nc, np.full(len(k_nc), mu_ref), m_conc)
        ll_t_nc = _betabinom_logpmf(k_nc, d_nc, np.full(len(k_nc), 0.08), 10.0)
        best_nc_ll = -np.inf
        best_nc_mu = best_mu
        for mu_s in mu_grid:
            ll_s_nc = _betabinom_logpmf(k_nc, d_nc, np.full(len(k_nc), mu_s), m_conc)
            ll_a, _, _ = _fit_em([ll_g_nc, ll_s_nc, ll_t_nc], np.array([0.45, 0.35, 0.20]), n_iter=15)
            if ll_a > best_nc_ll:
                best_nc_ll = ll_a
                best_nc_mu = float(mu_s)
        if abs(best_nc_mu - best_mu) > 0.08:
            ffpe_ok = False

    min_clonal = 12 if is_tumor_only else 8
    valid = (delta_bic > 10.0) and (n_clonal >= min_clonal) and ffpe_ok
    res.update(
        {
            "valid": valid,
            "purity": round(min(1.0, 2.0 * best_mu), 4),
            "mu_s": round(best_mu, 4),
            "delta_bic": round(delta_bic, 2),
            "n_clonal_snvs": n_clonal,
            "ffpe_consistent": ffpe_ok,
            "is_subclonal": False,
        }
    )
    return res


def _is_subclonal_low_vaf_peak(
    som_peak: dict[str, Any],
    snv_df: pd.DataFrame,
    anchor_df: pd.DataFrame,
    neutral_seg_mask: np.ndarray,
    is_tumor_only: bool,
) -> bool:
    """Return True if a low-VAF somatic peak (mu_s <= 0.14) sits below a clonal upper tail.

    In FFPE or subclone-rich tumors, dense low-VAF clusters (VAF 0.08-0.12) can dominate
    the single-peak Beta-Binomial EM even when genuine clonal mutations sit at VAF 0.18-0.35.
    Gated strictly to mu_s <= 0.14 so valid medium/high-purity clonal peaks are never altered.
    """
    if not som_peak.get("valid") or not np.isfinite(som_peak.get("mu_s", np.nan)):
        return False
    mu_s = float(som_peak["mu_s"])
    if mu_s > 0.14:
        return False

    neut_indices = set(np.where(neutral_seg_mask)[0].tolist())
    sub_s = snv_df[snv_df["seg_idx"].isin(neut_indices)] if not snv_df.empty else snv_df
    f_above = 0.0
    n_above = 0
    if not sub_s.empty:
        v = sub_s["vaf"].to_numpy(dtype=float)
        d = sub_s["dp"].to_numpy(dtype=float)
        if is_tumor_only:
            keep = v < 0.37
            v, d = v[keep], d[keep]
        if len(v) >= 8:
            se = np.sqrt(np.maximum(mu_s * (1.0 - mu_s) / np.maximum(d, 10.0), 1e-4))
            above = v > (mu_s + np.maximum(0.055, 2.0 * se))
            n_above = int(np.sum(above))
            f_above = float(np.mean(above))

    n_anc_above = 0
    sub_a = anchor_df[anchor_df["seg_idx"].isin(neut_indices)] if not anchor_df.empty else anchor_df
    if not sub_a.empty:
        av = sub_a["vaf"].to_numpy(dtype=float)
        ad = sub_a["dp"].to_numpy(dtype=float)
        if is_tumor_only:
            keep_a = av < 0.38
            av, ad = av[keep_a], ad[keep_a]
        if len(av) >= 1:
            ase = np.sqrt(np.maximum(mu_s * (1.0 - mu_s) / np.maximum(ad, 10.0), 1e-4))
            n_anc_above = int(np.sum(av > (mu_s + np.maximum(0.055, 2.0 * ase))))

    if (f_above >= 0.12 and n_above >= 6) or (n_anc_above >= 2):
        return True
    if mu_s <= 0.10 and ((f_above >= 0.08 and n_above >= 4) or n_anc_above >= 1):
        return True
    return False


def score_solutions_with_somatic_snvs(
    solutions: list[dict[str, Any]],
    snv_df: pd.DataFrame,
    anchor_df: pd.DataFrame,
    neutral_seg_mask: np.ndarray,
    som_peak: dict[str, Any],
    mu_ref: float,
    m_conc: float,
    is_tumor_only: bool,
) -> None:
    """Combine genome-wide SNV multiplicity + curated anchor-gene VAFs + clonal peak compatibility.

    Anchor-gene coding variants (e.g., 97 DLBClass GSM driver genes) carry a much higher
    somatic prior than genome-wide tumor-only calls, breaking high-purity (>=0.80) germline
    overlap at VAF~0.50 and distinguishing pre-/post-WGD driver multiplicities while keeping
    per-gene aSHM weighting and a 12% segment-aware private-germline mixture safeguard.
    """
    has_snvs = (not snv_df.empty) and (len(snv_df) >= 10)
    if has_snvs:
        k = snv_df["alt_cnt"].to_numpy(dtype=float)
        d = snv_df["dp"].to_numpy(dtype=float)
        vaf = snv_df["vaf"].to_numpy(dtype=float)
        seg_idx = snv_df["seg_idx"].to_numpy(dtype=int)
        n_snv = len(k)
        ll_germ = _betabinom_logpmf(k, d, np.full(n_snv, mu_ref), m_conc)
        ll_sub = _betabinom_logpmf(k, d, np.full(n_snv, 0.07), 8.0)

    has_anchor = (not anchor_df.empty) and (len(anchor_df) >= 1)
    n_anc = len(anchor_df) if has_anchor else 0
    if has_anchor:
        ak = anchor_df["alt_cnt"].to_numpy(dtype=float)
        ad = anchor_df["dp"].to_numpy(dtype=float)
        avaf = anchor_df["vaf"].to_numpy(dtype=float)
        aseg = anchor_df["seg_idx"].to_numpy(dtype=int)
        # Balance per-gene weights so aSHM hotspots (e.g. 8x BCL2 or PIM1 hits) cannot dominate
        gene_counts = anchor_df["gene"].value_counts()
        aw_raw = np.array([min(1.0, 2.0 / float(gene_counts[g])) for g in anchor_df["gene"]], dtype=float)
        aw = aw_raw / np.sum(aw_raw)
        n_anc_eff = float(np.sum(aw_raw))
        all_sub = _betabinom_logpmf(ak, ad, np.full(n_anc, 0.08), 8.0)
        shift = mu_ref - 0.5
    else:
        n_anc_eff = 0.0

    peak_valid = bool(som_peak.get("valid")) and np.isfinite(som_peak.get("mu_s", np.nan))
    mu_obs = float(som_peak["mu_s"]) if peak_valid else np.nan

    # Pre-check whether a tumor-only SomPeak sits inside the private-germline het-SNP
    # band (raw VAF 0.37-0.55 -> diploid p 0.74-1.00) while a strong diploid CNV+BAF
    # grid minimum clearly prefers lower purity (e.g. 81082, 81136, 81555, 81717).
    best_grid_sol = min(solutions, key=lambda s: s["grid_loss"]) if solutions else None
    germ_confounded_peak = bool(
        is_tumor_only
        and peak_valid
        and (0.37 <= mu_obs <= 0.55)
        and best_grid_sol is not None
        and best_grid_sol["ploidy"] < 2.55
        and best_grid_sol["purity"] < 0.62
        and best_grid_sol["grid_loss"] <= 0.55
    )

    for sol in solutions:
        p = sol["purity"]
        psi = sol["ploidy"]

        # 1. Genome-wide per-SNV multiplicity NLL & impossible-VAF fraction
        mean_nll = 0.0
        imp_frac = 0.0
        if has_snvs:
            C = sol["seg_C"][seg_idx]
            M = sol["seg_M"][seg_idx]
            denom = np.maximum(p * C + 2.0 * (1.0 - p), 1e-4)
            v_u1 = np.clip(p / denom, 0.01, 0.99)
            v_uM = np.clip((p * np.maximum(1.0, M)) / denom, 0.01, 0.99)
            ll_u1 = _betabinom_logpmf(k, d, v_u1, m_conc)
            ll_uM = _betabinom_logpmf(k, d, v_uM, m_conc)
            mx_u = np.maximum(ll_u1, ll_uM)
            ll_mix_u = mx_u + np.log(0.5 * np.exp(ll_u1 - mx_u) + 0.5 * np.exp(ll_uM - mx_u))
            ll_som_best = np.where(M >= 2.0, ll_mix_u, ll_u1)

            if is_tumor_only:
                comps = np.vstack(
                    [
                        ll_som_best + math.log(0.45),
                        ll_germ + math.log(0.35),
                        ll_sub + math.log(0.20),
                    ]
                )
                se = np.sqrt(np.maximum(v_uM * (1.0 - v_uM) / d, 1e-4))
                # In tumor-only FFPE (e.g. KapaHyperPlus ref-bias), leaked private germline
                # het-SNPs sit at raw VAF ~0.37-0.52; cap impossible-VAF check at <0.36.
                impossible = (vaf > v_uM + 2.2 * se) & (vaf < 0.36) & (vaf > 0.14)
            else:
                comps = np.vstack([ll_som_best + math.log(0.75), ll_sub + math.log(0.25)])
                se = np.sqrt(np.maximum(v_uM * (1.0 - v_uM) / d, 1e-4))
                impossible = (vaf > v_uM + 2.2 * se) & (vaf > 0.12)

            mx = np.max(comps, axis=0)
            mean_nll = float(-np.mean(mx + np.log(np.sum(np.exp(comps - mx), axis=0))))
            imp_frac = float(np.mean(impossible))

        # 2. Curated Anchor-Gene coding variant likelihood & impossibility check
        anc_nll = 0.0
        anc_imp_frac = 0.0
        if has_anchor:
            aC = sol["seg_C"][aseg]
            aM = sol["seg_M"][aseg]
            am = sol["seg_m"][aseg]
            aden = np.maximum(p * aC + 2.0 * (1.0 - p), 1e-4)
            av_u1 = np.clip(p / aden, 0.01, 0.99)
            av_uM = np.clip((p * np.maximum(1.0, aM)) / aden, 0.01, 0.99)
            all_u1 = _betabinom_logpmf(ak, ad, av_u1, m_conc)
            all_uM = _betabinom_logpmf(ak, ad, av_uM, m_conc)
            amx_u = np.maximum(all_u1, all_uM)
            all_mix_u = amx_u + np.log(0.5 * np.exp(all_u1 - amx_u) + 0.5 * np.exp(all_uM - amx_u))
            all_som = np.where(aM >= 2.0, all_mix_u, all_u1)

            if is_tumor_only:
                # Segment-aware private-germline safeguard (12% prior weight) prevents a single
                # stray private germline SNP in a driver gene from hijacking a diploid fit.
                g_hi = np.clip((p * aM + (1.0 - p)) / aden + shift, 0.01, 0.99)
                g_lo = np.clip((p * am + (1.0 - p)) / aden + shift, 0.01, 0.99)
                ll_gh = _betabinom_logpmf(ak, ad, g_hi, m_conc)
                ll_gl = _betabinom_logpmf(ak, ad, g_lo, m_conc)
                gmx = np.maximum(ll_gh, ll_gl)
                ll_agerm = gmx + np.log(0.5 * np.exp(ll_gh - gmx) + 0.5 * np.exp(ll_gl - gmx))
                acomps = np.vstack(
                    [
                        all_som + math.log(0.78),
                        ll_agerm + math.log(0.12),
                        all_sub + math.log(0.10),
                    ]
                )
            else:
                acomps = np.vstack([all_som + math.log(0.85), all_sub + math.log(0.15)])

            amx = np.max(acomps, axis=0)
            per_anc_nll = np.minimum(6.0, -(amx + np.log(np.sum(np.exp(acomps - amx), axis=0))))
            anc_nll = float(np.sum(aw * per_anc_nll))

            ase = np.sqrt(np.maximum(av_uM * (1.0 - av_uM) / ad, 1e-4))
            raw_imp = (avaf > av_uM + 2.2 * ase) & (avaf > 0.14)
            if is_tumor_only:
                # Require >=2 simultaneous impossible anchor drivers before counting variants inside
                # the [0.43, 0.57] private-germline band; variants outside that band always count.
                in_germ_band = (avaf >= 0.43) & (avaf <= 0.57)
                if int(np.sum(raw_imp)) < 2:
                    raw_imp = raw_imp & (~in_germ_band)
            anc_imp_frac = float(np.sum(aw * raw_imp.astype(float)))

        # 3. Clonal somatic peak compatibility with neutral baseline (C0, M0)
        peak_pen = 0.0
        if peak_valid:
            if np.any(neutral_seg_mask):
                c0 = float(np.median(sol["seg_C"][neutral_seg_mask]))
                m0 = float(np.median(sol["seg_M"][neutral_seg_mask]))
            else:
                c0 = float(max(2, round(psi)))
                m0 = float(max(1, math.ceil(c0 / 2.0)))
            denom0 = max(p * c0 + 2.0 * (1.0 - p), 1e-4)
            max_u = int(max(1, min(4, round(m0))))
            pred_peaks = [(p * u) / denom0 for u in range(1, max_u + 1)]
            if bool(som_peak.get("is_subclonal")):
                # Subclonal low-VAF peak only acts as a lower bound on purity
                if mu_obs > max(pred_peaks) + 0.04:
                    peak_pen = float(min(0.40, 3.5 * (mu_obs - max(pred_peaks) - 0.03)))
            else:
                min_diff = min(abs(mu_obs - vp) for vp in pred_peaks)
                peak_pen = float(min(0.45, 4.5 * max(0.0, min_diff - 0.025) ** 1.5))
                if mu_obs > max(pred_peaks) + 0.04:
                    peak_pen += float(min(0.40, 3.5 * (mu_obs - max(pred_peaks) - 0.03)))
            if germ_confounded_peak:
                peak_pen *= 0.15

        sol["somatic_nll"] = round(mean_nll, 4)
        sol["somatic_impossible_frac"] = round(imp_frac, 4)
        sol["somatic_peak_pen"] = round(peak_pen, 4)
        sol["anchor_nll"] = round(anc_nll, 4)
        sol["anchor_impossible_frac"] = round(anc_imp_frac, 4)

        # Matched TN calls lack private germline SNP leakage, so impossible somatic/anchor VAFs
        # carry stronger discriminative weight; keep TO weights conservative for FFPE safety.
        w_som = 0.035 if not is_tumor_only else 0.018
        w_imp = 1.60 if not is_tumor_only else 0.35
        anc_conf = min(1.0, n_anc_eff / 5.0)
        w_anc_nll = (0.045 if not is_tumor_only else 0.035) * anc_conf
        w_anc_imp = (1.30 if not is_tumor_only else 0.45) * anc_conf
        sol["combined_loss"] = float(
            sol["grid_loss"]
            + w_som * mean_nll
            + w_imp * imp_frac
            + peak_pen
            + w_anc_nll * anc_nll
            + w_anc_imp * anc_imp_frac
        )

    # First-principles Doubling-Twin Parsimony Check (enhanced with anchor-gene WGD relief):
    dip_cands = [s for s in solutions if s["ploidy"] < 2.55]
    if dip_cands:
        best_dip = min(dip_cands, key=lambda s: s["combined_loss"])
        dip_p = best_dip["purity"]
        dip_hd = best_dip["homdel_frac"]
        dip_imp = best_dip["somatic_impossible_frac"]
        dip_anc_imp = best_dip["anchor_impossible_frac"]
        dip_anc_nll = best_dip["anchor_nll"]
        dip_gl = best_dip["grid_loss"]
        for sol in solutions:
            if sol["ploidy"] < 2.60:
                sol["twin_pen"] = 0.0
                continue
            wgd_p = sol["purity"]
            wgd_imp = sol["somatic_impossible_frac"]
            imp_relief = dip_imp - wgd_imp
            anc_imp_relief = dip_anc_imp - sol["anchor_impossible_frac"]
            anc_nll_relief = dip_anc_nll - sol["anchor_nll"]
            # True WGD drivers sitting well above diploid p/2 (or strong somatic relief
            # when WGD also achieves a better CN+BAF grid fit) exempt genuine WGD tumors.
            strong_anchor_wgd = (
                (n_anc_eff >= 4.0 and anc_imp_relief >= 0.20 and anc_nll_relief >= 0.25)
                or (sol["grid_loss"] < dip_gl - 0.05 and imp_relief >= 0.085)
            )
            if (wgd_p <= dip_p + 0.03) and (dip_hd < 0.015) and (imp_relief < 0.10) and (not strong_anchor_wgd):
                p_twin_2x = dip_p / max(2.0 - dip_p, 1e-4)
                p_twin_3x = dip_p / max(3.0 - 2.0 * dip_p, 1e-4)
                near_twin = (abs(wgd_p - p_twin_2x) < 0.12) or (abs(wgd_p - p_twin_3x) < 0.12)
                twin_pen = 0.65 if near_twin else 0.45
                sol["twin_pen"] = round(twin_pen, 4)
                sol["combined_loss"] += twin_pen
            else:
                sol["twin_pen"] = 0.0
    else:
        for sol in solutions:
            sol["twin_pen"] = 0.0


# -----------------------------------------------------------------------------
# Stage 5: 2D (Ploidy, Purity) Grid-Search Landscape & Top-Candidates Plot
# -----------------------------------------------------------------------------

def plot_2d_grid_search(
    grid_res: dict[str, Any],
    result: dict[str, Any],
    out_path: str | Path,
    pass_label: str | None = None,
    dpi: int = 160,
) -> None:
    """Render the 2D (ploidy, purity) grid-search loss landscape with top-ranked match dots."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.gridspec import GridSpec

    p_axis = np.asarray(grid_res["p_axis"], dtype=float)
    psi_axis = np.asarray(grid_res["psi_axis"], dtype=float)
    loss_2d = np.asarray(grid_res["loss_2d"], dtype=float)

    finite_mask = np.isfinite(loss_2d)
    min_l = float(np.nanmin(loss_2d)) if np.any(finite_mask) else 0.0
    delta_loss = np.where(finite_mask, loss_2d - min_l, np.nan)
    finite_d = delta_loss[np.isfinite(delta_loss)]
    vmax = float(np.clip(np.percentile(finite_d, 88), 0.6, 3.0)) if len(finite_d) else 2.0

    dpsi = float(psi_axis[1] - psi_axis[0]) if len(psi_axis) > 1 else 0.06
    dp = float(p_axis[1] - p_axis[0]) if len(p_axis) > 1 else 0.02
    extent = [
        float(psi_axis[0]) - dpsi / 2.0,
        float(psi_axis[-1]) + dpsi / 2.0,
        float(p_axis[0]) - dp / 2.0,
        float(p_axis[-1]) + dp / 2.0,
    ]

    fig = plt.figure(figsize=(12.6, 5.9), dpi=dpi)
    gs = GridSpec(1, 2, width_ratios=[1.52, 1.08], wspace=0.19, figure=fig)
    ax = fig.add_subplot(gs[0, 0])
    ax_info = fig.add_subplot(gs[0, 1])
    ax_info.axis("off")

    im = ax.imshow(
        delta_loss,
        origin="lower",
        aspect="auto",
        extent=extent,
        cmap="viridis",
        vmin=0.0,
        vmax=vmax,
        interpolation="nearest",
        rasterized=True,
    )
    cbar = fig.colorbar(im, ax=ax, pad=0.025, extend="max", fraction=0.046)
    cbar.set_label("Δ Grid Loss (Loss − min Loss)", fontsize=9.5)
    cbar.ax.tick_params(labelsize=8.5)

    # Subtle contour isolines across the low-loss valleys
    contour_levels = [lv for lv in (0.05, 0.15, 0.35, 0.75, 1.50) if lv < vmax * 0.96]
    if contour_levels and len(psi_axis) >= 3 and len(p_axis) >= 3:
        try:
            PSI_g, P_g = np.meshgrid(psi_axis, p_axis)
            cs = ax.contour(
                PSI_g,
                P_g,
                np.clip(delta_loss, 0.0, vmax * 1.1),
                levels=contour_levels,
                colors="white",
                linewidths=0.65,
                alpha=0.42,
            )
            ax.clabel(cs, inline=True, fontsize=6.8, fmt="%.2f")
        except Exception:
            pass

    # Integer ploidy vertical reference lines
    for int_psi in range(2, int(math.floor(float(psi_axis[-1]))) + 1):
        if psi_axis[0] <= int_psi <= psi_axis[-1]:
            ax.axvline(int_psi, color="white", linestyle=":", linewidth=0.75, alpha=0.28, zorder=2)

    # Optional horizontal line for detected somatic clonal VAF peak
    if result.get("somatic_peak_valid") and np.isfinite(result.get("somatic_peak_purity", np.nan)):
        sp_val = float(result["somatic_peak_purity"])
        ax.axhline(
            sp_val,
            color="#00E5FF",
            linestyle="--",
            linewidth=1.35,
            alpha=0.90,
            zorder=4,
            label=f"Somatic clonal peak (p={sp_val:.2f})",
        )

    # Plot top candidate matches (#5 down to #1 so #1 is always topmost)
    sols = result.get("solutions", [])[:5]
    alt_colors = ["#FF8C42", "#FFB703", "#FB8500", "#FF6B6B"]
    placed_labels: list[tuple[float, float]] = []

    def _pick_offset(x_val: float, y_val: float, rank: int) -> tuple[float, float]:
        # Try candidate pixel offsets to prevent rank tags from colliding with neighbors or chart edges
        x_span = max(float(psi_axis[-1] - psi_axis[0]), 1.0)
        y_span = max(float(p_axis[-1] - p_axis[0]), 0.1)
        x_right = x_val < (float(psi_axis[0]) + 0.80 * x_span)
        y_up = y_val < (float(p_axis[0]) + 0.84 * y_span)
        dx0 = 10 if x_right else -24
        dy0 = 9 if y_up else -15
        candidates = [
            (dx0, dy0),
            (-dx0, dy0),
            (dx0 * 1.6, dy0),
            (0, 14 if y_up else -16),
            (dx0, -dy0),
            (-dx0, -dy0),
            (dx0 * 1.6, dy0 * 1.6),
            (-dx0 * 1.6, dy0 * 1.4),
        ]
        x_lo = float(extent[0]) + 0.03 * x_span
        x_hi = float(extent[1]) - 0.05 * x_span
        y_lo = float(extent[2]) + 0.04 * y_span
        y_hi = float(extent[3]) - 0.05 * y_span
        fallback_in_bounds = None
        for ox, oy in candidates:
            nx = x_val + (ox / 280.0) * x_span
            ny = y_val + (oy / 200.0) * y_span
            if not (x_lo <= nx <= x_hi and y_lo <= ny <= y_hi):
                continue
            if fallback_in_bounds is None:
                fallback_in_bounds = (ox, oy, nx, ny)
            if all(abs(nx - px) / x_span > 0.065 or abs(ny - py) / y_span > 0.075 for px, py in placed_labels):
                placed_labels.append((nx, ny))
                return ox, oy
        if fallback_in_bounds is not None:
            ox, oy, nx, ny = fallback_in_bounds
            placed_labels.append((nx, ny))
            return ox, oy
        placed_labels.append((x_val, y_val))
        return dx0, dy0

    # Compute offsets in rank order (#1 first so alternatives dodge #1), then draw #5..#1
    sol_offsets: dict[int, tuple[float, float]] = {}
    for s in sols:
        rank = int(s["ID"])
        sx_plot = float(np.clip(float(s["ploidy_val"]), extent[0] + 0.02, extent[1] - 0.02))
        sy_plot = float(np.clip(float(s["purity_val"]), extent[2] + 0.005, extent[3] - 0.005))
        sol_offsets[rank] = _pick_offset(sx_plot, sy_plot, rank)

    for s in reversed(sols):
        rank = int(s["ID"])
        sx = float(s["ploidy_val"])
        sy = float(s["purity_val"])
        sx_plot = float(np.clip(sx, extent[0] + 0.02, extent[1] - 0.02))
        sy_plot = float(np.clip(sy, extent[2] + 0.005, extent[3] - 0.005))
        ox, oy = sol_offsets[rank]
        if rank == 1:
            ax.scatter(
                [sx_plot],
                [sy_plot],
                marker="*",
                s=310,
                facecolor="#FF2D55",
                edgecolor="white",
                linewidth=1.5,
                zorder=10,
                label=f"#1 Selected (p={sy:.2f}, ψ={sx:.2f})",
            )
            ax.annotate(
                "#1",
                xy=(sx_plot, sy_plot),
                xytext=(ox, oy),
                textcoords="offset points",
                fontsize=9.0,
                fontweight="bold",
                color="white",
                bbox=dict(boxstyle="round,pad=0.2", facecolor="#FF2D55", edgecolor="white", lw=0.9, alpha=0.95),
                zorder=11,
            )
        else:
            col = alt_colors[(rank - 2) % len(alt_colors)]
            ax.scatter(
                [sx_plot],
                [sy_plot],
                marker="o",
                s=95,
                facecolor=col,
                edgecolor="white",
                linewidth=1.4,
                zorder=7,
                label="Top alternative matches (#2–#5)" if rank == 2 else None,
            )
            ax.annotate(
                f"#{rank}",
                xy=(sx_plot, sy_plot),
                xytext=(ox, oy),
                textcoords="offset points",
                fontsize=8.0,
                fontweight="bold",
                color="#111111",
                bbox=dict(boxstyle="round,pad=0.16", facecolor="white", edgecolor=col, lw=1.0, alpha=0.90),
                zorder=8,
            )

    ax.set_xlim(extent[0], extent[1])
    ax.set_ylim(extent[2], extent[3])
    ax.set_xlabel("Tumor Ploidy (ψ)", fontsize=10.5, fontweight="bold")
    ax.set_ylabel("Tumor Purity (p)", fontsize=10.5, fontweight="bold")
    ax.set_title("2D Grid Search Objective Surface & Top Matches", fontsize=11, fontweight="bold", pad=8)
    ax.tick_params(labelsize=9)

    # Place legend in right panel between QC card and table so it never covers any grid cell
    handles, labels = ax.get_legend_handles_labels()
    if handles:
        # Order: #1 Selected, Top alternative matches, Somatic peak
        ordered = sorted(
            zip(handles, labels),
            key=lambda hl: 0 if hl[1].startswith("#1") else (1 if hl[1].startswith("Top") else 2),
        )
        o_handles, o_labels = zip(*ordered)
        ax_info.legend(
            o_handles,
            o_labels,
            loc="center left",
            bbox_to_anchor=(0.0, 0.46),
            fontsize=8.2,
            markerscale=0.72,
            frameon=True,
            facecolor="#1E293B",
            edgecolor="#475569",
            labelcolor="white",
            framealpha=0.92,
            borderpad=0.55,
        )

    # Right panel: Diagnostic QC Summary + Ranked Top-5 Candidates Table
    fit_method = str(result.get("fit_method", "CN_BAF_GRID"))
    mode_tag = str(result.get("mode", "TO"))
    is_fallback = fit_method in (
        "CNLOH_ONLY",
        "SOMATIC_PEAK",
        "DRIVER_ANCHOR",
        "LOW_ABERRATION_GRID",
        "UNIDENTIFIABLE_SILENT",
    )
    hp_det = bool(result.get("high_purity_detected", False))
    hp_reason = result.get("high_purity_reason", "none")

    if result.get("somatic_peak_valid"):
        som_str = (
            f"p={result['somatic_peak_purity']:.2f} [overall SNVs] "
            f"(ΔBIC={result['somatic_peak_dbic']:.1f}, n={result['somatic_peak_n_clonal']})"
        )
    elif fit_method == "DRIVER_ANCHOR":
        som_str = f"p={result['purity']:.2f} [anchor genes] (n={result['n_anchor_variants']})"
    else:
        som_str = "Not detected / merged"

    seg_stats = result.get("seg_stats") or {}
    if "undo_tcn" in seg_stats:
        u_val = seg_stats["undo_tcn"]
        t_sd = seg_stats.get("targ_diff_sd")
        w_sd = seg_stats.get("wave50_sd")
        if t_sd is not None and w_sd is not None:
            seg_str = f"undoTCN={u_val:.2f} (targ_sd={t_sd:.3f}, wave50={w_sd:.3f}, segs={result.get('n_auto_segs', 0)})"
        else:
            seg_str = f"undoTCN={u_val:.2f} ({seg_stats.get('mode', 'fixed')}, segs={result.get('n_auto_segs', 0)})"
    else:
        seg_str = f"segs={result.get('n_auto_segs', 0)}"

    qc_warnings = result.get("qc_warnings") or []
    has_warn = len(qc_warnings) > 0
    f_dna_val = float(result.get("tumor_dna_frac", result["purity"]))

    n_anc_v = int(result.get("n_anchor_variants", 0))
    n_anc_g = int(result.get("n_anchor_genes", 0))
    a_min = result.get("anchor_vaf_min")
    a_med = result.get("anchor_vaf_med")
    a_q25 = result.get("anchor_vaf_q25")
    a_q75 = result.get("anchor_vaf_q75")
    a_max = result.get("anchor_vaf_max")
    if n_anc_v >= 2 and a_min is not None and a_max is not None and a_med is not None:
        anchor_str = (
            f"{n_anc_v} vars / {n_anc_g} genes "
            f"(VAF {a_min:.2f}-{a_max:.2f}, med={a_med:.2f}, IQR={a_q25:.2f}-{a_q75:.2f})"
        )
    elif n_anc_v == 1 and a_med is not None:
        anchor_str = f"1 var / {n_anc_g} gene (VAF={a_med:.2f})"
    else:
        anchor_str = f"{n_anc_v} variants across {n_anc_g} genes"

    is_manual_override = fit_method == "MANUAL_OVERRIDE"
    header_tag = (
        "[MANUAL OVERRIDE]"
        if is_manual_override
        else ("[MANUAL REVIEW]" if has_warn else "")
    )
    summary_lines = [
        f"Selected Solution {header_tag}".rstrip(),
        f"  Purity:   {result['purity']:.3f} (f_DNA={f_dna_val:.2f}) | Ploidy: {result['ploidy']:.2f} | Sex: {result['sex']}",
        f"  Method:   {fit_method} ({mode_tag})",
        f"  LOH-Resc: {'TRIGGERED (' + hp_reason + ')' if hp_det else 'No'}",
        f"",
        f"Genome & Variant Diagnostics",
        f"  Aberrant: CN={100.0 * result['aberrant_cn_frac']:.1f}% | "
        f"BAF={100.0 * result['aberrant_baf_frac']:.1f}% | "
        f"Any={100.0 * result['aberrant_any_frac']:.1f}%",
        f"  Noise:    Δp={result['purity_valley_width']:.2f} | "
        f"σ(log2R)={result['sigma_logr']:.3f} | μ_ref={result['mu_ref']:.3f}",
        f"  Seg:      {seg_str}",
        f"  Variants: {result['n_germline_snps']} hetSNPs | {result['n_somatic_snvs']} somatic SNVs",
        f"  Anchors:  {anchor_str}",
        f"  SomPeak:  {som_str}",
    ]
    if qc_warnings:
        summary_lines.append("  Warnings: " + qc_warnings[0])
        for _w in qc_warnings[1:4]:
            summary_lines.append("            " + _w)
        if len(qc_warnings) > 4:
            summary_lines.append(f"            (+{len(qc_warnings) - 4} more)")

    if is_manual_override:
        box_edge = "#7C3AED"
        box_bg = "#F5F3FF"
    elif has_warn:
        box_edge = "#DC2626"
        box_bg = "#FEF2F2"
    elif is_fallback:
        box_edge = "#D97706"
        box_bg = "#FFFBEB"
    else:
        box_edge = "#2563EB"
        box_bg = "#F8FAFC"
    ax_info.text(
        0.0,
        0.99,
        "\n".join(summary_lines),
        transform=ax_info.transAxes,
        va="top",
        ha="left",
        fontsize=7.4 if has_warn else 7.8,
        family="monospace",
        color="#4C1D95" if is_manual_override else ("#7F1D1D" if has_warn else "#111827"),
        bbox=dict(boxstyle="round,pad=0.45", facecolor=box_bg, edgecolor=box_edge, linewidth=1.3 if (has_warn or is_manual_override) else 1.2),
    )

    if sols:
        ax_info.text(
            0.0,
            0.355,
            "Top Ranked Candidate Solutions",
            transform=ax_info.transAxes,
            va="bottom",
            ha="left",
            fontsize=9.2,
            fontweight="bold",
            color="#1E293B",
        )
        col_labels = ["Rank", "Purity", "Ploidy", "Grid L", "Comb L", "AncImp"]
        cell_text = []
        cell_colors = []
        for s in sols:
            gl = s.get("grid_loss", np.nan)
            cl = s.get("combined_loss", np.nan)
            ai = s.get("anchor_impossible_frac", np.nan)
            is_fb_row = (not np.isfinite(gl)) or (np.isfinite(cl) and float(cl) < 0.0)
            cell_text.append(
                [
                    f"#{int(s['ID'])}",
                    f"{float(s['purity_val']):.3f}",
                    f"{float(s['ploidy_val']):.2f}",
                    "fallback" if is_fb_row else f"{float(gl):.3f}",
                    "fallback" if is_fb_row else (f"{float(cl):.3f}" if np.isfinite(cl) else "—"),
                    f"{float(ai):.2f}" if np.isfinite(ai) else "—",
                ]
            )
            bg = "#FFE4E9" if int(s["ID"]) == 1 else "#FFFFFF"
            cell_colors.append([bg] * len(col_labels))

        tbl = ax_info.table(
            cellText=cell_text,
            colLabels=col_labels,
            cellColours=cell_colors,
            colColours=["#E2E8F0"] * len(col_labels),
            loc="bottom",
            cellLoc="center",
            bbox=[0.0, 0.01, 1.0, 0.33],
        )
        tbl.auto_set_font_size(False)
        tbl.set_fontsize(8.0)
        for (r_i, _c_i), cell in tbl.get_celld().items():
            cell.set_edgecolor("#CBD5E1")
            if r_i == 0 or r_i == 1:
                cell.set_text_props(fontweight="bold")

    pass_suffix = f" [{pass_label}]" if pass_label else ""
    fig.suptitle(
        f"{result['sample_id']}{pass_suffix}  |  Purity: {result['purity']:.3f}  |  "
        f"Ploidy: {result['ploidy']:.2f}  |  Sex: {result['sex']}  |  Method: {fit_method} ({mode_tag})",
        fontsize=11.2,
        fontweight="bold",
        y=0.98,
    )
    fig.subplots_adjust(left=0.06, right=0.98, top=0.88, bottom=0.11)
    out_file = Path(out_path)
    out_file.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_file, dpi=dpi)
    plt.close(fig)


# -----------------------------------------------------------------------------
# Main Estimation Entry Point
# -----------------------------------------------------------------------------

def estimate_sample(
    cns_path: str | Path,
    germline_vcf: str | Path | None = None,
    raw_vcf: str | Path | None = None,
    rg_tumor: str | None = None,
    rg_normal: str | None = None,
    sample_id: str = "tumor",
    min_ploidy: float = 1.60,
    max_ploidy: float = 6.00,
    min_purity: float = 0.14,
    max_purity: float = 1.00,
    anchor_genes_path: str | Path | None = None,
    genome: str = "hg19",
    high_purity_threshold: float = 0.65,
    grid_plot_path: str | Path | None = None,
    pass_label: str | None = None,
    recenter_baf: bool = False,
    manual_purity: float | None = None,
    manual_ploidy: float | None = None,
) -> dict[str, Any]:
    """Run full purity/ploidy estimation with detailed stage-by-stage timing profile."""
    timings: dict[str, float] = {}
    t_total0 = time.perf_counter()

    # 1. Load autosomal CNS segments & detect sex
    t0 = time.perf_counter()
    auto_df, sex = load_cns_segments(cns_path)
    timings["load_cns_s"] = time.perf_counter() - t0

    # 2. Load germline hetSNPs & compute unbiased Beta-Binomial BAF profiles
    t0 = time.perf_counter()
    baf_info, germline_sites = load_germline_snps_and_baf_profiles(
        auto_df, germline_vcf, rg_tumor
    )
    sex = _refine_sex_with_germline_vcf(
        sex,
        auto_df.attrs.get("sex_metrics", {}),
        baf_info,
        len(germline_sites),
    )
    timings["germline_baf_s"] = time.perf_counter() - t0

    # 3. 2D (purity, ploidy) grid search + basin-diverse local refinement
    t0 = time.perf_counter()
    grid_res = run_2d_grid_search(
        auto_df, baf_info,
        min_ploidy=min_ploidy, max_ploidy=max_ploidy,
        min_purity=min_purity, max_purity=max_purity,
    )
    timings["grid_search_s"] = time.perf_counter() - t0

    # 4. Somatic SNV + curated anchor-gene parsing + clonal peak fit + optima tie-breaking
    t0 = time.perf_counter()
    is_to = not bool(rg_normal)
    anchor_idx = load_anchor_intervals(anchor_genes_path, genome=genome, is_tumor_only=is_to)
    snv_df, anchor_df = load_somatic_snvs(
        raw_vcf,
        rg_tumor,
        rg_normal,
        grid_res["sub_df"],
        germline_sites,
        anchor_idx=anchor_idx,
        bias_b=float(baf_info.get("recenter_bias_b", 1.0)),
    )
    timings["load_somatic_vcf_s"] = time.perf_counter() - t0

    grid_top = min(grid_res["solutions"], key=lambda s: s["grid_loss"]) if grid_res["solutions"] else None

    t0 = time.perf_counter()
    l2_med = float(np.median(grid_res["log2_norm"]))
    neutral_mask = (np.abs(grid_res["log2_norm"] - l2_med) < 0.14) & (
        (~grid_res["has_baf"]) | (grid_res["baf_mle"] < 0.56)
    )
    som_peak = fit_somatic_clonal_peak(
        snv_df, neutral_mask, baf_info["mu_ref"], baf_info["m_conc"], is_tumor_only=is_to
    )
    som_peak["is_subclonal"] = _is_subclonal_low_vaf_peak(
        som_peak, snv_df, anchor_df, neutral_mask, is_tumor_only=is_to
    )
    add_somatic_guided_diploid_candidate(
        grid_res, som_peak, min_ploidy=min_ploidy, min_purity=min_purity, max_purity=max_purity
    )
    add_anchor_guided_candidates(
        grid_res, anchor_df, neutral_mask,
        min_ploidy=min_ploidy, max_ploidy=max_ploidy,
        min_purity=min_purity, max_purity=max_purity,
    )
    score_solutions_with_somatic_snvs(
        grid_res["solutions"],
        snv_df,
        anchor_df,
        neutral_mask,
        som_peak,
        baf_info["mu_ref"],
        baf_info["m_conc"],
        is_tumor_only=is_to,
    )
    timings["somatic_fit_s"] = time.perf_counter() - t0

    solutions = sorted(grid_res["solutions"], key=lambda s: s["combined_loss"])

    ab_any = grid_res["aberrant_any_frac"]
    ab_cn = grid_res["aberrant_cn_frac"]
    ab_baf = grid_res["aberrant_baf_frac"]
    valley_w = grid_res["purity_valley_width"]

    neut_idx = set(np.where(neutral_mask)[0].tolist())
    neut_anchor = anchor_df[anchor_df["seg_idx"].isin(neut_idx)] if not anchor_df.empty else anchor_df

    if manual_purity is not None or manual_ploidy is not None:
        # Pin #1 to the user's explicit manual override while preserving #2-#5 automated candidates
        p_man = float(manual_purity) if manual_purity is not None else float(solutions[0]["purity"])
        psi_man = float(manual_ploidy) if manual_ploidy is not None else float(solutions[0]["ploidy"])
        fl_m, det_m = _eval_grid_batch(
            np.array([p_man]),
            np.array([psi_man]),
            grid_res["log2_norm"],
            grid_res["r_norm"],
            grid_res["w_seg"],
            grid_res["baf_mle"],
            grid_res["has_baf"],
            grid_res["baf_rel_w"],
            grid_res["ll_curves"],
            grid_res["ll_max"],
            sigma_logr=grid_res["sigma_logr"],
            logr_offset=0.0,
        )
        man_sol = {
            "purity": round(p_man, 4),
            "ploidy": round(psi_man, 4),
            "grid_ploidy": round(psi_man, 4),
            "logr_offset": 0.0,
            "grid_loss": float(fl_m[0]),
            "data_loss": float(det_m["data_loss"][0]),
            "homdel_frac": float(det_m["homdel_frac"][0]),
            "wgd_major2_frac": float(det_m["wgd_major2_frac"][0]),
            "seg_C": det_m["best_C"][0],
            "seg_M": det_m["best_M"][0],
            "seg_m": det_m["best_m"][0],
        }
        score_solutions_with_somatic_snvs(
            [man_sol],
            snv_df,
            anchor_df,
            neutral_mask,
            som_peak,
            baf_info["mu_ref"],
            baf_info["m_conc"],
            is_tumor_only=is_to,
        )
        solutions.insert(0, man_sol)
        fit_method = "MANUAL_OVERRIDE"
        final_purity = p_man
        final_ploidy = psi_man
    elif (ab_any < 0.04) or (ab_any < 0.08 and valley_w > 0.35):
        _use_to_anchor = False
        _to_anc_med = np.nan
        if is_to and len(neut_anchor) >= 3:
            _nv = neut_anchor["vaf"].to_numpy(dtype=float)
            _nv = _nv[np.isfinite(_nv)]
            if _nv.size >= 3:
                _to_anc_med = float(np.median(_nv))
                _to_anc_iqr = float(np.percentile(_nv, 75) - np.percentile(_nv, 25))
                if _to_anc_iqr <= 0.15 and (
                    (not som_peak["valid"])
                    or bool(som_peak.get("is_subclonal"))
                    or (
                        float(som_peak["purity"]) >= 0.68
                        and 2.0 * _to_anc_med < float(som_peak["purity"]) - 0.12
                    )
                ):
                    _use_to_anchor = True

        if _use_to_anchor:
            # Silent tumor-only genome: prefer tight curated driver-gene median VAF
            # when unsupervised SomPeak is absent, subclonal, or sits in the private-germline zone
            fit_method = "DRIVER_ANCHOR"
            final_purity = float(np.clip(2.0 * _to_anc_med, min_purity, max_purity))
            final_ploidy = 2.0
            solutions.insert(
                0,
                {
                    "purity": round(final_purity, 4),
                    "ploidy": final_ploidy,
                    "grid_ploidy": 2.0,
                    "logr_offset": 0.0,
                    "grid_loss": np.nan,
                    "data_loss": np.nan,
                    "somatic_nll": np.nan,
                    "somatic_impossible_frac": 0.0,
                    "somatic_peak_pen": 0.0,
                    "anchor_nll": np.nan,
                    "anchor_impossible_frac": 0.0,
                    "combined_loss": -1.0,
                    "homdel_frac": 0.0,
                    "wgd_major2_frac": 0.0,
                },
            )
        elif som_peak["valid"] and (not bool(som_peak.get("is_subclonal"))):
            fit_method = "SOMATIC_PEAK"
            final_purity = float(np.clip(som_peak["purity"], min_purity, max_purity))
            final_ploidy = 2.0
            solutions.insert(
                0,
                {
                    "purity": final_purity,
                    "ploidy": final_ploidy,
                    "grid_ploidy": 2.0,
                    "logr_offset": 0.0,
                    "grid_loss": np.nan,
                    "data_loss": np.nan,
                    "somatic_nll": np.nan,
                    "somatic_impossible_frac": 0.0,
                    "somatic_peak_pen": 0.0,
                    "anchor_nll": np.nan,
                    "anchor_impossible_frac": 0.0,
                    "combined_loss": -1.0,
                    "homdel_frac": 0.0,
                    "wgd_major2_frac": 0.0,
                },
            )
        elif len(neut_anchor) >= 2:
            # Silent-genome curated driver-gene VAF rescue when genome-wide somatic peak failed
            fit_method = "DRIVER_ANCHOR"
            v_anc = float(np.percentile(neut_anchor["vaf"].to_numpy(dtype=float), 75))
            final_purity = float(np.clip(2.0 * v_anc, min_purity, max_purity))
            final_ploidy = 2.0
            solutions.insert(
                0,
                {
                    "purity": round(final_purity, 4),
                    "ploidy": final_ploidy,
                    "grid_ploidy": 2.0,
                    "logr_offset": 0.0,
                    "grid_loss": np.nan,
                    "data_loss": np.nan,
                    "somatic_nll": np.nan,
                    "somatic_impossible_frac": 0.0,
                    "somatic_peak_pen": 0.0,
                    "anchor_nll": np.nan,
                    "anchor_impossible_frac": 0.0,
                    "combined_loss": -1.0,
                    "homdel_frac": 0.0,
                    "wgd_major2_frac": 0.0,
                },
            )
        else:
            fit_method = "UNIDENTIFIABLE_SILENT" if ab_any < 0.02 else "LOW_ABERRATION_GRID"
            final_purity = solutions[0]["purity"] if solutions else 0.5
            final_ploidy = 2.0 if fit_method == "UNIDENTIFIABLE_SILENT" else solutions[0]["ploidy"]
    else:
        final_purity = solutions[0]["purity"]
        final_ploidy = solutions[0]["ploidy"]
        if ab_cn < 0.04 and ab_baf >= 0.04:
            fit_method = "CNLOH_ONLY"
        elif (
            (len(snv_df) >= 10 or len(anchor_df) >= 1)
            and grid_top is not None
            and (
                abs(final_purity - grid_top["purity"]) >= 0.06
                or abs(final_ploidy - grid_top["ploidy"]) >= 0.35
            )
        ):
            fit_method = "CN_BAF_GRID+SOMATIC"
        else:
            fit_method = "CN_BAF_GRID"

    timings["total_s"] = time.perf_counter() - t_total0

    # Post-refinement deduplication so converged duplicate basins never occupy #1 & #2
    dedup_solutions: list[dict[str, Any]] = []
    for s in solutions:
        sp = float(s["purity"])
        spsi = float(s["ploidy"])
        if any(
            abs(sp - float(k["purity"])) < 0.02 and abs(spsi - float(k["ploidy"])) < 0.08
            for k in dedup_solutions
        ):
            continue
        dedup_solutions.append(s)

    clean_solutions = []
    for rank, s in enumerate(dedup_solutions[:5], start=1):
        clean_solutions.append(
            {
                "ID": rank,
                "ploidy_val": round(float(s["ploidy"]), 3),
                "purity_val": round(float(s["purity"]), 3),
                "grid_loss": round(float(s["grid_loss"]), 4) if np.isfinite(s.get("grid_loss", np.nan)) else np.nan,
                "combined_loss": round(float(s["combined_loss"]), 4) if np.isfinite(s.get("combined_loss", np.nan)) else np.nan,
                "somatic_nll": s.get("somatic_nll", np.nan),
                "somatic_peak_pen": s.get("somatic_peak_pen", np.nan),
                "somatic_impossible_frac": s.get("somatic_impossible_frac", np.nan),
                "anchor_nll": s.get("anchor_nll", np.nan),
                "anchor_impossible_frac": s.get("anchor_impossible_frac", np.nan),
                "homdel_frac": round(float(s.get("homdel_frac", 0.0)), 4),
                "logr_offset": s.get("logr_offset", 0.0),
            }
        )

    top_anc_imp = float(solutions[0].get("anchor_impossible_frac", 0.0)) if solutions else 0.0
    # Effective tumor DNA fraction f_DNA = p*psi / (p*psi + 2*(1-p)) governs BAF band
    # positions (equals purity for diploid, and catches WGD CN-LOH clipping at p=0.55).
    _fdna_den = float(final_purity) * float(final_ploidy) + 2.0 * (1.0 - float(final_purity))
    tumor_dna_frac = (
        (float(final_purity) * float(final_ploidy) / _fdna_den)
        if _fdna_den > 1e-6
        else float(final_purity)
    )
    # Auto LOH-rescue flag for two-pass tumor-only germline widening (0.05 < AF < 0.95):
    # Fires when f_DNA >= threshold OR when tumor-only somatic peak collapsed
    # into the 0.50 germline peak (`som_peak_valid=False`) while >=5 curated driver anchors
    # show >=30% impossible VAFs under the low-purity solution (clipped-LOH signature).
    hp_by_purity = tumor_dna_frac >= float(high_purity_threshold)
    hp_by_anchor = (
        is_to
        and (not som_peak["valid"])
        and (len(anchor_df) >= 5)
        and (top_anc_imp >= 0.30)
    )
    high_purity_detected = bool(hp_by_purity or hp_by_anchor)
    hp_reason = (
        f"f_DNA={tumor_dna_frac:.2f}>={float(high_purity_threshold):.2f}"
        if hp_by_purity
        else ("anchor_clipped_loh" if hp_by_anchor else "none")
    )

    # Auto-discover optional segmentation stats sidecar written by segmentPSCBS.py
    seg_stats: dict[str, Any] = {}
    cns_dir = Path(cns_path).parent
    for cand_stats in sorted(cns_dir.glob("*_seg_stats.json")):
        try:
            seg_stats = json.loads(cand_stats.read_text())
            break
        except Exception:
            pass
    n_auto_segs = int(len(auto_df))

    # Build actionable QC warnings for the summary plot (reddish box when non-empty)
    qc_warnings: list[str] = []
    if (not recenter_baf) and abs(float(baf_info["mu_ref"]) - 0.50) > 0.035:
        qc_warnings.append(
            f"BAF shifted (mu_ref={baf_info['mu_ref']:.3f}; consider recenter_baf: true)"
        )
    if float(final_ploidy) > 2.60 or float(final_ploidy) < 1.60:
        qc_warnings.append(f"Non-diploid ploidy ({final_ploidy:.2f})")
    if float(final_purity) <= 0.20 and top_anc_imp >= 0.50:
        qc_warnings.append(f"Low purity conflicts w/ anchors (AncImp={top_anc_imp:.2f})")
    if solutions and grid_top is not None:
        sel_gl = float(solutions[0].get("grid_loss", np.nan))
        best_gl = float(grid_top.get("grid_loss", np.nan))
        if np.isfinite(sel_gl) and np.isfinite(best_gl) and best_gl > 0 and sel_gl > 1.5 * best_gl:
            qc_warnings.append(f"Somatic overrode better CN+BAF fit ({sel_gl:.2f} vs {best_gl:.2f})")
    if n_auto_segs > 250 or (n_auto_segs > 170 and (seg_stats.get("targ_diff_sd") or 0.0) >= 0.23):
        qc_warnings.append(f"High seg noise (segs={n_auto_segs})")
    if ab_any < 0.02 or fit_method == "UNIDENTIFIABLE_SILENT":
        qc_warnings.append("Quiet genome (CNV purity unidentifiable)")
    if is_to and tumor_dna_frac >= float(high_purity_threshold) and pass_label and "Pass 2" not in str(pass_label):
        qc_warnings.append(f"High f_DNA={tumor_dna_frac:.2f} (LOH rescue needed)")
    if solutions:
        _sel_hd = float(solutions[0].get("homdel_frac", 0.0) or 0.0)
        _max_hd_mb = 0.0
        _sel_seg_c = solutions[0].get("seg_C")
        if _sel_seg_c is not None and len(_sel_seg_c) == len(grid_res["sub_df"]):
            _hd_mask = np.asarray(_sel_seg_c, dtype=float) == 0.0
            if np.any(_hd_mask):
                _lens = (
                    grid_res["sub_df"]["end"].to_numpy(dtype=float)
                    - grid_res["sub_df"]["start"].to_numpy(dtype=float)
                )
                _max_hd_mb = float(np.max(_lens[_hd_mask])) / 1e6
        if _sel_hd >= 0.02 or _max_hd_mb >= 15.0:
            qc_warnings.append(
                f"Broad HomDel ({100.0 * _sel_hd:.1f}% genome, max {_max_hd_mb:.0f}Mb; check purity/WGD)"
            )

    if not anchor_df.empty:
        _av = anchor_df["vaf"].to_numpy(dtype=float)
        _av = _av[np.isfinite(_av)]
    else:
        _av = np.array([], dtype=float)
    anchor_vaf_min = round(float(np.min(_av)), 4) if _av.size > 0 else None
    anchor_vaf_q25 = round(float(np.percentile(_av, 25)), 4) if _av.size > 0 else None
    anchor_vaf_med = round(float(np.median(_av)), 4) if _av.size > 0 else None
    anchor_vaf_q75 = round(float(np.percentile(_av, 75)), 4) if _av.size > 0 else None
    anchor_vaf_max = round(float(np.max(_av)), 4) if _av.size > 0 else None

    # Build per-anchor-variant diagnostic table with local CN, BAF, and LOH-bias flags
    anchor_diag_rows: list[dict[str, Any]] = []
    if not anchor_df.empty:
        _sub_df = grid_res["sub_df"]
        _log2_arr = grid_res["log2_norm"]
        _baf_arr = grid_res["baf_mle"]
        _has_baf = grid_res["has_baf"]
        _sel = solutions[0] if solutions else {}
        _seg_C = _sel.get("seg_C")
        _seg_M = _sel.get("seg_M")
        _seg_m = _sel.get("seg_m")
        _p_sel = float(final_purity)
        _idx_to_pos = {int(orig_i): pos_i for pos_i, orig_i in enumerate(_sub_df.index.to_numpy())}
        for _, ar in anchor_df.sort_values(["chrom", "pos"]).iterrows():
            s_orig = int(ar["seg_idx"])
            si = _idx_to_pos.get(s_orig, -1)
            s_log2 = round(float(_log2_arr[si]), 4) if si >= 0 else np.nan
            s_has_b = bool(_has_baf[si]) if si >= 0 else False
            s_baf = round(float(_baf_arr[si]), 4) if (si >= 0 and s_has_b) else np.nan
            if si >= 0 and _seg_C is not None and si < len(_seg_C):
                c_tot = int(_seg_C[si])
                c_maj = int(_seg_M[si])
                c_min = int(_seg_m[si])
            else:
                c_tot, c_maj, c_min = 2, 1, 1

            if not s_has_b:
                loh_status = "NO_BAF"
            elif c_min == 0 or (np.isfinite(s_baf) and s_baf >= 0.62 and c_tot <= 2):
                loh_status = "LOH"
            elif c_maj > c_min:
                loh_status = "AI_GAIN"
            else:
                loh_status = "BALANCED"

            denom = _p_sel * max(c_tot, 0) + 2.0 * (1.0 - _p_sel)
            exp_1 = (_p_sel / denom) if denom > 1e-6 else np.nan
            exp_maj = (_p_sel * max(c_maj, 1) / denom) if denom > 1e-6 else np.nan
            v_corr = float(ar["vaf"])
            v_raw = float(ar["raw_vaf"])
            se_v = math.sqrt(max(exp_maj * (1.0 - exp_maj), 0.002) / max(int(ar["dp"]), 1)) if np.isfinite(exp_maj) else 0.05
            impossible = bool(np.isfinite(exp_maj) and v_corr > min(0.98, exp_maj + max(0.06, 2.5 * se_v)))

            notes: list[str] = []
            if loh_status == "LOH":
                notes.append("loh_region")
            elif loh_status == "AI_GAIN":
                notes.append("allelic_imbalance_gain")
            if is_to and abs(v_corr - 0.50) <= 0.08 and _p_sel < 0.70 and loh_status == "BALANCED":
                notes.append("possible_private_germline")
            if int(ar["is_ct_ga"]) == 1 and v_corr < 0.12:
                notes.append("ffpe_ct_ga_low_vaf")
            if impossible:
                notes.append("vaf_exceeds_selected_purity")

            anchor_diag_rows.append(
                {
                    "gene": ar["gene"],
                    "chrom": ar["chrom"],
                    "pos": int(ar["pos"]),
                    "ref": ar["ref"],
                    "alt": ar["alt"],
                    "alt_cnt": int(ar["alt_cnt"]),
                    "dp": int(ar["dp"]),
                    "raw_vaf": round(v_raw, 4),
                    "corr_vaf": round(v_corr, 4),
                    "is_ct_ga": int(ar["is_ct_ga"]),
                    "seg_log2": s_log2,
                    "seg_baf": s_baf,
                    "seg_cn": c_tot,
                    "seg_major": c_maj,
                    "seg_minor": c_min,
                    "loh_status": loh_status,
                    "expected_vaf_1copy": round(float(exp_1), 4) if np.isfinite(exp_1) else np.nan,
                    "expected_vaf_major": round(float(exp_maj), 4) if np.isfinite(exp_maj) else np.nan,
                    "impossible_under_selected": "TRUE" if impossible else "FALSE",
                    "note": ";".join(notes) if notes else "ok",
                }
            )

    result = {
        "sample_id": sample_id,
        "purity": round(float(final_purity), 4),
        "ploidy": round(float(final_ploidy), 4),
        "tumor_dna_frac": round(float(tumor_dna_frac), 4),
        "sex": sex,
        "mode": "TO" if is_to else "TN",
        "fit_method": fit_method,
        "high_purity_detected": high_purity_detected,
        "high_purity_reason": hp_reason,
        "n_auto_segs": n_auto_segs,
        "seg_stats": seg_stats,
        "qc_warnings": qc_warnings,
        "aberrant_cn_frac": round(ab_cn, 4),
        "aberrant_baf_frac": round(ab_baf, 4),
        "aberrant_any_frac": round(ab_any, 4),
        "purity_valley_width": round(valley_w, 4),
        "mu_ref": round(baf_info["mu_ref"], 4),
        "m_conc": round(baf_info["m_conc"], 1),
        "sigma_logr": round(grid_res["sigma_logr"], 4),
        "n_germline_snps": int(np.sum(baf_info["n_snps"])),
        "n_somatic_snvs": int(len(snv_df)),
        "n_anchor_variants": int(len(anchor_df)),
        "n_anchor_genes": int(anchor_df["gene"].nunique()) if not anchor_df.empty else 0,
        "anchor_vaf_min": anchor_vaf_min,
        "anchor_vaf_q25": anchor_vaf_q25,
        "anchor_vaf_med": anchor_vaf_med,
        "anchor_vaf_q75": anchor_vaf_q75,
        "anchor_vaf_max": anchor_vaf_max,
        "somatic_peak_valid": som_peak["valid"],
        "somatic_peak_purity": som_peak["purity"],
        "somatic_peak_dbic": som_peak["delta_bic"],
        "somatic_peak_n_clonal": som_peak["n_clonal_snvs"],
        "somatic_ffpe_consistent": som_peak["ffpe_consistent"],
        "solutions": clean_solutions,
        "anchor_variants": anchor_diag_rows,
        "timings": {k: round(v, 5) for k, v in timings.items()},
    }

    if grid_plot_path:
        tp0 = time.perf_counter()
        plot_2d_grid_search(grid_res, result, grid_plot_path, pass_label=pass_label)
        timings["grid_plot_s"] = time.perf_counter() - tp0
        timings["total_s"] = time.perf_counter() - t_total0
        result["timings"] = {k: round(v, 5) for k, v in timings.items()}

    return result


def write_outputs(result: dict[str, Any], out_prefix: str | Path, write_profile: bool = False) -> None:
    prefix = Path(out_prefix)
    prefix.parent.mkdir(parents=True, exist_ok=True)

    csv_path = Path(f"{prefix}.csv")
    flagged = result["fit_method"] in ("UNIDENTIFIABLE_SILENT", "LOW_ABERRATION_GRID")
    hp_det = bool(result.get("high_purity_detected", False))
    hp_reason = result.get("high_purity_reason", "none")
    manual_rev = "TRUE" if bool(result.get("qc_warnings")) else "FALSE"
    with open(csv_path, "wt", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["Sampleid", "Purity", "Ploidy", "Sex", "FitMethod", "Flagged", "HighPurityDetected", "Comment"])
        w.writerow(
            [
                result["sample_id"],
                result["purity"],
                result["ploidy"],
                result["sex"],
                result["fit_method"],
                "TRUE" if flagged else "FALSE",
                "TRUE" if hp_det else "FALSE",
                f"aberrant={result['aberrant_any_frac']:.2f};valley={result['purity_valley_width']:.2f};hp_reason={hp_reason};manual_review={manual_rev}",
            ]
        )

    sol_path = Path(f"{prefix}_solutions.tsv")
    pd.DataFrame(result["solutions"]).to_csv(sol_path, sep="\t", index=False)

    anc_cols = [
        "gene", "chrom", "pos", "ref", "alt", "alt_cnt", "dp", "raw_vaf", "corr_vaf",
        "is_ct_ga", "seg_log2", "seg_baf", "seg_cn", "seg_major", "seg_minor",
        "loh_status", "expected_vaf_1copy", "expected_vaf_major",
        "impossible_under_selected", "note",
    ]
    anc_path = Path(f"{prefix}_anchor_variants.tsv")
    pd.DataFrame(result.get("anchor_variants", []), columns=anc_cols).to_csv(
        anc_path, sep="\t", index=False
    )

    if write_profile:
        prof_path = Path(f"{prefix}_profile.json")
        prof_path.write_text(json.dumps(result, indent=2, default=str))


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Fast joint CN+BAF 2D grid + somatic-VAF purity & ploidy estimator."
    )
    parser.add_argument("--cns", required=True, help="CNVkit segmented .cns file (e.g. filterchrom.cns)")
    parser.add_argument("--germline-vcf", default=None, help="Filtered germline hetSNP VCF (germline.vcf)")
    parser.add_argument("--vcf", default=None, help="Combined somatic+germline VCF (for somatic clonal peak)")
    parser.add_argument("--rg-tumor", default=None, help="Tumor sample column name in VCF header")
    parser.add_argument("--rg-normal", default=None, help="Matched normal column name in VCF (omit for tumor-only)")
    parser.add_argument("--min-ploidy", type=float, default=1.60, help="Minimum candidate ploidy [default: 1.60]")
    parser.add_argument("--max-ploidy", type=float, default=6.00, help="Maximum candidate ploidy [default: 6.00]")
    parser.add_argument("--min-purity", type=float, default=0.14, help="Minimum candidate purity [default: 0.14]")
    parser.add_argument("--max-purity", type=float, default=1.00, help="Maximum candidate purity [default: 1.00]")
    parser.add_argument(
        "--anchor-genes",
        default=None,
        help="Optional curated driver-gene coordinates TSV/BED (e.g. referenceFiles/DLBCL_genes.tsv)",
    )
    parser.add_argument("--genome", default="hg19", help="Genome build for anchor-gene filtering (hg19|hg38) [default: hg19]")
    parser.add_argument(
        "--high-purity-threshold",
        type=float,
        default=0.65,
        help="Tumor DNA fraction f_DNA cutoff setting HighPurityDetected=TRUE in CSV [default: 0.65]",
    )
    parser.add_argument(
        "--recenter-baf",
        action="store_true",
        help="Indicate recenter_baf was enabled in filterGermline (suppresses uncentered-BAF warning).",
    )
    parser.add_argument(
        "--manual-purity",
        type=float,
        default=None,
        help="Optional user-specified manual purity override (pins #1 as MANUAL_OVERRIDE while keeping #2-#5).",
    )
    parser.add_argument(
        "--manual-ploidy",
        type=float,
        default=None,
        help="Optional user-specified manual ploidy override (pins #1 as MANUAL_OVERRIDE while keeping #2-#5).",
    )
    parser.add_argument("--sampleid", default="tumor", help="Sample ID for output CSV")
    parser.add_argument("--out", required=True, help="Output prefix (writes <out>.csv and <out>_solutions.tsv)")
    parser.add_argument(
        "--grid-plot",
        default=None,
        help="Optional output PNG path for the 2D (ploidy, purity) grid-search heatmap with top match dots",
    )
    parser.add_argument(
        "--pass-label",
        default=None,
        help="Optional label shown in the 2D grid plot title (e.g. 'Pass 1' or 'Pass 2 High-Purity')",
    )
    parser.add_argument("--profile", action="store_true", help="Also write <out>_profile.json with timing breakdown")
    args = parser.parse_args()

    res = estimate_sample(
        cns_path=args.cns,
        germline_vcf=args.germline_vcf,
        raw_vcf=args.vcf,
        rg_tumor=args.rg_tumor,
        rg_normal=args.rg_normal,
        sample_id=args.sampleid,
        min_ploidy=args.min_ploidy,
        max_ploidy=args.max_ploidy,
        min_purity=args.min_purity,
        max_purity=args.max_purity,
        anchor_genes_path=args.anchor_genes,
        genome=args.genome,
        high_purity_threshold=args.high_purity_threshold,
        grid_plot_path=args.grid_plot,
        pass_label=args.pass_label,
        recenter_baf=args.recenter_baf,
        manual_purity=args.manual_purity,
        manual_ploidy=args.manual_ploidy,
    )
    write_outputs(res, args.out, write_profile=args.profile)
    t = res["timings"]
    gp_str = f", plot={t['grid_plot_s']:.3f}s" if "grid_plot_s" in t else ""
    print(
        f"[{res['sample_id']}] purity={res['purity']:.3f}, ploidy={res['ploidy']:.2f}, "
        f"sex={res['sex']}, method={res['fit_method']}, anchor_vars={res['n_anchor_variants']} "
        f"(total={t['total_s']:.3f}s: cns={t['load_cns_s']:.3f}s, "
        f"germ_baf={t['germline_baf_s']:.3f}s, grid={t['grid_search_s']:.3f}s, "
        f"som_vcf={t['load_somatic_vcf_s']:.3f}s, som_fit={t['somatic_fit_s']:.3f}s{gp_str})"
    )


if __name__ == "__main__":
    main()
