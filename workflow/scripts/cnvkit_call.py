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
from scipy.special import betainc, betaln, gammaln
from skgenome import tabio

from cnvlib import segfilters
from cnvlib.cmdutil import load_het_snps, read_cna, verify_sample_sex
from cnvlib.cnary import CopyNumArray
from cnvlib.vary import VariantArray


def _weighted_median_col(sub_df: DataFrame, col: str, use_length: bool = False) -> float | None:
    """Compute probe- or length-weighted median of `col` in a segment DataFrame."""
    if sub_df.empty or col not in sub_df.columns:
        return None
    vals = sub_df[col].to_numpy(dtype=float)
    if (not use_length) and ("probes" in sub_df.columns):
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

    Accounts for short-fragment FFPE cross-mapping from chrX onto chrY X-transposed
    region (XTR, <6.5 Mb) and gametolog baits by computing both probe-weighted chrY/auto
    (`yr_probe`) and length-weighted unique male-specific Y (MSY, 6.5-56.8 Mb) chrY/auto
    (`yr_msy_len`). Never requires an external FFPE flag:
      - Tier 1 (strong symmetric VCF diploid-X: >=25 non-PAR chrX hetSNPs, >=8 each side,
        minor-side fraction >=0.25): requires min(yr_probe, yr_msy_len) <= 0.06,
        yr_probe <= 0.15, and chrX/auto >= 0.40 (handles female somatic chrX loss).
      - Tier 2 (moderate VCF diploid-X: >=10 non-PAR chrX hetSNPs, >=3 each side):
        requires min(yr_probe, yr_msy_len) <= 0.03 and chrX/auto >= 0.55.
      - Tier 3 (VCF-free fallback): strict yr_probe <= 0.03 and chrX/auto >= 0.75.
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

    ad = _weighted_median_col(auto_df, "depth", use_length=False)
    xd = _weighted_median_col(x_df, "depth", use_length=False)
    yd = _weighted_median_col(y_df, "depth", use_length=False)
    if ad is None or ad <= 0.0 or yd is None:
        logging.info("Leaving chrY unclamped: insufficient autosomal/chrY depth to confirm female sex.")
        return False

    yr_probe = yd / ad
    xr = (xd / ad) if (xd is not None) else None

    # Unique MSY length-weighted depth ratio avoids X-homologous bait cross-mapping (Yp11.2 XTR)
    ad_len = _weighted_median_col(auto_df, "depth", use_length=True)
    y_msy_df = y_df[(y_df["start"] >= 6_500_000) & (y_df["end"] <= 56_800_000)]
    yd_msy_len = _weighted_median_col(
        y_msy_df if not y_msy_df.empty else y_df, "depth", use_length=True
    )
    yr_msy_len = (
        (yd_msy_len / ad_len)
        if (ad_len is not None and ad_len > 0.0 and yd_msy_len is not None)
        else yr_probe
    )
    yr_eff = min(yr_probe, yr_msy_len)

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

        min_side_frac = (min(n_lo, n_hi) / n_x_het) if n_x_het > 0 else 0.0
        strong_vcf_xx = (n_x_het >= 25) and (n_lo >= 8) and (n_hi >= 8) and (min_side_frac >= 0.25)
        mod_vcf_xx = (n_x_het >= 10) and (n_lo >= 3) and (n_hi >= 3)

        if strong_vcf_xx and yr_eff <= 0.06 and yr_probe <= 0.15 and (xr is None or xr >= 0.40):
            logging.info(
                "Clamping chrY to 0 copies for high-confidence female "
                "(yr_probe=%.4f, yr_msy_len=%.4f, chrX/auto=%s, non-PAR chrX hetSNPs=%d [%d<0.5, %d>0.5]).",
                yr_probe,
                yr_msy_len,
                f"{xr:.3f}" if xr is not None else "NA",
                n_x_het,
                n_lo,
                n_hi,
            )
            return True

        if mod_vcf_xx and yr_eff <= 0.03 and (xr is None or xr >= 0.55):
            logging.info(
                "Clamping chrY to 0 copies for high-confidence female "
                "(yr_probe=%.4f, yr_msy_len=%.4f, chrX/auto=%s, non-PAR chrX hetSNPs=%d [%d<0.5, %d>0.5]).",
                yr_probe,
                yr_msy_len,
                f"{xr:.3f}" if xr is not None else "NA",
                n_x_het,
                n_lo,
                n_hi,
            )
            return True

        logging.info(
            "Leaving chrY unclamped: sex not 100%% confirmed female "
            "(yr_probe=%.4f, yr_msy_len=%.4f, chrX/auto=%s, non-PAR chrX hetSNPs=%d [%d<0.5, %d>0.5]).",
            yr_probe,
            yr_msy_len,
            f"{xr:.3f}" if xr is not None else "NA",
            n_x_het,
            n_lo,
            n_hi,
        )
        return False

    # VCF-free fallback: strict probe-weighted chrY floor + unambiguous diploid chrX depth
    if yr_probe <= 0.03 and xr is not None and xr >= 0.75:
        logging.info(
            "Clamping chrY to 0 copies for high-confidence female (VCF-free: chrY/auto=%.4f, chrX/auto=%.3f).",
            yr_probe,
            xr,
        )
        return True

    logging.info(
        "Leaving chrY unclamped: VCF-free sex not 100%% confirmed female (chrY/auto=%.4f, chrX/auto=%s).",
        yr_probe,
        f"{xr:.3f}" if xr is not None else "NA",
    )
    return False


_SUBCLONAL_CCF_GRID = np.round(np.arange(0.20, 0.801, 0.05), 3)


def _robust_sym_betabinom_ll(
    k: ndarray,
    n: ndarray,
    b_pred: ndarray,
    mu_ref: float,
    m_conc: float,
    eps_out: float = 0.05,
    af_lo: float = 0.0,
    af_hi: float = 1.0,
    return_per_snp: bool = False,
) -> ndarray:
    """Outlier-resistant, AF-window-truncated symmetric Beta-Binomial log-likelihood.

    Models per-SNP alt counts as:
        (1 - eps_out) * BB_sym_trunc(k | n, b_pred, mu_ref, m_conc) + eps_out * Unif_trunc(k | n)
    protecting BAF subclonal tests against somatic/artifact outlier SNPs and germline AF
    window clipping in tumor-only FFPE cohorts.
    """
    shift = mu_ref - 0.5
    q_hi = np.clip(b_pred + shift, 0.005, 0.995)[None, :]
    q_lo = np.clip((1.0 - b_pred) + shift, 0.005, 0.995)[None, :]
    a_hi, b_hi = q_hi * m_conc, (1.0 - q_hi) * m_conc
    a_lo, b_lo = q_lo * m_conc, (1.0 - q_lo) * m_conc

    k2 = k[:, None]
    n2 = n[:, None]
    log_comb = gammaln(n2 + 1.0) - gammaln(k2 + 1.0) - gammaln(n2 - k2 + 1.0)
    lp_hi = log_comb + betaln(k2 + a_hi, (n2 - k2) + b_hi) - betaln(a_hi, b_hi)
    lp_lo = log_comb + betaln(k2 + a_lo, (n2 - k2) + b_lo) - betaln(a_lo, b_lo)
    mx = np.maximum(lp_hi, lp_lo)
    log_bb = mx + np.log(0.5 * np.exp(lp_hi - mx) + 0.5 * np.exp(lp_lo - mx))

    n_valid_k = np.maximum(1.0, np.floor(af_hi * n2) - np.ceil(af_lo * n2) + 1.0)
    log_unif = -np.log(n_valid_k)

    if af_lo > 0.0 or af_hi < 1.0:
        m_eff = np.maximum(2.0, n2 * (m_conc + 1.0) / (n2 + m_conc) - 1.0)
        p_in_hi = np.clip(
            betainc(q_hi * m_eff, (1.0 - q_hi) * m_eff, af_hi)
            - betainc(q_hi * m_eff, (1.0 - q_hi) * m_eff, af_lo),
            1e-4,
            1.0,
        )
        p_in_lo = np.clip(
            betainc(q_lo * m_eff, (1.0 - q_lo) * m_eff, af_hi)
            - betainc(q_lo * m_eff, (1.0 - q_lo) * m_eff, af_lo),
            1e-4,
            1.0,
        )
        p_in = np.clip(0.5 * (p_in_hi + p_in_lo), 1e-4, 1.0)
        log_bb = log_bb - np.log(p_in)

    e = float(np.clip(eps_out, 0.01, 0.25))
    t1 = log_bb + math.log(1.0 - e)
    t2 = log_unif + math.log(e)
    m2 = np.maximum(t1, t2)
    log_rob = m2 + np.log(np.exp(t1 - m2) + np.exp(t2 - m2))
    if return_per_snp:
        return log_rob
    return np.sum(log_rob, axis=0)


def _bimodal_breakpoint_ll(
    k: ndarray,
    n: ndarray,
    b_alt: float,
    mu_ref: float,
    m_conc: float,
    eps_out: float,
    af_lo: float,
    af_hi: float,
) -> float:
    """Null log-likelihood of a missed breakpoint merging diploid (0.50) and clonal LOH."""
    per_snp = _robust_sym_betabinom_ll(
        k, n, np.array([0.50, b_alt]), mu_ref, m_conc, eps_out, af_lo, af_hi, return_per_snp=True
    )
    ll0 = per_snp[:, 0]
    ll1 = per_snp[:, 1]
    best = -np.inf
    for w in (0.25, 0.50, 0.75):
        t0 = ll0 + math.log(1.0 - w)
        t1 = ll1 + math.log(w)
        mx = np.maximum(t0, t1)
        tot = float(np.sum(mx + np.log(np.exp(t0 - mx) + np.exp(t1 - mx))))
        if tot > best:
            best = tot
    return best


def _subclonal_candidate_transitions(
    c_int: int, ploidy_int: int, cn_exact_val: float
) -> list[tuple[tuple[int, int], tuple[int, int], str]]:
    """Return biologically identifiable baseline-anchored 2-state subclonal transitions.

    Excludes unidentifiable LOH-to-LOH upward transitions `(M, 0) -> (M+1, 0)` where
    minor allele is 0 in both states and BAF barely changes.
    """
    bM = max(1, (ploidy_int + 1) // 2)
    bm = max(0, ploidy_int - bM)
    cands: list[tuple[tuple[int, int], tuple[int, int], str]] = []
    if bm >= 1:
        cands.append(((bM, bm), (bM, bm - 1), "subclonal_loss"))
        cands.append(((bM, bm), (bM + 1, bm - 1), "subclonal_cnloh"))
    cands.append(((bM, bm), (bM + 1, bm), "subclonal_gain"))
    if ploidy_int >= 3 and bm >= 2:
        cands.append(((bM, bm), (bM - 1, bm - 1), "subclonal_loss"))
        cands.append(((bM, bm), (bM, 0), "subclonal_loss"))
    if c_int <= 1 and cn_exact_val < 0.85:
        cands.append(((1, 0), (0, 0), "subclonal_loss"))

    seen: set[tuple[tuple[int, int], tuple[int, int]]] = set()
    uniq: list[tuple[tuple[int, int], tuple[int, int], str]] = []
    for s0, s1, lab in cands:
        key = (s0, s1)
        if key not in seen and s0 != s1 and s1[0] >= s1[1] >= 0 and s0[0] >= s0[1] >= 0:
            seen.add(key)
            uniq.append((s0, s1, lab))
    return uniq


def _annotate_subclonal_cn(
    outarr: CopyNumArray,
    obs_log2: ndarray,
    absolutes: Series,
    variants: VariantArray | None,
    purity: float,
    ploidy: float,
    diploid_parx_genome: str | None,
    is_tumor_only: bool = False,
) -> None:
    """Append `cn_exact`, `cn_ccf`, `cn_subclonal`, and `cn_clonality` to calibrated CNS.

    Uses the benchmarked BAF-confirmed joint (`log2R` + outlier-resistant truncated
    Beta-Binomial BAF + bimodal missed-breakpoint guard) test on autosomal segments,
    calibrated automatically from each sample's own neutral segments (no FFPE flag needed).
    """
    df = outarr.data
    n_rows = len(df)
    ce_arr = absolutes.to_numpy(dtype=float)
    cn_exact_out = np.round(ce_arr, 3)
    cn_ccf_out = np.full(n_rows, np.nan, dtype=float)
    cn_sub_out = np.zeros(n_rows, dtype=bool)
    cn_clon_out = np.full(n_rows, "neutral", dtype=object)

    p = float(purity) if (purity is not None and 0.0 < float(purity) <= 1.0) else 1.0
    psi = float(ploidy)
    psi_int = max(1, int(round(psi)))
    d_auto = p * psi + 2.0 * (1.0 - p)

    auto_mask = ~(
        outarr.chr_x_filter(None).to_numpy(dtype=bool)
        | outarr.chr_y_filter(None).to_numpy(dtype=bool)
    )
    cn_arr = df["cn"].fillna(psi_int).to_numpy(dtype=int)
    cn2_arr = df["cn2"].to_numpy(dtype=float) if "cn2" in df.columns else np.full(n_rows, np.nan)
    probes_arr = df["probes"].fillna(0).to_numpy(dtype=float) if "probes" in df.columns else np.zeros(n_rows)

    # Set default clonality labels before statistical subclonal testing
    for i in range(n_rows):
        if not auto_mask[i]:
            cn_clon_out[i] = "sex_chr"
            continue
        if p < 0.30:
            cn_clon_out[i] = "unpowered"
            continue
        is_cnloh_clonal = (cn_arr[i] == psi_int) and np.isfinite(cn2_arr[i]) and (cn2_arr[i] == 0.0)
        if cn_arr[i] != psi_int or is_cnloh_clonal:
            cn_clon_out[i] = "clonal"
            cn_ccf_out[i] = 1.0
        else:
            cn_clon_out[i] = "neutral"

    if p < 0.30 or variants is None or len(variants) == 0:
        outarr["cn_exact"] = cn_exact_out
        outarr["cn_ccf"] = cn_ccf_out
        outarr["cn_subclonal"] = cn_sub_out
        outarr["cn_clonality"] = cn_clon_out
        return

    # Map per-SNP (alt_count, depth) from loaded VariantArray onto autosomal segments
    vdf = variants.data
    if "depth" not in vdf.columns or ("alt_count" not in vdf.columns and "alt_freq" not in vdf.columns):
        outarr["cn_exact"] = cn_exact_out
        outarr["cn_ccf"] = cn_ccf_out
        outarr["cn_subclonal"] = cn_sub_out
        outarr["cn_clonality"] = cn_clon_out
        return

    vd = vdf["depth"].to_numpy(dtype=float)
    if "alt_count" in vdf.columns:
        va = vdf["alt_count"].to_numpy(dtype=float)
    else:
        va = np.rint(vdf["alt_freq"].to_numpy(dtype=float) * vd)
    v_ok = np.isfinite(vd) & np.isfinite(va) & (vd >= 15.0) & (va >= 0.0) & (va <= vd)
    v_sub = vdf.loc[v_ok]
    va = va[v_ok]
    vd = vd[v_ok]

    af_lo, af_hi = 0.0, 1.0
    if is_tumor_only and len(va) >= 50:
        all_af = va / vd
        q_lo = float(np.percentile(all_af, 0.5))
        q_hi = float(np.percentile(all_af, 99.5))
        min_af = float(np.min(all_af))
        max_af = float(np.max(all_af))
        af_lo = 0.15 if (q_lo >= 0.135 and min_af >= 0.10) else (0.05 if q_lo >= 0.04 else 0.0)
        af_hi = 0.85 if (q_hi <= 0.865 and max_af <= 0.90) else (0.95 if q_hi <= 0.96 else 1.0)

    v_ch = v_sub["chromosome"].astype(str).str.replace(r"^chr", "", case=False, regex=True).str.upper().to_numpy()
    v_pos = v_sub["start"].to_numpy(dtype=np.int64)
    s_ch = df["chromosome"].astype(str).str.replace(r"^chr", "", case=False, regex=True).str.upper().to_numpy()
    s_start = df["start"].to_numpy(dtype=np.int64)
    s_end = df["end"].to_numpy(dtype=np.int64)

    # Index SNPs by normalized chromosome
    v_by_ch: dict[str, tuple[ndarray, ndarray, ndarray]] = {}
    if len(v_ch) > 0:
        v_df_idx = DataFrame({"ch": v_ch, "pos": v_pos, "a": va, "d": vd})
        for ch_k, grp in v_df_idx.groupby("ch", sort=False):
            v_by_ch[str(ch_k)] = (
                grp["pos"].to_numpy(dtype=np.int64),
                grp["a"].to_numpy(dtype=float),
                grp["d"].to_numpy(dtype=float),
            )

    seg_snps: list[tuple[ndarray, ndarray] | None] = [None] * n_rows
    n_snps = np.zeros(n_rows, dtype=int)
    neutral_afs: list[ndarray] = []
    neutral_dps: list[ndarray] = []
    neutral_all_afs: list[ndarray] = []

    auto_indices = np.where(auto_mask)[0]
    seg_by_ch: dict[str, list[int]] = {}
    for idx_i in auto_indices:
        seg_by_ch.setdefault(str(s_ch[idx_i]), []).append(int(idx_i))

    for ch_k, seg_ids_list in seg_by_ch.items():
        s_tup = v_by_ch.get(ch_k)
        if s_tup is None:
            continue
        pos_c, a_c, d_c = s_tup
        seg_ids = np.asarray(seg_ids_list, dtype=int)
        # Ensure segments are sorted by start coordinate for searchsorted
        ord_s = np.argsort(s_start[seg_ids])
        seg_ids = seg_ids[ord_s]
        st_c = s_start[seg_ids]
        en_c = s_end[seg_ids]

        loc = np.searchsorted(st_c, pos_c, side="right") - 1
        valid = (loc >= 0) & (loc < len(st_c))
        safe = np.where(valid, loc, 0)
        in_seg = valid & (pos_c <= en_c[safe])
        if not np.any(in_seg):
            continue
        m_seg = seg_ids[loc[in_seg]]
        m_a = a_c[in_seg]
        m_d = d_c[in_seg]
        ord_m = np.argsort(m_seg, kind="mergesort")
        m_seg, m_a, m_d = m_seg[ord_m], m_a[ord_m], m_d[ord_m]
        uniq, pts = np.unique(m_seg, return_index=True)
        for gid, a_ch, d_ch in zip(uniq, np.split(m_a, pts[1:]), np.split(m_d, pts[1:])):
            n_snps[gid] = len(a_ch)
            if np.isfinite(obs_log2[gid]) and abs(obs_log2[gid]) < 0.12 and len(a_ch) >= 15:
                af_ch = a_ch / d_ch
                mid = (af_ch > 0.25) & (af_ch < 0.75)
                if mid.sum() >= 10 and float(np.median(np.abs(af_ch[mid] - 0.5))) < 0.065:
                    neutral_afs.append(af_ch[mid])
                    neutral_dps.append(d_ch[mid])
                    neutral_all_afs.append(af_ch)
            if len(a_ch) > 250:
                si = np.linspace(0, len(a_ch) - 1, 250, dtype=int)
                a_ch, d_ch = a_ch[si], d_ch[si]
            seg_snps[gid] = (a_ch, d_ch)

    # Calibrate sample mu_ref, m_conc, eps_out, and neutral-segment log2 SD automatically
    mu_ref = 0.49
    m_conc = 60.0
    eps_out = 0.06
    if neutral_afs:
        all_naf = np.concatenate(neutral_afs)
        all_ndp = np.concatenate(neutral_dps)
        all_full = np.concatenate(neutral_all_afs)
        if len(all_naf) >= 30:
            mu_ref = float(np.clip(np.median(all_naf), 0.45, 0.51))
            emp_var = float(np.var(all_naf))
            bin_var = float(np.mean(mu_ref * (1.0 - mu_ref) / np.maximum(all_ndp, 1.0)))
            rho = max(0.0, emp_var - bin_var) / max(mu_ref * (1.0 - mu_ref), 1e-6)
            m_conc = float(np.clip((1.0 - rho) / rho, 15.0, 100.0)) if rho > 1e-4 else 100.0
            tail_frac = float(np.mean((all_full < 0.25) | (all_full > 0.75)))
            eps_out = float(np.clip(tail_frac * 1.5 + 0.03, 0.03, 0.22))

    near_mode = auto_mask & (cn_arr == psi_int) & (probes_arr >= 10) & np.isfinite(obs_log2)
    if np.sum(near_mode) >= 5:
        l2_pred_mode = math.log2(max((p * psi_int + 2.0 * (1.0 - p)) / d_auto, 1e-4))
        resid = obs_log2[near_mode] - l2_pred_mode
        sigma_l2_samp = float(np.clip(1.4826 * np.median(np.abs(resid - np.median(resid))), 0.04, 0.16))
    else:
        sigma_l2_samp = 0.07

    clonal_states = [(C, M, C - M) for C in range(0, 9) for M in range((C + 1) // 2, C + 1)]
    cl_C = np.array([s[0] for s in clonal_states], dtype=float)
    cl_M = np.array([s[1] for s in clonal_states], dtype=float)
    cl_l2 = np.log2(np.maximum((p * cl_C + 2.0 * (1.0 - p)) / d_auto, 1e-4))
    cl_baf = np.where(
        cl_C > 0, (p * cl_M + (1.0 - p)) / np.maximum(p * cl_C + 2.0 * (1.0 - p), 1e-4), 0.5
    )

    counts = {"subclonal_loss": 0, "subclonal_gain": 0, "subclonal_cnloh": 0}
    for i in auto_indices:
        c_i = int(cn_arr[i])
        l2_i = float(obs_log2[i])
        ce_i = float(ce_arr[i])
        pr_i = float(probes_arr[i])
        ns_i = int(n_snps[i])
        if (not np.isfinite(l2_i)) or (not np.isfinite(ce_i)) or c_i > 5 or pr_i < 20 or ns_i < 15 or seg_snps[i] is None:
            continue

        cands = _subclonal_candidate_transitions(c_i, psi_int, ce_i)
        if not cands:
            continue

        k_i, d_i = seg_snps[i]
        af_i = k_i / d_i
        fbaf = 0.5 + np.abs((af_i - (mu_ref - 0.5)) - 0.5)
        med_fbaf = float(np.median(fbaf))

        sigma_l2_seg = math.sqrt(sigma_l2_samp ** 2 + (0.20 / math.sqrt(max(pr_i, 1.0))) ** 2)
        sigma_cn = (math.log(2.0) * (p * max(ce_i, 0.5) + 2.0 * (1.0 - p)) / max(p, 0.05)) * sigma_l2_seg

        ll_cl_l2 = -0.5 * ((l2_i - cl_l2) / sigma_l2_seg) ** 2
        best_cl_l2_only = float(np.max(ll_cl_l2))
        ll_cl_baf = _robust_sym_betabinom_ll(k_i, d_i, cl_baf, mu_ref, m_conc, eps_out, af_lo, af_hi)
        ll_cl_tot = ll_cl_l2 + ll_cl_baf
        best_cl_ll = float(np.max(ll_cl_tot))

        cl_l2_ok = np.abs(l2_i - cl_l2) <= 2.5 * sigma_l2_seg
        if not np.any(cl_l2_ok):
            cl_l2_ok[int(np.argmax(ll_cl_l2))] = True
        best_cl_baf_compat = float(np.max(ll_cl_baf[cl_l2_ok]))

        best_sub_ll = -np.inf
        best_sub_l2 = -np.inf
        best_sub_baf = -np.inf
        best_sub_ccf = np.nan
        best_sub_lab = "none"
        best_b_pred = 0.5
        best_C_pred = float(psi_int)
        best_b_alt_cl = 0.5
        best_s0 = (1, 1)
        best_s1 = (1, 1)

        for (M0, m0), (M1, m1), lab in cands:
            C0, C1 = M0 + m0, M1 + m1
            C_f = (1.0 - _SUBCLONAL_CCF_GRID) * C0 + _SUBCLONAL_CCF_GRID * C1
            M_f = (1.0 - _SUBCLONAL_CCF_GRID) * M0 + _SUBCLONAL_CCF_GRID * M1
            l2_f = np.log2(np.maximum((p * C_f + 2.0 * (1.0 - p)) / d_auto, 1e-4))
            b_f = np.where(
                C_f > 0, (p * M_f + (1.0 - p)) / np.maximum(p * C_f + 2.0 * (1.0 - p), 1e-4), 0.5
            )
            ll_s_l2 = -0.5 * ((l2_i - l2_f) / sigma_l2_seg) ** 2
            ll_s_baf = _robust_sym_betabinom_ll(k_i, d_i, b_f, mu_ref, m_conc, eps_out, af_lo, af_hi)
            ll_s_tot = ll_s_l2 + ll_s_baf
            j = int(np.argmax(ll_s_tot))
            if ll_s_tot[j] > best_sub_ll:
                best_sub_ll = float(ll_s_tot[j])
                best_sub_l2 = float(ll_s_l2[j])
                best_sub_baf = float(ll_s_baf[j])
                best_sub_ccf = float(_SUBCLONAL_CCF_GRID[j])
                best_sub_lab = lab
                best_b_pred = float(b_f[j])
                best_C_pred = float(C_f[j])
                best_b_alt_cl = (
                    float((p * M1 + (1.0 - p)) / max(p * C1 + 2.0 * (1.0 - p), 1e-4)) if C1 > 0 else 0.5
                )
                best_s0 = (M0, m0)
                best_s1 = (M1, m1)

        if not np.isfinite(best_sub_ccf):
            continue

        lrt_tot = max(0.0, 2.0 * (best_sub_ll - best_cl_ll))
        lrt_l2 = max(0.0, 2.0 * (best_sub_l2 - best_cl_l2_only))
        lrt_baf = max(0.0, 2.0 * (best_sub_baf - best_cl_baf_compat))
        ll_bimod = _bimodal_breakpoint_ll(k_i, d_i, best_b_alt_cl, mu_ref, m_conc, eps_out, af_lo, af_hi)
        lrt_unimodal = float(2.0 * (best_sub_baf - ll_bimod))

        cn_err_pred = abs(ce_i - best_C_pred)
        cn_shift_min = min(abs(ce_i - (best_s0[0] + best_s0[1])), abs(ce_i - (best_s1[0] + best_s1[1])))

        if cn_err_pred > max(0.25, 1.5 * sigma_cn):
            continue

        is_sub = False
        if best_sub_lab in ("subclonal_loss", "subclonal_gain"):
            if (
                cn_shift_min >= 0.20
                and lrt_unimodal >= 2.0
                and abs(med_fbaf - best_b_pred) <= 0.07
                and (lrt_baf >= 10.0 or (lrt_tot >= 14.0 and lrt_baf >= 4.0 and lrt_l2 >= 4.0))
            ):
                is_sub = True
        elif best_sub_lab == "subclonal_cnloh":
            if (
                ns_i >= 30
                and lrt_baf >= 18.0
                and lrt_unimodal >= 4.0
                and med_fbaf >= 0.555
                and abs(med_fbaf - best_b_pred) <= 0.055
                and cn_err_pred <= max(0.22, 1.2 * sigma_cn)
            ):
                is_sub = True

        if is_sub:
            cn_sub_out[i] = True
            cn_ccf_out[i] = round(best_sub_ccf, 2)
            cn_clon_out[i] = best_sub_lab
            counts[best_sub_lab] += 1

    outarr["cn_exact"] = cn_exact_out
    outarr["cn_ccf"] = cn_ccf_out
    outarr["cn_subclonal"] = cn_sub_out
    outarr["cn_clonality"] = cn_clon_out
    logging.info(
        "Subclonal CN annotation: %d subclonal segments (%d loss, %d gain, %d cnLOH) "
        "[sigma_l2=%.3f, mu_ref=%.3f, m_conc=%.1f, eps_out=%.3f, af_win=[%.2f,%.2f]]",
        sum(counts.values()),
        counts["subclonal_loss"],
        counts["subclonal_gain"],
        counts["subclonal_cnloh"],
        sigma_l2_samp,
        mu_ref,
        m_conc,
        eps_out,
        af_lo,
        af_hi,
    )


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
    is_tumor_only: bool = False,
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

    # Preserve pre-rescaling observed log2 for joint log2+BAF subclonal testing
    obs_log2 = outarr["log2"].to_numpy(dtype=float).copy()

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

    if method == "clonal" and purity is not None:
        _annotate_subclonal_cn(
            outarr,
            obs_log2,
            absolutes,
            variants,
            purity,
            ploidy,
            diploid_parx_genome,
            is_tumor_only=is_tumor_only,
        )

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
        is_tumor_only=(args.normal_id is None),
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
