#!/usr/bin/env python3
"""Post-`cnvkit.py fix` two-pass modal-masked multiscale robust LOESS drift correction.

Removes sample-specific residual GC and regional FFPE/replication-timing waves (e.g. chr19)
that remain after Panel-of-Normals `cnvkit.py fix`, while protecting real clonal CNVs and
high-level focal amplifications/deletions:
  - Fits strictly on autosomal modal-copy-number on-target windows (never fitting on noisy
    low-depth WES Antitarget bins; aborts safely if <30% modal bins or <8 modal autosomes).
  - Step 1 (Local bin GC): applied strictly to on-target bins (never transferring target
    hybrid-capture local GC bias onto off-target Antitarget bins).
  - Step 2 (100 kb regional GC) & Step 3 (1 Mb broad GC): fitted on Target modal windows,
    and when `--apply-broad-to-antitarget` is set (default in WES pipeline), evaluated on
    Antitarget coordinates too so regional FFPE/RT waves are removed consistently across
    both Target and Antitarget bins.

Regional 100 kb / 1 Mb GC tracks are resolved in priority order:
  1. Pre-computed NPZ track (`--fasta-gc-npz`, e.g. bundled `referenceFiles/gc_tracks_hg19.npz`).
  2. On-the-fly FASTA calculation via `pysam` when `--fasta` is supplied (e.g. hg38/custom).
  3. Graceful coordinate-window rolling-mean fallback from `reference.cnn`'s `gc` column.
"""
from __future__ import annotations

import argparse
import json
import logging
from pathlib import Path
from typing import Optional

import numpy as np
import pandas as pd
from scipy.stats import gaussian_kde, spearmanr

try:
    from statsmodels.nonparametric.smoothers_lowess import lowess as _sm_lowess
except ImportError:
    _sm_lowess = None

AUTOSOMES = {str(i) for i in range(1, 23)}
OFFTARGET_LABELS = {"Antitarget", "antitarget", "Background", "background"}


def _norm_chrom(c) -> str:
    s = str(c).strip()
    if s.lower().startswith("chr"):
        s = s[3:]
    return s.upper()


def _fallback_lowess(y: np.ndarray, x: np.ndarray, frac: float = 0.45, it: int = 3) -> np.ndarray:
    """Pure-NumPy robust tricube Cleveland LOWESS fallback when statsmodels is unavailable."""
    n = len(x)
    order = np.argsort(x)
    xs = x[order].astype(np.float64)
    ys = y[order].astype(np.float64)
    r = max(3, min(n, int(np.ceil(frac * n))))
    n_grid = min(n, 200)
    g_idx = np.unique(np.linspace(0, n - 1, n_grid, dtype=int))
    gx = xs[g_idx]

    r_wt = np.ones(n, dtype=np.float64)
    y_hat = np.zeros(n, dtype=np.float64)
    for _ in range(max(1, it + 1)):
        gy = np.empty(len(gx), dtype=np.float64)
        for k, x0 in enumerate(gx):
            d = np.abs(xs - x0)
            h = np.partition(d, r - 1)[r - 1]
            if h <= 0.0:
                gy[k] = float(np.median(ys[d == 0.0]))
                continue
            u = np.clip(d / h, 0.0, 1.0)
            w = ((1.0 - u ** 3) ** 3) * r_wt
            m = w > 0.0
            if np.sum(m) < 2:
                gy[k] = float(np.median(ys))
                continue
            xm = xs[m] - x0
            wm = w[m]
            ym = ys[m]
            s0 = float(np.sum(wm))
            s1 = float(np.sum(wm * xm))
            s2 = float(np.sum(wm * xm * xm))
            t0 = float(np.sum(wm * ym))
            t1 = float(np.sum(wm * xm * ym))
            det = s0 * s2 - s1 * s1
            gy[k] = (s2 * t0 - s1 * t1) / det if abs(det) > 1e-12 else (t0 / max(s0, 1e-12))
        y_hat = np.interp(xs, gx, gy)
        resid = np.abs(ys - y_hat)
        s = float(np.median(resid))
        if s <= 1e-12:
            break
        u_r = np.clip(resid / (6.0 * s), 0.0, 1.0)
        r_wt = (1.0 - u_r ** 2) ** 2
    return np.column_stack([xs, y_hat])


def _lookup_fasta_gc(
    chroms: np.ndarray, mids: np.ndarray, npz_data: dict, prefix: str, step_bp: int
) -> np.ndarray:
    out = np.full(len(chroms), np.nan, dtype=np.float64)
    for ch in np.unique(chroms):
        key = f"{prefix}_{ch}"
        if key not in npz_data:
            continue
        track = npz_data[key]
        m = chroms == ch
        idx = np.clip((mids[m] // step_bp).astype(np.int64), 0, len(track) - 1)
        out[m] = track[idx]
    return out


def _compute_multiscale_gc_from_fasta(
    ch_norm: np.ndarray, mids: np.ndarray, fasta_path: str
) -> tuple[np.ndarray, np.ndarray]:
    """Compute exact 100 kb and 1 Mb window GC fractions on-the-fly from a reference FASTA."""
    import pysam

    fa = pysam.FastaFile(fasta_path)
    refs = set(fa.references)
    gc_100k = np.full(len(mids), np.nan, dtype=np.float64)
    gc_1m = np.full(len(mids), np.nan, dtype=np.float64)
    for ch_u in np.unique(ch_norm):
        fa_ch = ch_u if ch_u in refs else (f"chr{ch_u}" if f"chr{ch_u}" in refs else None)
        if fa_ch is None:
            continue
        seq = fa.fetch(fa_ch).upper().encode("ascii")
        n_seq = len(seq)
        arr = np.frombuffer(seq, dtype=np.uint8)
        is_gc = ((arr == ord("G")) | (arr == ord("C"))).astype(np.int32)
        c_gc = np.empty(n_seq + 1, dtype=np.int32)
        c_gc[0] = 0
        np.cumsum(is_gc, out=c_gc[1:])
        del is_gc
        is_acgt = (
            (arr == ord("G")) | (arr == ord("C")) | (arr == ord("A")) | (arr == ord("T"))
        ).astype(np.int32)
        c_tot = np.empty(n_seq + 1, dtype=np.int32)
        c_tot[0] = 0
        np.cumsum(is_acgt, out=c_tot[1:])
        del is_acgt, arr, seq

        idx = np.flatnonzero(ch_norm == ch_u)
        pos = mids[idx]
        for half_w, target_arr in ((50_000, gc_100k), (500_000, gc_1m)):
            s_i = np.clip(pos - half_w, 0, n_seq)
            e_i = np.clip(pos + half_w, 0, n_seq)
            gc_n = c_gc[e_i] - c_gc[s_i]
            tot_n = c_tot[e_i] - c_tot[s_i]
            ok = tot_n > 0
            vals = np.full(len(idx), np.nan, dtype=np.float64)
            vals[ok] = gc_n[ok] / tot_n[ok]
            target_arr[idx] = vals
        del c_gc, c_tot
    fa.close()
    return gc_100k, gc_1m


def _compute_multiscale_gc_from_local(
    ch_norm: np.ndarray, mids: np.ndarray, gc_loc: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Coordinate-window rolling mean of bin GC when neither NPZ nor FASTA is provided."""
    gc_100k = np.full(len(mids), np.nan, dtype=np.float64)
    gc_1m = np.full(len(mids), np.nan, dtype=np.float64)
    for ch_u in np.unique(ch_norm):
        idx = np.flatnonzero(ch_norm == ch_u)
        ok = np.isfinite(gc_loc[idx])
        if not np.any(ok):
            continue
        ok_idx = idx[ok]
        pos = mids[ok_idx]
        vals = gc_loc[ok_idx]
        ord_p = np.argsort(pos)
        pos_s = pos[ord_p]
        vals_s = vals[ord_p]
        csum = np.concatenate([[0.0], np.cumsum(vals_s)])
        all_pos = mids[idx]
        for half_w, target_arr in ((50_000, gc_100k), (500_000, gc_1m)):
            lo = np.searchsorted(pos_s, all_pos - half_w, side="left")
            hi = np.searchsorted(pos_s, all_pos + half_w, side="right")
            cnt = hi - lo
            valid = cnt > 0
            out_v = np.full(len(idx), np.nan, dtype=np.float64)
            out_v[valid] = (csum[hi[valid]] - csum[lo[valid]]) / cnt[valid]
            target_arr[idx] = out_v
    return gc_100k, gc_1m


def _fit_clamped_lowess(
    x_fit: np.ndarray,
    y_fit: np.ndarray,
    x_eval: np.ndarray,
    frac: float = 0.45,
    it: int = 3,
    max_fit_pts: int = 25_000,
    max_abs_shift: float = 0.50,
    x_eval_extra: Optional[np.ndarray] = None,
) -> tuple[np.ndarray, float, Optional[np.ndarray]]:
    """Fit robust Cleveland LOWESS on (x_fit, y_fit) and evaluate on x_eval (and optional x_eval_extra)."""
    ok = np.isfinite(x_fit) & np.isfinite(y_fit)
    xf, yf = x_fit[ok], y_fit[ok]
    zero_extra = np.zeros(len(x_eval_extra), dtype=np.float64) if x_eval_extra is not None else None
    if len(xf) < 100:
        return np.zeros(len(x_eval), dtype=np.float64), 0.0, zero_extra

    order = np.argsort(xf)
    xf, yf = xf[order], yf[order]
    if len(xf) > max_fit_pts:
        si = np.linspace(0, len(xf) - 1, max_fit_pts, dtype=int)
        xf, yf = xf[si], yf[si]

    x_lo, x_hi = float(np.percentile(xf, 2.0)), float(np.percentile(xf, 98.0))
    span = max(float(xf[-1] - xf[0]), 1e-6)
    if (x_hi - x_lo) < 1e-4:
        return np.zeros(len(x_eval), dtype=np.float64), 0.0, zero_extra

    if _sm_lowess is not None:
        sm = _sm_lowess(yf, xf, frac=frac, it=it, delta=0.005 * span, return_sorted=True)
    else:
        sm = _fallback_lowess(yf, xf, frac=frac, it=it)
    sx, sy = sm[:, 0], sm[:, 1]
    uniq_x, uniq_idx = np.unique(sx, return_index=True)
    uniq_y = sy[uniq_idx]

    fit_on_modal = np.interp(np.clip(xf, x_lo, x_hi), uniq_x, uniq_y)
    center = float(np.median(fit_on_modal))
    uniq_y = uniq_y - center

    var_before = float(np.var(yf))
    var_after = float(np.var(yf - (fit_on_modal - center)))
    var_red = (var_before - var_after) / max(var_before, 1e-9)

    def _eval(arr: np.ndarray) -> np.ndarray:
        pred = np.zeros(len(arr), dtype=np.float64)
        ev_ok = np.isfinite(arr)
        if np.any(ev_ok):
            vals = np.interp(np.clip(arr[ev_ok], x_lo, x_hi), uniq_x, uniq_y)
            pred[ev_ok] = np.clip(vals, -max_abs_shift, max_abs_shift)
        return pred

    pred_main = _eval(x_eval)
    pred_extra = _eval(x_eval_extra) if x_eval_extra is not None else None
    return pred_main, float(var_red), pred_extra


def _find_modal_mask(
    ch_auto: np.ndarray,
    mid_auto: np.ndarray,
    l2_auto: np.ndarray,
    exclude_aneuploid_chroms: bool = False,
    win_bp: int = 500_000,
) -> tuple[np.ndarray, dict]:
    w_df = pd.DataFrame({"ch": ch_auto, "w": mid_auto // win_bp, "l2": l2_auto})
    wg = w_df.groupby(["ch", "w"], sort=False)["l2"].agg(["median", "size"]).reset_index()
    wg_ok = wg[wg["size"] >= 5].copy()
    if len(wg_ok) < 50:
        wg_ok = wg[wg["size"] >= 2].copy()
    if len(wg_ok) < 30:
        return np.zeros(len(l2_auto), dtype=bool), {"status": "too_few_windows", "n_win": len(wg_ok)}

    vals = wg_ok["median"].to_numpy(dtype=float)
    vals_clip = vals[(vals >= -1.5) & (vals <= 1.5)]
    if len(vals_clip) < 30:
        vals_clip = vals

    try:
        kde = gaussian_kde(vals_clip, bw_method=0.20)
        grid = np.linspace(float(np.percentile(vals_clip, 5)), float(np.percentile(vals_clip, 95)), 401)
        m0 = float(grid[int(np.argmax(kde(grid)))])
    except Exception:
        m0 = float(np.median(vals_clip))

    near = vals_clip[np.abs(vals_clip - m0) <= 0.35]
    if len(near) >= 20:
        mad = float(np.median(np.abs(near - m0)))
        sig = float(np.clip(1.4826 * mad, 0.04, 0.16))
    else:
        sig = 0.08
    tol = max(0.18, 2.0 * sig)

    win_is_modal = np.abs(wg_ok["median"].to_numpy(dtype=float) - m0) <= tol

    excluded_chroms = []
    if exclude_aneuploid_chroms:
        ch_meds = wg_ok.groupby("ch")["median"].median()
        bad_ch = set(ch_meds[np.abs(ch_meds - m0) > 0.15].index)
        if bad_ch:
            excluded_chroms = sorted(bad_ch)
            win_is_modal = win_is_modal & (~wg_ok["ch"].isin(bad_ch).to_numpy())

    modal_keys = set(zip(wg_ok.loc[win_is_modal, "ch"], wg_ok.loc[win_is_modal, "w"]))
    bin_mask = np.array([(c, w) in modal_keys for c, w in zip(ch_auto, mid_auto // win_bp)], dtype=bool)
    n_ch = int(len(set(ch_auto[bin_mask]))) if np.any(bin_mask) else 0
    frac_bins = float(bin_mask.mean()) if len(bin_mask) else 0.0

    return bin_mask, {
        "m0": round(m0, 4),
        "sig": round(sig, 4),
        "tol": round(tol, 4),
        "modal_frac": round(frac_bins, 4),
        "modal_chroms": n_ch,
        "excluded_chroms": excluded_chroms,
    }


def _compute_local_gc_from_fasta(cnr: pd.DataFrame, fasta_path: str) -> np.ndarray:
    import pysam

    fa = pysam.FastaFile(fasta_path)
    refs = set(fa.references)
    out = np.full(len(cnr), np.nan, dtype=np.float64)
    ch_norm = np.array([_norm_chrom(c) for c in cnr["chromosome"].astype(str).to_numpy()])
    st = cnr["start"].to_numpy(dtype=np.int64)
    en = cnr["end"].to_numpy(dtype=np.int64)
    for ch_u in np.unique(ch_norm):
        fa_ch = ch_u if ch_u in refs else (f"chr{ch_u}" if f"chr{ch_u}" in refs else None)
        if fa_ch is None:
            continue
        seq = fa.fetch(fa_ch).upper().encode("ascii")
        n_seq = len(seq)
        arr = np.frombuffer(seq, dtype=np.uint8)
        is_gc = ((arr == ord("G")) | (arr == ord("C"))).astype(np.int32)
        c_gc = np.empty(n_seq + 1, dtype=np.int32)
        c_gc[0] = 0
        np.cumsum(is_gc, out=c_gc[1:])
        del is_gc
        is_acgt = (
            (arr == ord("G")) | (arr == ord("C")) | (arr == ord("A")) | (arr == ord("T"))
        ).astype(np.int32)
        c_tot = np.empty(n_seq + 1, dtype=np.int32)
        c_tot[0] = 0
        np.cumsum(is_acgt, out=c_tot[1:])
        del is_acgt, arr, seq
        idx = np.flatnonzero(ch_norm == ch_u)
        s_i = np.clip(st[idx], 0, n_seq)
        e_i = np.clip(en[idx], 0, n_seq)
        gc_n = c_gc[e_i] - c_gc[s_i]
        tot_n = c_tot[e_i] - c_tot[s_i]
        del c_gc, c_tot
        ok = tot_n > 0
        vals = np.full(len(idx), np.nan, dtype=np.float64)
        vals[ok] = gc_n[ok] / tot_n[ok]
        out[idx] = vals
    fa.close()
    return out


def denoise_cnr(
    cnr_in: Path,
    ref_cnn: Optional[Path],
    fasta_gc_npz: Optional[Path],
    cnr_out: Path,
    mode: str = "multiscale_gc",
    stats_json: Optional[Path] = None,
    fasta_path: Optional[str] = None,
    apply_broad_to_antitarget: bool = True,
) -> dict:
    cnr = pd.read_csv(cnr_in, sep="\t", low_memory=False)
    ch_norm = cnr["chromosome"].map(_norm_chrom).to_numpy()
    is_targ = ~cnr["gene"].astype(str).isin(OFFTARGET_LABELS).to_numpy()
    is_anti = ~is_targ

    gc_loc = np.full(len(cnr), np.nan, dtype=np.float64)
    if ref_cnn is not None and ref_cnn.exists():
        ref_cols = pd.read_csv(ref_cnn, sep="\t", nrows=0).columns.tolist()
        if "gc" in ref_cols:
            ref = pd.read_csv(ref_cnn, sep="\t", usecols=["chromosome", "start", "end", "gc"], low_memory=False)
            ref["_k"] = (
                ref["chromosome"].map(_norm_chrom)
                + ":" + ref["start"].astype(str)
                + ":" + ref["end"].astype(str)
            )
            gc_map = ref.drop_duplicates("_k").set_index("_k")["gc"]
            keys = pd.Series(ch_norm) + ":" + cnr["start"].astype(str) + ":" + cnr["end"].astype(str)
            gc_loc = keys.map(gc_map).to_numpy(dtype=np.float64)
    if fasta_path and Path(fasta_path).exists() and np.any(is_targ) and np.isnan(gc_loc[is_targ]).mean() > 0.05:
        gc_loc = _compute_local_gc_from_fasta(cnr, fasta_path)

    mids = (cnr["start"].to_numpy(dtype=np.int64) + cnr["end"].to_numpy(dtype=np.int64)) // 2
    gc_track_source = "none"
    if fasta_gc_npz is not None and fasta_gc_npz.exists():
        npz = dict(np.load(fasta_gc_npz))
        step_bp = int(npz["step_bp"][0])
        gc_100k = _lookup_fasta_gc(ch_norm, mids, npz, "gc100k", step_bp)
        gc_1m = _lookup_fasta_gc(ch_norm, mids, npz, "gc1m", step_bp)
        gc_track_source = f"npz:{fasta_gc_npz.name}"
    elif fasta_path and Path(fasta_path).exists():
        gc_100k, gc_1m = _compute_multiscale_gc_from_fasta(ch_norm, mids, fasta_path)
        gc_track_source = f"fasta:{Path(fasta_path).name}"
    elif np.any(np.isfinite(gc_loc)):
        logging.warning(
            "No --fasta-gc-npz or --fasta supplied; falling back to rolling coordinate-window GC from reference.cnn."
        )
        gc_100k, gc_1m = _compute_multiscale_gc_from_local(ch_norm, mids, gc_loc)
        gc_track_source = "rolling_ref_gc"
    else:
        gc_100k = np.full(len(cnr), np.nan, dtype=np.float64)
        gc_1m = np.full(len(cnr), np.nan, dtype=np.float64)

    l2 = cnr["log2"].to_numpy(dtype=np.float64).copy()
    wt = cnr["weight"].to_numpy(dtype=np.float64) if "weight" in cnr.columns else np.ones(len(cnr), dtype=np.float64)
    l2_new = l2.copy()

    diag_t: dict = {"applied": False}
    diag_a: dict = {"applied": False, "reason": "target_only_loess"}

    if np.any(is_targ) and np.any(np.isfinite(gc_loc[is_targ])):
        lt = l2[is_targ].copy()
        cht = ch_norm[is_targ]
        midt = mids[is_targ]
        wtt = wt[is_targ]
        gcl_t = gc_loc[is_targ]
        g100_t = gc_100k[is_targ]
        g1m_t = gc_1m[is_targ]

        is_auto = np.isin(cht, list(AUTOSOMES))
        valid_fit = is_auto & np.isfinite(lt) & (lt > -5.0) & (lt < 5.0) & np.isfinite(wtt) & (wtt >= 0.1)
        if int(valid_fit.sum()) >= 2000:
            idx_v = np.flatnonzero(valid_fit)
            soft = (mode == "multiscale_soft")
            modal_rel, minfo = _find_modal_mask(cht[idx_v], midt[idx_v], lt[idx_v], exclude_aneuploid_chroms=soft)
            if minfo.get("modal_frac", 0.0) >= 0.30 and minfo.get("modal_chroms", 0) >= 8:
                modal_idx = idx_v[modal_rel]
                valid_apply_t = np.isfinite(lt) & (lt > -15.0)
                diag_t = {"applied": True, **minfo, "steps": {}}

                def _window_meds(vals_m, cov_m, ch_m, mid_m, win_bp=250_000):
                    dfw = pd.DataFrame({"ch": ch_m, "w": mid_m // win_bp, "y": vals_m, "x": cov_m})
                    g = dfw.groupby(["ch", "w"], sort=False).agg(y=("y", "median"), x=("x", "mean"), n=("y", "size"))
                    g = g[g["n"] >= 3]
                    return g["x"].to_numpy(float), g["y"].to_numpy(float)

                # Step 1: Local GC (Target ONLY — never transfer exon capture local GC to Antitargets)
                pred1, vr1, _ = _fit_clamped_lowess(
                    gcl_t[modal_idx], lt[modal_idx], gcl_t,
                    frac=0.40 if soft else 0.35, it=3,
                )
                if (not soft) or (vr1 > 0.001):
                    lt[valid_apply_t] -= pred1[valid_apply_t]
                    diag_t["steps"]["local_gc"] = {"applied": True, "var_red": round(vr1, 5)}
                else:
                    diag_t["steps"]["local_gc"] = {"applied": False, "var_red": round(vr1, 5)}

                if mode in ("multiscale_gc", "multiscale_soft"):
                    la = l2[is_anti].copy() if (apply_broad_to_antitarget and np.any(is_anti)) else None
                    valid_apply_a = (np.isfinite(la) & (la > -15.0)) if la is not None else None
                    g100_a = gc_100k[is_anti] if la is not None else None
                    g1m_a = gc_1m[is_anti] if la is not None else None
                    at_steps = []

                    # Step 2: Regional 100 kb GC
                    wx, wy = _window_meds(lt[modal_idx], g100_t[modal_idx], cht[modal_idx], midt[modal_idx], win_bp=250_000)
                    r_pre = float(spearmanr(wx, wy, nan_policy="omit").statistic) if len(wx) >= 50 else 0.0
                    pred2, vr2, pred2_a = _fit_clamped_lowess(
                        wx, wy, g100_t, frac=0.50 if soft else 0.45, it=3, x_eval_extra=g100_a
                    )
                    if (not soft) or (vr2 > 0.005):
                        lt[valid_apply_t] -= pred2[valid_apply_t]
                        diag_t["steps"]["gc_100k"] = {"applied": True, "r_pre": round(r_pre, 4), "var_red": round(vr2, 5)}
                        if la is not None and pred2_a is not None:
                            la[valid_apply_a] -= pred2_a[valid_apply_a]
                            at_steps.append("gc_100k")
                    else:
                        diag_t["steps"]["gc_100k"] = {"applied": False, "r_pre": round(r_pre, 4), "var_red": round(vr2, 5)}

                    # Step 3: Broad 1 Mb GC
                    wx3, wy3 = _window_meds(lt[modal_idx], g1m_t[modal_idx], cht[modal_idx], midt[modal_idx], win_bp=500_000)
                    r3_pre = float(spearmanr(wx3, wy3, nan_policy="omit").statistic) if len(wx3) >= 50 else 0.0
                    pred3, vr3, pred3_a = _fit_clamped_lowess(
                        wx3, wy3, g1m_t, frac=0.55 if soft else 0.50, it=3, x_eval_extra=g1m_a
                    )
                    if (not soft) or (vr3 > 0.005):
                        lt[valid_apply_t] -= pred3[valid_apply_t]
                        diag_t["steps"]["gc_1m"] = {"applied": True, "r_pre": round(r3_pre, 4), "var_red": round(vr3, 5)}
                        if la is not None and pred3_a is not None:
                            la[valid_apply_a] -= pred3_a[valid_apply_a]
                            at_steps.append("gc_1m")
                    else:
                        diag_t["steps"]["gc_1m"] = {"applied": False, "r_pre": round(r3_pre, 4), "var_red": round(vr3, 5)}

                    if la is not None:
                        l2_new[is_anti] = la
                        diag_a = {"applied": bool(at_steps), "reason": "target_fitted_broad_gc", "steps": at_steps}

                l2_new[is_targ] = lt
            else:
                diag_t = {"applied": False, "reason": "modal_guard_triggered", **minfo}
        else:
            diag_t = {"applied": False, "reason": "too_few_valid_bins", "n_valid": int(valid_fit.sum())}
    else:
        diag_t = {"applied": False, "reason": "missing_local_gc"}

    cnr["log2"] = np.round(l2_new, 6)
    cnr_out.parent.mkdir(parents=True, exist_ok=True)
    cnr.to_csv(cnr_out, sep="\t", index=False)

    summary = {
        "mode": mode,
        "gc_track_source": gc_track_source,
        "lowess_backend": "statsmodels" if _sm_lowess is not None else "numpy_fallback",
        "target": diag_t,
        "antitarget": diag_a,
    }
    if stats_json is not None:
        stats_json.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    logging.info(
        "Post-fix LOESS (%s, %s): target_applied=%s, antitarget_applied=%s",
        mode, gc_track_source, diag_t.get("applied"), diag_a.get("applied"),
    )
    return summary


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    p = argparse.ArgumentParser(
        description="Post-`cnvkit.py fix` modal-masked multiscale GC LOESS drift denoiser."
    )
    p.add_argument("--cnr-in", required=True, help="Input `.cnr` file produced by `cnvkit.py fix`.")
    p.add_argument("--reference-cnn", default=None, help="CNVkit reference `.cnn` (for local bin GC).")
    p.add_argument("--fasta", default=None, help="Reference genome FASTA (fallback for local/regional GC).")
    p.add_argument("--fasta-gc-npz", default=None, help="Pre-computed 100 kb / 1 Mb FASTA GC NPZ track.")
    p.add_argument("--cnr-out", required=True, help="Output denoised `.cnr` file.")
    p.add_argument(
        "--mode",
        choices=["local_gc", "multiscale_gc", "multiscale_soft"],
        default="multiscale_gc",
        help="LOESS denoising mode [Default: %(default)s].",
    )
    p.add_argument(
        "--apply-broad-to-antitarget",
        action="store_true",
        help="Transfer Target-fitted 100 kb + 1 Mb regional GC curves onto Antitarget bins.",
    )
    p.add_argument("--stats-json", default=None, help="Optional diagnostic JSON summary path.")
    args = p.parse_args()
    denoise_cnr(
        Path(args.cnr_in),
        Path(args.reference_cnn) if args.reference_cnn else None,
        Path(args.fasta_gc_npz) if args.fasta_gc_npz else None,
        Path(args.cnr_out),
        args.mode,
        Path(args.stats_json) if args.stats_json else None,
        fasta_path=args.fasta,
        apply_broad_to_antitarget=bool(args.apply_broad_to_antitarget),
    )


if __name__ == "__main__":
    main()
