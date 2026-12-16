"""Custom CNVkit segmentation driver integrating Non-Paired PSCBS (log2 + BAF).

Extends CNVkit's segmentation workflow with:
  1. Run-aware low-coverage and outlier filtering that preserves focal homozygous
     deletions (e.g. CDKN2A) and focal amplifications while removing isolated
     FFPE capture dropout spikes.
  2. WES (per-SNP row expansion) and WGS (per-bin folded-BAF median aggregation)
     merging of `.cnr` bins with heterozygous germline SNP allele frequencies.
  3. R `PSCBS::segmentByNonPairedPSCBS` execution via `PSCBS.PSCBS_RSCRIPT`,
     followed by per-chromosome field aggregation back into CNVkit's `.cns` format.
"""

from __future__ import annotations

import argparse
from io import StringIO
import json
import logging
from pathlib import Path
import subprocess
import sys
import tempfile
from typing import TYPE_CHECKING, Optional

import numpy as np
import pandas as pd
from skgenome import tabio
from skgenome.intersect import iter_slices

from cnvlib.cmdutil import load_het_snps, read_cna
from cnvlib.cnary import CopyNumArray as CNA
from cnvlib.segmentation import core, params, smoothing
from cnvlib.vary import VariantArray
import PSCBS
from ensure_patched_dnacopy import ensure_patched_dnacopy

if TYPE_CHECKING:
    from cnvlib.vary import VariantArray

SEGMENT_METHODS = ["pscbs"]
CANONICAL_CHROM_MAP = {str(i): i for i in range(1, 23)}
CANONICAL_CHROM_MAP.update({"X": 23, "Y": 24, "23": 23, "24": 24})
# Explicit off-target labels (do NOT use `params.ANTITARGET_ALIASES`, which includes '-',
# because mosdepth / unannotated BED targets use '-' in the `gene` column).
OFFTARGET_LABELS = frozenset({"Antitarget", "Background"})


def _strip_chr(chrom: str) -> str:
    """Strip any leading 'chr' prefix (case-insensitive) and uppercase sex chroms."""
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper()


def _protect_contiguous_runs(
    mask, values: np.ndarray, width: int, min_run: int = 4, max_gap: int = 1
) -> np.ndarray:
    """Keep outlier flags only for isolated spikes; protect contiguous same-sign focal runs.

    Allows up to `max_gap` intervening non-flagged bin(s) of the same sign so a single
    less-extreme antitarget bin inside a focal deletion/amp does not split the run.
    """
    out = np.asarray(mask, dtype=bool).copy()
    if not out.any() or len(out) < min_run:
        return out
    vals = np.asarray(values, dtype=float)
    local_med = (
        pd.Series(vals).rolling(width, center=True, min_periods=1).median().to_numpy()
    )
    signs = np.sign(vals - local_med)
    n = len(out)
    i = 0
    while i < n:
        if not out[i]:
            i += 1
            continue
        run_sign = signs[i]
        j = i + 1
        flagged = 1
        gap = 0
        last_flagged = i
        while j < n:
            if out[j] and signs[j] == run_sign:
                flagged += 1
                last_flagged = j
                gap = 0
                j += 1
            elif (not out[j]) and signs[j] == run_sign and gap < max_gap:
                gap += 1
                j += 1
            else:
                break
        if flagged >= min_run:
            out[i : last_flagged + 1] = False
        i = last_flagged + 1
    return out


def drop_low_coverage_run_aware(
    cnarr: CNA,
    min_run: int = 4,
    max_gap: int = 1,
    deep_thresh: float = -1.5,
    floor_log2: float = -4.0,
    require_target: bool = True,
) -> CNA:
    """Drop isolated zero/near-zero coverage bins, while rescuing those inside focal deletions.

    Mirrors CNVkit's `drop_low_coverage` cutoff (`log2 <= -15`, `depth == 0`, or `NaN`),
    always drops `NaN` bins, and protects finite low-coverage bins belonging to a contiguous
    >= `min_run` deep-deletion block (`log2 <= deep_thresh`, allowing up to `max_gap`
    intervening non-deep bin) on sequenced chromosomes (chromosome median `log2 > -10`, so
    unsequenced female chrY is still dropped). When `require_target=True` (WES mode), a
    rescued block must include at least one deep on-target bin so random diploid intergenic
    Antitarget-only zero-read stretches are not falsely rescued. Rescued bins are floored to
    `floor_log2` (-4.0) so they match the symmetric `[-4.0, 4.0]` filter and PSCBS cap.
    """
    if not len(cnarr):
        return cnarr
    low_thresh = params.NULL_LOG2_COVERAGE - params.MIN_REF_COVERAGE
    out = cnarr.copy()
    keep_mask = pd.Series(True, index=out.data.index, dtype=bool)
    n_dropped = 0
    n_rescued = 0

    for _chrom, subarr in out.by_chromosome():
        idx = subarr.data.index
        l2 = subarr["log2"].to_numpy(dtype=float, copy=True)
        has_depth = "depth" in subarr
        dp = subarr["depth"].to_numpy(dtype=float, copy=False) if has_depth else None
        is_nan = np.isnan(l2) | (np.isnan(dp) if has_depth else False)
        low = is_nan | (l2 <= low_thresh) | ((dp <= 0) if has_depth else False)
        finite_l2 = l2[~is_nan]
        chrom_med = float(np.median(finite_l2)) if len(finite_l2) else -np.inf

        if low.any() and len(l2) >= min_run and chrom_med > -10.0:
            is_targ = (
                ~subarr["gene"].isin(OFFTARGET_LABELS).to_numpy()
                if "gene" in subarr
                else np.ones(len(l2), dtype=bool)
            )
            # In WES mode (`require_target=True`), evaluate deep-deletion runs strictly
            # on on-target bins relative to their local rolling median, and NEVER rescue
            # zero-coverage Antitarget bins (which otherwise flood high-purity cn=1 arms
            # with spurious -4.0 micro-deletions).
            eval_idx = np.flatnonzero(is_targ) if require_target else np.arange(len(l2))
            protected = np.zeros(len(l2), dtype=bool)
            if len(eval_idx) >= min_run:
                ev_l2 = l2[eval_idx]
                ev_nan = is_nan[eval_idx]
                ev_low = low[eval_idx]
                ev_med_ser = (
                    pd.Series(np.where(ev_nan | ev_low, np.nan, ev_l2))
                    .rolling(201, center=True, min_periods=1)
                    .median()
                    .bfill()
                    .ffill()
                    .fillna(chrom_med)
                    .to_numpy(dtype=float)
                )
                eff_deep_arr = np.minimum(deep_thresh, ev_med_ser + deep_thresh)
                ev_deep = (~ev_nan) & (ev_l2 <= eff_deep_arr)
                n_ev = len(ev_deep)
                i = 0
                while i < n_ev:
                    if not ev_deep[i]:
                        i += 1
                        continue
                    j = i + 1
                    count = 1
                    gap = 0
                    last_deep = i
                    while j < n_ev:
                        if ev_deep[j]:
                            count += 1
                            last_deep = j
                            gap = 0
                            j += 1
                        elif gap < max_gap:
                            gap += 1
                            j += 1
                        else:
                            break
                    if count >= min_run:
                        protected[eval_idx[i : last_deep + 1]] = True
                    i = last_deep + 1
            rescued = low & (~is_nan) & protected
            if require_target:
                rescued = rescued & is_targ
            if rescued.any():
                l2[rescued] = floor_log2
                out.data.loc[idx, "log2"] = l2
                n_rescued += int(rescued.sum())
            drop_mask = low & (~rescued)
        else:
            drop_mask = low
        n_dropped += int(drop_mask.sum())
        keep_mask.loc[idx] = ~drop_mask

    if n_rescued:
        logging.info(
            "Rescued %d zero/near-zero coverage bins inside contiguous focal deletions (floored to %g)",
            n_rescued,
            floor_log2,
        )
    if n_dropped:
        logging.info("Dropped %d isolated low-coverage bins", n_dropped)
    return out[keep_mask.to_numpy()]


def drop_outliers(cnarr: CNA, width: int, factor: float, min_run: int = 4) -> CNA:
    """Drop isolated outlier bins with log2 ratios too far from the trend line.

    Outliers are the log2 values `factor` times the 95th quantile of absolute
    deviations from the rolling average, within a window of given `width`.
    Contiguous same-sign runs of at least `min_run` bins are protected so strict
    FFPE outlier filtering (e.g. `--drop-outliers 3`) removes isolated 1-3 bin
    spikes without deleting focal homozygous deletions (e.g. CDKN2A) or focal amps.
    """
    if not len(cnarr):
        return cnarr
    outlier_mask = pd.Series(False, index=cnarr.data.index, dtype=bool)
    for _chrom, subarr in cnarr.by_chromosome():
        sub_mask = _protect_contiguous_runs(
            smoothing.rolling_outlier_quantile(subarr["log2"], width, 0.95, factor),
            subarr["log2"].to_numpy(),
            width,
            min_run=min_run,
        )
        outlier_mask.loc[subarr.data.index] = sub_mask
    n_outliers = int(outlier_mask.sum())
    if n_outliers:
        logging.info(
            "Dropped %d outlier bins:\n%s%s",
            n_outliers,
            cnarr[outlier_mask.to_numpy()].data.head(20),
            "\n..." if n_outliers > 20 else "",
        )
    return cnarr[~outlier_mask.to_numpy()]


def merge_desert_segments(
    segments: CNA,
    cnarr: CNA,
    max_targets: int = 0,
    max_len: int = 5_000_000,
    flank_tol: float = 0.15,
) -> tuple[CNA, int]:
    """Absorb short WES off-target desert segments into adjacent target-bearing segments.

    A segment on a chromosome with at least one on-target bin is absorbed if it contains
    at most `max_targets` on-target bins (default 0: strictly zero captured exons) and is
    shorter than `max_len` bp (default 5 Mb). Absorbing segments do not inherit the desert's
    noisy off-target log2; if both flanking target-bearing segments share the same CN state
    (`|log2_left - log2_right| < flank_tol`), they are stitched into one continuous segment.
    """
    if max_targets < 0 or len(segments) <= 1:
        return segments, 0

    cdata = cnarr.data.reset_index(drop=True)
    is_targ = ~cdata["gene"].isin(OFFTARGET_LABELS).to_numpy()
    if not np.any(is_targ):
        # Chromosome has no on-target bins at all (e.g., unbaited contig): leave untouched
        return segments, 0

    b_mids = (cdata["start"].to_numpy() + cdata["end"].to_numpy()) // 2
    b_wts = cdata["weight"].to_numpy() if "weight" in cdata.columns else np.ones(len(cdata))
    t_mids = b_mids[is_targ]
    t_wts = b_wts[is_targ]
    t_order = np.argsort(t_mids)
    t_mids_sorted = t_mids[t_order]
    t_wts_sorted = t_wts[t_order]

    sdata = segments.data.reset_index(drop=True)
    recs = []
    for row in sdata.itertuples(index=False):
        st, en = int(row.start), int(row.end)
        idx_l = int(np.searchsorted(t_mids_sorted, st, side="left"))
        idx_r = int(np.searchsorted(t_mids_sorted, en, side="right"))
        nt = idx_r - idx_l
        tw = float(t_wts_sorted[idx_l:idx_r].sum()) if nt > 0 else 0.0
        recs.append(
            {
                "chromosome": row.chromosome,
                "start": st,
                "end": en,
                "log2": float(row.log2),
                "probes": int(row.probes),
                "n_targ": nt,
                "t_wt": max(tw, 1e-6),
            }
        )

    n_merged = 0
    changed = True
    while changed and len(recs) > 1:
        changed = False
        for i, r in enumerate(recs):
            if r["n_targ"] <= max_targets and (r["end"] - r["start"]) < max_len:
                has_l = i > 0
                has_r = i < len(recs) - 1
                if has_l and has_r:
                    left, right = recs[i - 1], recs[i + 1]
                    l_real = left["n_targ"] > max_targets
                    r_real = right["n_targ"] > max_targets
                    if l_real and r_real and abs(left["log2"] - right["log2"]) < flank_tol:
                        w_sum = left["t_wt"] + right["t_wt"]
                        left["end"] = right["end"]
                        left["log2"] = (
                            left["log2"] * left["t_wt"] + right["log2"] * right["t_wt"]
                        ) / w_sum
                        left["probes"] += r["probes"] + right["probes"]
                        left["n_targ"] += r["n_targ"] + right["n_targ"]
                        left["t_wt"] = w_sum
                        del recs[i : i + 2]
                    else:
                        if l_real and not r_real:
                            pick_l = True
                        elif r_real and not l_real:
                            pick_l = False
                        else:
                            pick_l = abs(left["log2"] - r["log2"]) <= abs(right["log2"] - r["log2"])
                        if pick_l:
                            left["end"] = r["end"]
                            left["probes"] += r["probes"]
                            left["n_targ"] += r["n_targ"]
                        else:
                            right["start"] = r["start"]
                            right["probes"] += r["probes"]
                            right["n_targ"] += r["n_targ"]
                        del recs[i]
                elif has_l:
                    recs[i - 1]["end"] = r["end"]
                    recs[i - 1]["probes"] += r["probes"]
                    recs[i - 1]["n_targ"] += r["n_targ"]
                    del recs[i]
                elif has_r:
                    recs[i + 1]["start"] = r["start"]
                    recs[i + 1]["probes"] += r["probes"]
                    recs[i + 1]["n_targ"] += r["n_targ"]
                    del recs[i]
                n_merged += 1
                changed = True
                break

    if n_merged == 0:
        return segments, 0

    out_df = pd.DataFrame(
        [
            {
                "chromosome": r["chromosome"],
                "start": r["start"],
                "end": r["end"],
                "gene": "-",
                "log2": r["log2"],
                "probes": r["probes"],
            }
            for r in recs
        ]
    )
    out_cna = segments.as_dataframe(out_df)
    out_cna.meta = segments.meta.copy()
    return out_cna, n_merged


def transfer_fields(
    segments: CNA, cnarr: CNA, ignore: tuple[str, ...] = params.IGNORE_GENE_NAMES
) -> CNA:
    """Map gene names, weights, and depths from single-chromosome `cnarr` bins to `segments`.

    Must be called **per chromosome** so first/last segment endpoint stretching
    uses that chromosome's own first/last bin boundaries.
    """
    def make_null_segment(chrom, orig_start, orig_end) -> CNA:
        vals = {
            "chromosome": chrom,
            "start": orig_start,
            "end": orig_end,
            "gene": "-",
            "depth": 0.0,
            "log2": 0.0,
            "probes": 0,
            "weight": 0.0,
        }
        cols = list(segments.data.columns) if len(segments.data.columns) else list(vals.keys())
        row = {c: [vals.get(c, np.nan)] for c in cols}
        return segments.as_dataframe(pd.DataFrame(row))

    if not len(cnarr):
        logging.warning("No bins for:\n%s", segments.data)
        return segments

    bins_chrom = cnarr.chromosome.iat[0]
    bins_start = cnarr.start.iat[0]
    bins_end = cnarr.end.iat[-1]
    if not len(segments):
        # All bins on this chromosome were dropped before segmentation
        return make_null_segment(bins_chrom, bins_start, bins_end)

    # Stretch first and last segment endpoints on this chromosome to match bin bounds
    segments = segments.copy()
    segments.data = segments.data.reset_index(drop=True)
    segments.data.iat[0, segments.data.columns.get_loc("start")] = bins_start
    segments.data.iat[-1, segments.data.columns.get_loc("end")] = bins_end

    # Aggregate segment depths, weights, and gene names across constituent bins
    ignore_set = set(ignore) | set(params.ANTITARGET_ALIASES)
    assert bins_chrom == segments.chromosome.iat[0], (
        f"Chromosome mismatch in transfer_fields: bins={bins_chrom} vs segs={segments.chromosome.iat[0]}"
    )
    cdata = cnarr.data.reset_index(drop=True)
    if "depth" not in cdata.columns:
        cdata["depth"] = np.exp2(cnarr["log2"].to_numpy())
    bin_genes = cdata["gene"].to_numpy()
    bin_weights = cdata["weight"].to_numpy() if "weight" in cdata.columns else None
    bin_depths = cdata["depth"].to_numpy()
    seg_genes = ["-"] * len(segments)
    seg_weights = np.zeros(len(segments))
    seg_depths = np.zeros(len(segments))

    for i, bin_idx in enumerate(iter_slices(cdata, segments.data, "outer", False)):
        if bin_weights is not None:
            seg_wt = bin_weights[bin_idx].sum()
            if seg_wt > 0:
                seg_dp = np.average(bin_depths[bin_idx], weights=bin_weights[bin_idx])
            else:
                seg_dp = 0.0
        else:
            bin_count = len(cdata.iloc[bin_idx])
            seg_wt = float(bin_count)
            seg_dp = bin_depths[bin_idx].mean() if bin_count else 0.0
        subgenes = [g for g in pd.unique(bin_genes[bin_idx]) if g not in ignore_set]
        seg_gn = ",".join(subgenes) if subgenes else "-"
        seg_genes[i] = seg_gn
        seg_weights[i] = seg_wt
        seg_depths[i] = seg_dp

    segments.data = segments.data.assign(
        gene=seg_genes, weight=seg_weights, depth=seg_depths
    )
    return segments


def merge_logR_baf_wes(cnr_df: pd.DataFrame, vcf_df: pd.DataFrame) -> pd.DataFrame:
    """Merge 0-indexed bin log2 ratios with 0-indexed per-variant BAFs for WES PSCBS input.

    Uses O(N log N) searchsorted + groupby mapping so each bin with >= 1 variant
    emits one row per variant (at the variant's coordinate `x` with `alt_freq` as
    `betaT`), while bins without variants emit a single midpoint row (`betaT = NaN`).
    (See `FUTURE_TODO.md` for planned per-SNP bin weight normalization.)
    """
    rows = []
    has_vcf = vcf_df is not None and not vcf_df.empty
    vcf_by_chrom = {}
    if has_vcf:
        vcf_norm = vcf_df.copy()
        vcf_norm["_norm_chrom"] = vcf_norm["chromosome"].map(_strip_chr)
        for nc, grp in vcf_norm.groupby("_norm_chrom", sort=False):
            vcf_by_chrom[nc] = grp.sort_values("start")

    for chrom in cnr_df["chromosome"].unique():
        cnr_group = cnr_df[cnr_df["chromosome"] == chrom].sort_values("start").reset_index(drop=True)
        vcf_group = vcf_by_chrom.get(_strip_chr(chrom))

        if vcf_group is None or vcf_group.empty:
            for bin_row in cnr_group.itertuples(index=False):
                midpoint = (bin_row.start + bin_row.end) // 2
                rows.append(
                    {
                        "chromosome": chrom,
                        "x": midpoint,
                        "logR": bin_row.log2,
                        "betaT": np.nan,
                        "gene": bin_row.gene,
                        "weight": bin_row.weight,
                        "depth": bin_row.depth,
                        "bin_start": bin_row.start,
                        "bin_end": bin_row.end,
                    }
                )
            continue

        cnr_starts = cnr_group["start"].to_numpy()
        cnr_ends = cnr_group["end"].to_numpy()
        var_starts = vcf_group["start"].to_numpy()
        var_afs = vcf_group["alt_freq"].to_numpy()

        # Map each variant to its containing 0-indexed half-open bin [start, end)
        bin_idxs = np.searchsorted(cnr_starts, var_starts, side="right") - 1
        valid = (bin_idxs >= 0) & (bin_idxs < len(cnr_group))
        safe_idx = np.where(valid, bin_idxs, 0)
        in_bounds = valid & (var_starts < cnr_ends[safe_idx])

        # Group mapped variants by bin index in O(N_snps)
        vars_per_bin: dict[int, list[tuple[int, float]]] = {}
        for b_idx, v_pos, v_af in zip(
            bin_idxs[in_bounds], var_starts[in_bounds], var_afs[in_bounds]
        ):
            vars_per_bin.setdefault(int(b_idx), []).append((int(v_pos), float(v_af)))

        for bin_idx, bin_row in enumerate(cnr_group.itertuples(index=False)):
            mapped = vars_per_bin.get(bin_idx)
            if mapped:
                for v_pos, v_af in mapped:
                    rows.append(
                        {
                            "chromosome": chrom,
                            "x": v_pos,
                            "logR": bin_row.log2,
                            "betaT": v_af,
                            "gene": bin_row.gene,
                            "weight": bin_row.weight,
                            "depth": bin_row.depth,
                            "bin_start": bin_row.start,
                            "bin_end": bin_row.end,
                        }
                    )
            else:
                midpoint = (bin_row.start + bin_row.end) // 2
                rows.append(
                    {
                        "chromosome": chrom,
                        "x": midpoint,
                        "logR": bin_row.log2,
                        "betaT": np.nan,
                        "gene": bin_row.gene,
                        "weight": bin_row.weight,
                        "depth": bin_row.depth,
                        "bin_start": bin_row.start,
                        "bin_end": bin_row.end,
                    }
                )

    return pd.DataFrame(rows)


def merge_logR_baf_wgs(cnr_df: pd.DataFrame, vcf_df: pd.DataFrame) -> pd.DataFrame:
    """Optimized WGS logic: Spatial Aggregation.

    Calculates the median folded BAF for all variants falling within a specific
    0-indexed bin [start, end), preventing row expansion and stabilizing FFPE noise.
    """
    if vcf_df is None or vcf_df.empty:
        df = cnr_df.copy()
        df["x"] = (df["start"] + df["end"]) // 2
        df["betaT"] = np.nan
        df = df.rename(columns={"log2": "logR"})
        df["bin_start"] = df["start"]
        df["bin_end"] = df["end"]
        return df[
            ["chromosome", "x", "logR", "betaT", "gene", "weight", "depth", "bin_start", "bin_end"]
        ]

    cnr_df = cnr_df.copy().sort_values(["chromosome", "start"])
    vcf_df = vcf_df.copy().sort_values(["chromosome", "start"])
    cnr_df["_norm_chrom"] = cnr_df["chromosome"].map(_strip_chr)
    vcf_df["_norm_chrom"] = vcf_df["chromosome"].map(_strip_chr)

    cnr_df["bin_id"] = (
        cnr_df["chromosome"].astype(str)
        + "_"
        + cnr_df["start"].astype(str)
        + "_"
        + cnr_df["end"].astype(str)
    )
    processed_chroms = []

    for norm_chrom in cnr_df["_norm_chrom"].unique():
        cnr_sub = cnr_df[cnr_df["_norm_chrom"] == norm_chrom]
        vcf_sub = vcf_df[vcf_df["_norm_chrom"] == norm_chrom]

        if vcf_sub.empty:
            continue

        bin_starts = cnr_sub["start"].to_numpy()
        bin_ends = cnr_sub["end"].to_numpy()
        var_positions = vcf_sub["start"].to_numpy()

        idx = np.searchsorted(bin_starts, var_positions, side="right") - 1
        valid_mask = (idx >= 0) & (idx < len(cnr_sub))
        temp_idx = np.where(valid_mask, idx, 0)
        actual_ends = bin_ends[temp_idx]

        in_bounds_mask = valid_mask & (var_positions < actual_ends)

        vcf_sub = vcf_sub.copy()
        vcf_sub["bin_id"] = np.where(
            in_bounds_mask, cnr_sub["bin_id"].to_numpy()[temp_idx], np.nan
        )
        vcf_sub = vcf_sub.dropna(subset=["bin_id"])
        if not vcf_sub.empty:
            processed_chroms.append(vcf_sub)

    if processed_chroms:
        all_mapped_vars = pd.concat(processed_chroms, ignore_index=True)
        # Fold BAF to [0.5, 1.0] before median aggregation so unphased LOH alleles
        # (e.g. 0.05 and 0.95 in the same WGS bin) do not average back to 0.50.
        all_mapped_vars["folded_baf"] = 0.5 + (all_mapped_vars["alt_freq"] - 0.5).abs()
        baf_aggregated = (
            all_mapped_vars.groupby("bin_id")["folded_baf"].median().reset_index()
        )
        baf_aggregated = baf_aggregated.rename(columns={"folded_baf": "betaT"})
        merged_df = pd.merge(cnr_df, baf_aggregated, on="bin_id", how="left")
    else:
        merged_df = cnr_df.copy()
        merged_df["betaT"] = np.nan

    merged_df["x"] = (merged_df["start"] + merged_df["end"]) // 2
    merged_df = merged_df.rename(columns={"log2": "logR"})
    merged_df["bin_start"] = merged_df["start"]
    merged_df["bin_end"] = merged_df["end"]

    return merged_df[
        ["chromosome", "x", "logR", "betaT", "gene", "weight", "depth", "bin_start", "bin_end"]
    ]


def merge_logR_baf(
    cnr_df: pd.DataFrame,
    vcf_df: Optional[pd.DataFrame],
    wgs_mode: bool,
    antitarget_min: float = -4.0,
    antitarget_max: float = 1.2,
) -> pd.DataFrame:
    """Merge 0-indexed bins and variants, map canonical chroms to ints, and shift to 1-indexed for R."""
    if wgs_mode:
        pscbs_df = merge_logR_baf_wgs(cnr_df, vcf_df)
    else:
        pscbs_df = merge_logR_baf_wes(cnr_df, vcf_df)

    if pscbs_df.empty:
        raise ValueError("No data rows generated.")

    # Map canonical human chromosomes (1-22, X=23, Y=24) regardless of 'chr' prefix;
    # drop MT/decoy/alt contigs safely instead of crashing .astype(int).
    chrom_int = pscbs_df["chromosome"].map(lambda c: CANONICAL_CHROM_MAP.get(_strip_chr(c)))
    n_noncanonical = int(chrom_int.isna().sum())
    if n_noncanonical:
        logging.warning(
            "Dropping %d bin/SNP rows on non-canonical chromosomes prior to PSCBS.",
            n_noncanonical,
        )
        pscbs_df = pscbs_df[chrom_int.notna()].copy()
        chrom_int = chrom_int[chrom_int.notna()]
    pscbs_df["chromosome"] = chrom_int.astype(int)

    if pscbs_df.empty:
        raise ValueError("No canonical chromosome rows remaining for PSCBS.")

    # Convert 0-based half-open starts/positions to 1-based closed coordinates for R
    # (bin_end in 0-based half-open == 1-based inclusive end; tabio.read('seg') shifts start back -1).
    pscbs_df["bin_start"] = pscbs_df["bin_start"] + 1
    pscbs_df["x"] = pscbs_df["x"] + 1

    # Keep all on-target bins; asymmetrically bound off-target Antitarget bins to
    # [antitarget_min, antitarget_max] (default [-4.0, +1.2]): retains intronic homdel bins
    # (e.g., CDKN2A down to -4.0) and arm-level CN=3/4 gains while filtering positive off-target
    # capture/PoN spikes (> +1.2) that otherwise create spurious focal amplifications.
    is_target = ~pscbs_df["gene"].isin(OFFTARGET_LABELS)
    if wgs_mode:
        pscbs_df = pscbs_df[pscbs_df["logR"].between(-5.0, 7.0)]
    else:
        pscbs_df = pscbs_df[is_target | pscbs_df["logR"].between(antitarget_min, antitarget_max)]

    pscbs_df = pscbs_df.sort_values(["chromosome", "x"]).reset_index(drop=True)
    return pscbs_df


def _compute_wave_adaptive_threshold(
    var_df: pd.DataFrame,
    base_threshold: float = 1.5,
    wave_mult: float = 7.0,
    max_threshold: float = 6.0,
    block_size: int = 50,
    wgs_mode: bool = False,
) -> tuple[float, dict]:
    """Scale PSCBS undoTCN upward for regional GC/FFPE waves (pure wave-adaptive scaling).

    Measures `all_diff_sd` (lag-1 diff MAD / sqrt(2) across autosomal bins), `targ_diff_sd`
    (logged diagnostically across on-target bins), and `wave_sd` (lag-1 diff MAD / sqrt(2)
    across non-overlapping 50-bin target medians). Because PSCBS already multiplies `undoTCN`
    by bin-level SD, scaling strictly by `wave_mult * wave_sd / all_diff_sd` suppresses broad
    GC/FFPE waves without double-counting bin noise or erasing focal CDKN2A/REL alterations.
    """
    stats = {
        "mode": "wgs_fixed" if (wgs_mode or wave_mult <= 0.0) else "wave_adaptive",
        "base_threshold": float(base_threshold),
        "all_diff_sd": None,
        "targ_diff_sd": None,
        "wave50_sd": None,
        "wave_ratio": None,
        "undo_tcn": float(base_threshold),
    }
    if wgs_mode or wave_mult <= 0.0:
        return float(base_threshold), stats

    # Deduplicate SNP-expanded WES rows back to unique autosomal bins
    auto = var_df[var_df["chromosome"].between(1, 22)].drop_duplicates(
        subset=["chromosome", "bin_start"]
    )
    if len(auto) < block_size * 4:
        return float(base_threshold), stats

    ct = auto["logR"].to_numpy(dtype=float).clip(-4.0, 4.0)
    chroms = auto["chromosome"].to_numpy()
    is_target = ~auto["gene"].isin(OFFTARGET_LABELS).to_numpy()

    all_diffs = []
    targ_diffs = []
    block_diffs = []
    for ch in np.unique(chroms):
        mask = chroms == ch
        c_ct = ct[mask]
        if len(c_ct) >= 10:
            all_diffs.append(np.diff(c_ct))
        t_ct = c_ct[is_target[mask]]
        if len(t_ct) >= 10:
            targ_diffs.append(np.diff(t_ct))
        n_blk = len(t_ct) // block_size
        if n_blk >= 4:
            meds = np.median(t_ct[: n_blk * block_size].reshape(n_blk, block_size), axis=1)
            block_diffs.append(np.diff(meds))

    if not all_diffs or not block_diffs:
        return float(base_threshold), stats

    def _diff_sd(parts):
        d = np.concatenate(parts)
        med = np.median(d)
        return float(np.median(np.abs(d - med)) * 1.4826 / np.sqrt(2.0))

    all_diff_sd = _diff_sd(all_diffs)
    targ_diff_sd = _diff_sd(targ_diffs) if targ_diffs else all_diff_sd
    wave_sd = _diff_sd(block_diffs)
    if all_diff_sd <= 0.0:
        return float(base_threshold), stats

    ratio = wave_sd / all_diff_sd
    wave_t = float(wave_mult) * ratio
    cap = max(float(base_threshold), float(max_threshold))
    eff_t = round(min(cap, max(float(base_threshold), wave_t)), 3)
    stats.update(
        {
            "all_diff_sd": round(all_diff_sd, 4),
            "targ_diff_sd": round(targ_diff_sd, 4),
            "wave50_sd": round(wave_sd, 4),
            "wave_ratio": round(ratio, 4),
            "wave_t": round(wave_t, 3),
            "undo_tcn": eff_t,
        }
    )
    logging.info(
        "Wave-adaptive undoTCN: base=%.2f, all_diff_sd=%.3f, targ_diff_sd=%.3f, wave%d_sd=%.3f "
        "(ratio=%.2f, wave_t=%.2f) -> undoTCN=%.2f",
        base_threshold,
        all_diff_sd,
        targ_diff_sd,
        block_size,
        wave_sd,
        ratio,
        wave_t,
        eff_t,
    )
    return eff_t, stats


def _weighted_median_np(vals: np.ndarray, weights: np.ndarray) -> float:
    ok = np.isfinite(vals) & np.isfinite(weights) & (weights > 0)
    if not np.any(ok):
        return float(np.nanmedian(vals))
    v = vals[ok]
    w = weights[ok]
    order = np.argsort(v)
    v = v[order]
    w = w[order]
    cw = np.cumsum(w)
    idx = int(np.searchsorted(cw, 0.5 * cw[-1]))
    return float(v[min(idx, len(v) - 1)])


def _apply_empirical_ivw_antitarget(var_df: pd.DataFrame) -> tuple[pd.DataFrame, dict]:
    """Scale WES off-target bin weights by empirical (targ_var / anti_var) clipped to [0.01, 1.0]."""
    auto = var_df[var_df["chromosome"].between(1, 22)].drop_duplicates(
        subset=["chromosome", "bin_start"]
    )
    is_t = ~auto["gene"].isin(OFFTARGET_LABELS).to_numpy()
    if int(is_t.sum()) < 200 or int((~is_t).sum()) < 200:
        return var_df, {"ivw_applied": False, "ivw_anti_scale": 1.0}

    def _class_diff_sd(sub_df):
        parts = []
        for _, g in sub_df.groupby("chromosome", sort=False):
            if len(g) >= 10:
                parts.append(np.diff(g["logR"].to_numpy(dtype=float).clip(-4.0, 4.0)))
        if not parts:
            return np.nan
        d = np.concatenate(parts)
        med = np.median(d)
        return float(np.median(np.abs(d - med)) * 1.4826 / np.sqrt(2.0))

    t_sd = _class_diff_sd(auto[is_t])
    a_sd = _class_diff_sd(auto[~is_t])
    if not (np.isfinite(t_sd) and np.isfinite(a_sd) and t_sd > 0 and a_sd > 0):
        return var_df, {"ivw_applied": False, "ivw_anti_scale": 1.0}

    med_wt_t = float(auto.loc[is_t, "weight"].median())
    med_wt_a = float(auto.loc[~is_t, "weight"].median())
    target_ratio = float(np.clip((t_sd / a_sd) ** 2, 0.01, 1.0))
    cur_ratio = max(med_wt_a / max(med_wt_t, 1e-6), 1e-3)
    scale = float(np.clip(target_ratio / cur_ratio, 0.01, 1.0))

    out = var_df.copy()
    is_anti_row = out["gene"].isin(OFFTARGET_LABELS).to_numpy()
    out.loc[is_anti_row, "weight"] = np.clip(
        out.loc[is_anti_row, "weight"].to_numpy(dtype=float) * scale, 1e-5, 1.0
    )
    info = {
        "ivw_applied": True,
        "ivw_targ_sd": round(t_sd, 4),
        "ivw_anti_sd": round(a_sd, 4),
        "ivw_target_ratio": round(target_ratio, 4),
        "ivw_anti_scale": round(scale, 4),
    }
    logging.info(
        "Empirical IVW Antitarget calibration: targ_sd=%.3f, anti_sd=%.3f -> target_ratio=%.3f (scale=%.3f)",
        t_sd, a_sd, target_ratio, scale,
    )
    return out, info


def _compute_wave_adaptive_threshold_weighted(
    var_df: pd.DataFrame,
    base_threshold: float = 1.5,
    wave_mult: float = 7.0,
    max_threshold: float = 6.0,
    block_size: int = 50,
    wgs_mode: bool = False,
) -> tuple[float, dict]:
    """Weighted wave-adaptive undoTCN scaling for WES WPSCBS."""
    stats = {
        "mode": "wgs_fixed" if (wgs_mode or wave_mult <= 0.0) else "wave_adaptive_weighted",
        "base_threshold": float(base_threshold),
        "all_diff_sd": None,
        "w_diff_sd": None,
        "targ_diff_sd": None,
        "wave50_sd": None,
        "wave_ratio": None,
        "undo_tcn": float(base_threshold),
    }
    if wgs_mode or wave_mult <= 0.0:
        return float(base_threshold), stats

    auto = var_df[var_df["chromosome"].between(1, 22)].drop_duplicates(
        subset=["chromosome", "bin_start"]
    )
    if len(auto) < block_size * 4:
        return float(base_threshold), stats

    ct = auto["logR"].to_numpy(dtype=float).clip(-4.0, 4.0)
    wt = np.clip(auto["weight"].to_numpy(dtype=float), 1e-6, 1.0)
    chroms = auto["chromosome"].to_numpy()
    is_target = ~auto["gene"].isin(OFFTARGET_LABELS).to_numpy()

    all_diffs, w_diffs, w_pairs, targ_diffs, block_diffs = [], [], [], [], []
    for ch in np.unique(chroms):
        mask = chroms == ch
        c_ct = ct[mask]
        c_wt = wt[mask]
        if len(c_ct) >= 10:
            dc = np.diff(c_ct)
            wp = (2.0 * c_wt[:-1] * c_wt[1:]) / (c_wt[:-1] + c_wt[1:])
            all_diffs.append(dc)
            w_diffs.append(dc)
            w_pairs.append(wp)
        t_ct = c_ct[is_target[mask]]
        if len(t_ct) >= 10:
            targ_diffs.append(np.diff(t_ct))
        n_blk = len(t_ct) // block_size
        if n_blk >= 4:
            meds = np.median(t_ct[: n_blk * block_size].reshape(n_blk, block_size), axis=1)
            block_diffs.append(np.diff(meds))

    if not all_diffs or not block_diffs:
        return float(base_threshold), stats

    def _diff_sd(parts):
        d = np.concatenate(parts)
        med = np.median(d)
        return float(np.median(np.abs(d - med)) * 1.4826 / np.sqrt(2.0))

    d_all = np.concatenate(w_diffs)
    wp_all = np.concatenate(w_pairs)
    w_med = _weighted_median_np(d_all, wp_all)
    w_mad = _weighted_median_np(np.abs(d_all - w_med), wp_all)
    w_diff_sd = float(w_mad * 1.4826 / np.sqrt(2.0))

    all_diff_sd = _diff_sd(all_diffs)
    targ_diff_sd = _diff_sd(targ_diffs) if targ_diffs else all_diff_sd
    wave_sd = _diff_sd(block_diffs)
    if w_diff_sd <= 0.0:
        return float(base_threshold), stats

    ratio = wave_sd / w_diff_sd
    wave_t = float(wave_mult) * ratio
    cap = max(float(base_threshold), float(max_threshold))
    eff_t = round(min(cap, max(float(base_threshold), wave_t)), 3)
    stats.update(
        {
            "all_diff_sd": round(all_diff_sd, 4),
            "w_diff_sd": round(w_diff_sd, 4),
            "targ_diff_sd": round(targ_diff_sd, 4),
            "wave50_sd": round(wave_sd, 4),
            "wave_ratio": round(ratio, 4),
            "wave_t": round(wave_t, 3),
            "undo_tcn": eff_t,
        }
    )
    logging.info(
        "Weighted wave-adaptive undoTCN: base=%.2f, w_diff_sd=%.3f, all_diff_sd=%.3f, "
        "targ_diff_sd=%.3f, wave%d_sd=%.3f (ratio=%.2f, wave_t=%.2f) -> undoTCN=%.2f",
        base_threshold, w_diff_sd, all_diff_sd, targ_diff_sd, block_size, wave_sd, ratio, wave_t, eff_t,
    )
    return eff_t, stats


def do_segmentation(
    cnarr: CNA,
    method: str,
    threshold: Optional[float] = None,
    variants: Optional[VariantArray] = None,
    skip_low: bool = False,
    skip_outliers: float = 10,
    min_weight: float = 0.1,
    save_dataframe: bool = False,
    rscript_path: str = "Rscript",
    processes: int = 1,
    smooth_cbs: bool = False,
    output_prefix: str = "",
    wgs_mode: bool = False,
    base_threshold: float = 1.5,
    wave_mult: float = 7.0,
    max_threshold: float = 6.0,
    antitarget_min: float = -4.0,
    antitarget_max: float = 1.2,
    merge_desert_max_targets: int = 0,
    merge_desert_max_len: int = 5_000_000,
    weighted_pscbs: bool = True,
    ivw_antitarget: bool = True,
    min_width: int = 5,
    sdundo_sd_mode: str = "unweighted",
    sdundo_se_w0: float = 0.0,
    r_lib_dnacopy: str = "",
):
    """Infer copy number segments from the given coverage table."""
    if method not in SEGMENT_METHODS:
        raise ValueError(
            "'method' must be one of: "
            + ", ".join(SEGMENT_METHODS)
            + "; got: "
            + repr(method)
        )

    if threshold is None and method != "pscbs":
        threshold = {
            "cbs": 0.0001,
            "flasso": 0.0001,
            "haar": 0.0001,
        }.get(method)
    msg = "Segmenting with method " + repr(method)
    if method == "pscbs":
        if threshold is not None:
            msg += f", fixed undoTCN={threshold} (explicit -t override)"
        else:
            msg += f", wave-adaptive undoTCN (base={base_threshold}, mult={wave_mult}, max={max_threshold})"
    elif threshold is not None:
        if method.startswith("hmm"):
            msg += f", smoothing window size {threshold},"
        else:
            msg += f", significance threshold {threshold},"
    msg += f" in {processes} processes"
    logging.info(msg)

    cna = _do_segmentation(
        cnarr,
        method,
        threshold,
        variants,
        skip_low,
        skip_outliers,
        min_weight,
        save_dataframe,
        rscript_path,
        processes=processes,
        smooth_cbs=smooth_cbs,
        wgs_mode=wgs_mode,
        output_prefix=output_prefix,
        base_threshold=base_threshold,
        wave_mult=wave_mult,
        max_threshold=max_threshold,
        antitarget_min=antitarget_min,
        antitarget_max=antitarget_max,
        merge_desert_max_targets=merge_desert_max_targets,
        merge_desert_max_len=merge_desert_max_len,
        weighted_pscbs=weighted_pscbs,
        ivw_antitarget=ivw_antitarget,
        min_width=min_width,
        sdundo_sd_mode=sdundo_sd_mode,
        sdundo_se_w0=sdundo_se_w0,
        r_lib_dnacopy=r_lib_dnacopy,
    )
    if save_dataframe:
        cna, rstr = cna
        rstr = rstr.decode("utf-8") if isinstance(rstr, bytes) else str(rstr)

    cna.sort_columns()
    if save_dataframe:
        return cna, rstr
    return cna


def _do_segmentation(
    cnarr: CNA,
    method: str,
    threshold: Optional[float],
    variants: Optional[VariantArray] = None,
    skip_low: bool = False,
    skip_outliers: float = 10,
    min_weight: float = 0.0,
    save_dataframe: bool = False,
    rscript_path: str = "Rscript",
    processes: int = 1,
    smooth_cbs: bool = False,
    wgs_mode: bool = False,
    output_prefix: str = "",
    base_threshold: float = 1.5,
    wave_mult: float = 7.0,
    max_threshold: float = 6.0,
    antitarget_min: float = -4.0,
    antitarget_max: float = 1.2,
    merge_desert_max_targets: int = 0,
    merge_desert_max_len: int = 5_000_000,
    weighted_pscbs: bool = True,
    ivw_antitarget: bool = True,
    min_width: int = 5,
    sdundo_sd_mode: str = "unweighted",
    sdundo_se_w0: float = 0.0,
    r_lib_dnacopy: str = "",
):
    """Filter bins, invoke R PSCBS via CLI arguments, and transfer fields per chromosome."""
    if not len(cnarr):
        return (cnarr, "") if save_dataframe else cnarr

    # Detect original chromosome naming style ('chr1' vs '1') to restore after PSCBS
    has_chr_prefix = bool(
        cnarr["chromosome"].astype(str).str.lower().str.startswith("chr").any()
    )
    chr_prefix = "chr" if has_chr_prefix else ""

    filtered_cn = cnarr.copy()
    # Filter by bin weights first so zero/near-zero weight unmappable bins cannot
    # form false runs that rescue neighboring diploid Antitarget bins.
    if min_weight:
        weight_too_low = (filtered_cn["weight"] < min_weight).fillna(True)
    else:
        weight_too_low = (filtered_cn["weight"] == 0).fillna(True)
    n_weight_too_low = int(weight_too_low.sum()) if len(weight_too_low) else 0
    if n_weight_too_low:
        filtered_cn = filtered_cn[~weight_too_low]
        if min_weight:
            logging.debug(
                "Dropped %d bins with weight below %s", n_weight_too_low, min_weight
            )
        else:
            logging.debug("Dropped %d bins with zero weight", n_weight_too_low)

    # Filter isolated zero/near-zero bins while rescuing focal homozygous deletions
    if skip_low:
        filtered_cn = drop_low_coverage_run_aware(
            filtered_cn, require_target=(not wgs_mode)
        )
    # Filter isolated rolling-quantile outlier spikes while protecting focal runs
    if skip_outliers:
        filtered_cn = drop_outliers(filtered_cn, 50, skip_outliers)

    if len(filtered_cn) != len(cnarr):
        msg = f"Dropped {len(cnarr) - len(filtered_cn)} / {len(cnarr)} bins"
        if cnarr["chromosome"].iat[0] == cnarr["chromosome"].iat[-1]:
            msg += " on chromosome " + str(cnarr["chromosome"].iat[0])
        logging.info(msg)
    if not len(filtered_cn):
        return (filtered_cn, "") if save_dataframe else filtered_cn

    use_wpscbs = bool((method == "pscbs") and weighted_pscbs and (not wgs_mode))
    rscript = PSCBS.WPSCBS_RSCRIPT if use_wpscbs else {"pscbs": PSCBS.PSCBS_RSCRIPT}[method]

    # Merge 0-indexed bins and variants (safe when variants is None), then shift to 1-indexed
    vcf_df = variants.data if variants is not None else None
    var_df = merge_logR_baf(
        filtered_cn.data,
        vcf_df,
        wgs_mode,
        antitarget_min=antitarget_min,
        antitarget_max=antitarget_max,
    )

    ivw_info = {"ivw_applied": False, "ivw_anti_scale": 1.0}
    if use_wpscbs and ivw_antitarget:
        var_df, ivw_info = _apply_empirical_ivw_antitarget(var_df)

    resolved_dnacopy_lib = ""
    if use_wpscbs:
        resolved_dnacopy_lib = ensure_patched_dnacopy(
            rscript_path=rscript_path,
            explicit_lib=r_lib_dnacopy,
        )

    seg_stats = None
    if method == "pscbs":
        if threshold is not None:
            eff_threshold = float(threshold)
            seg_stats = {"mode": "fixed", "undo_tcn": eff_threshold}
        elif use_wpscbs:
            eff_threshold, seg_stats = _compute_wave_adaptive_threshold_weighted(
                var_df,
                base_threshold=base_threshold,
                wave_mult=wave_mult,
                max_threshold=max_threshold,
                wgs_mode=wgs_mode,
            )
        else:
            eff_threshold, seg_stats = _compute_wave_adaptive_threshold(
                var_df,
                base_threshold=base_threshold,
                wave_mult=wave_mult,
                max_threshold=max_threshold,
                wgs_mode=wgs_mode,
            )
        if seg_stats is not None:
            seg_stats["engine"] = "wpscbs" if use_wpscbs else "pscbs_unweighted"
            seg_stats["min_width"] = int(min_width)
            if use_wpscbs:
                seg_stats["sdundo_sd_mode"] = str(sdundo_sd_mode)
                seg_stats["sdundo_se_w0"] = float(sdundo_se_w0)
                seg_stats.update(ivw_info)
    else:
        eff_threshold = threshold

    workers = processes if (processes and processes > 0) else 1
    with tempfile.NamedTemporaryFile(suffix=".cnr", mode="w+t") as tmp:
        var_df.to_csv(tmp, index=False, sep="\t", float_format="%.6g")
        tmp.flush()
        with core.temp_write_text(rscript, mode="w+t") as script_fname:
            cmd = [
                rscript_path,
                "--no-restore",
                "--no-environ",
                script_fname,
                tmp.name,
                str(cnarr.sample_id),
                str(eff_threshold),
                str(output_prefix or ""),
                str(workers),
                chr_prefix,
            ]
            if use_wpscbs:
                cmd.extend([
                    str(int(min_width)),
                    str(resolved_dnacopy_lib),
                    str(sdundo_sd_mode),
                    f"{float(sdundo_se_w0):.4f}",
                ])
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                if proc.stderr:
                    sys.stderr.write("=== Rscript PSCBS stderr ===\n")
                    sys.stderr.write(proc.stderr)
                    if not proc.stderr.endswith("\n"):
                        sys.stderr.write("\n")
                    sys.stderr.flush()
                err_tail = (proc.stderr or "").strip().splitlines()[-15:]
                raise RuntimeError(
                    f"Rscript PSCBS failed (exit {proc.returncode}):\n"
                    f"$ {' '.join(cmd)}\n"
                    + ("\n".join(err_tail) if err_tail else "(no stderr output)")
                )
            seg_out = proc.stdout
            if seg_stats is not None:
                for line in (proc.stderr or "").splitlines():
                    if "WPSCBS summary" in line:
                        seg_stats["r_diag"] = line.strip()
                        logging.info("%s", line.strip())

    if output_prefix and seg_stats is not None:
        try:
            out_dir = Path(output_prefix)
            out_dir.mkdir(parents=True, exist_ok=True)
            (out_dir / f"{cnarr.sample_id}_seg_stats.json").write_text(
                json.dumps(seg_stats, indent=2) + "\n"
            )
        except Exception as exc:
            logging.warning("Could not write seg_stats.json: %s", exc)

    # Convert R SEG table stdout back into a 0-indexed CNVkit CopyNumArray
    seg_text = seg_out.decode("utf-8") if isinstance(seg_out, bytes) else str(seg_out)
    segarr = tabio.read(StringIO(seg_text), "seg", into=CNA)
    segarr.meta = cnarr.meta.copy()

    # Transfer gene names, weights, and depths PER CHROMOSOME so each chromosome's
    # endpoints snap to its own bins (prevents female chrX end-coordinate corruption).
    seg_by_chrom = {chrom: sub for chrom, sub in segarr.by_chromosome()}
    transferred_parts = []
    total_desert_merged = 0
    for chrom, subcn in cnarr.by_chromosome():
        subseg = seg_by_chrom.get(chrom)
        if subseg is None or not len(subseg):
            continue
        if (not wgs_mode) and merge_desert_max_targets >= 0:
            subseg, n_m = merge_desert_segments(
                subseg,
                subcn,
                max_targets=merge_desert_max_targets,
                max_len=merge_desert_max_len,
            )
            total_desert_merged += n_m
        transferred_parts.append(transfer_fields(subseg, subcn).data)
    if total_desert_merged:
        logging.info(
            "Merged %d short off-target desert segment(s) (<=%d targets, <%g Mb).",
            total_desert_merged,
            merge_desert_max_targets,
            merge_desert_max_len / 1e6,
        )

    if transferred_parts:
        segarr = segarr.as_dataframe(pd.concat(transferred_parts, ignore_index=True))
        segarr.meta = cnarr.meta.copy()

    if save_dataframe:
        return segarr, seg_out
    return segarr


def __main__(args: argparse.Namespace) -> None:
    """CLI entry point: load `.cnr` and optional hetSNP VCF, run PSCBS, and write `.cns`."""
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    cnarr = read_cna(args.filename)
    variants = None
    if args.vcf:
        # Use CLI-supplied depth and zygosity thresholds (defaults match pre-filtered germline VCFs)
        variants = load_het_snps(
            args.vcf,
            args.sample_id,
            args.normal_id,
            args.min_variant_depth,
            args.zygosity_freq,
        )
    results = do_segmentation(
        cnarr,
        args.method,
        args.threshold,
        variants=variants,
        skip_low=args.drop_low_coverage,
        skip_outliers=args.drop_outliers,
        save_dataframe=bool(args.dataframe),
        rscript_path=args.rscript_path,
        processes=args.processes,
        output_prefix=args.output_prefix or "",
        wgs_mode=bool(args.wgs),
        base_threshold=args.base_threshold,
        wave_mult=args.wave_mult,
        max_threshold=args.max_threshold,
        antitarget_min=args.antitarget_min,
        antitarget_max=args.antitarget_max,
        merge_desert_max_targets=args.merge_desert_max_targets,
        merge_desert_max_len=args.merge_desert_max_len,
        weighted_pscbs=(not args.unweighted_pscbs),
        ivw_antitarget=(not args.no_ivw_antitarget),
        min_width=args.min_width,
        sdundo_sd_mode=args.sdundo_sd_mode,
        sdundo_se_w0=args.sdundo_se_w0,
        r_lib_dnacopy=args.r_lib_dnacopy,
    )
    if args.dataframe:
        segments, dframe = results
        with open(args.dataframe, "w") as handle:
            handle.write(dframe)
        logging.info("Wrote %s", args.dataframe)
    else:
        segments = results
    tabio.write(segments, args.output or segments.sample_id + ".cns")


P_segment = argparse.ArgumentParser(
    description="CNVkit, a command-line toolkit for copy number analysis.",
)

P_segment.add_argument(
    "--wgs", action="store_true", help="Enable WGS processing mode"
)
P_segment.add_argument(
    "filename", help="Bin-level log2 ratios (.cnr file), as produced by 'fix'."
)
P_segment.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output table file name (CNR-like table of segments, .cns).",
)
P_segment.add_argument(
    "-d",
    "--dataframe",
    help="""File name to save the raw R dataframe emitted by PSCBS. (Useful
            for debugging.)""",
)
P_segment.add_argument(
    "--output_prefix",
    default="",
    help="""Directory path to save the diagnostic PSCBS track PDF (empty skips PDF).""",
)
P_segment.add_argument(
    "-m",
    "--method",
    default="pscbs",
    help="""Segmentation method [Default: %(default)s]""",
)
P_segment.add_argument(
    "-t",
    "--threshold",
    type=float,
    help="""Force a fixed undoTCN threshold for PSCBS segmentation (disables
            wave-adaptive scaling when specified). [Default: wave-adaptive]""",
)
P_segment.add_argument(
    "--base-threshold",
    type=float,
    default=1.5,
    help="""Floor undoTCN used by wave-adaptive mode when -t/--threshold is
            not specified. [Default: %(default)g]""",
)
P_segment.add_argument(
    "--wave-mult",
    type=float,
    default=7.0,
    help="""Multiplier on (wave50_sd / all_diff_sd) for WES wave-adaptive undoTCN
            scaling (when -t is not set). Set to 0 to disable wave scaling. [Default: %(default)g]""",
)
P_segment.add_argument(
    "--max-threshold",
    type=float,
    default=6.0,
    help="""Upper cap for WES wave-adaptive undoTCN scaling. [Default: %(default)g]""",
)
P_segment.add_argument(
    "--antitarget-min",
    type=float,
    default=-4.0,
    help="""Lower log2 bound for WES Antitarget bins passed to PSCBS (retains intronic
            focal deletions such as CDKN2A). [Default: %(default)g]""",
)
P_segment.add_argument(
    "--antitarget-max",
    type=float,
    default=1.2,
    help="""Upper log2 bound for WES Antitarget bins passed to PSCBS (suppresses positive
            off-target capture/PoN spikes while keeping arm-level gains). [Default: %(default)g]""",
)
P_segment.add_argument(
    "--merge-desert-max-targets",
    type=int,
    default=0,
    help="""Post-PSCBS WES cleanup: absorb short (< --merge-desert-max-len) off-target
            segments containing at most this many on-target bins into flanking segments.
            Set to -1 to disable. [Default: %(default)d]""",
)
P_segment.add_argument(
    "--merge-desert-max-len",
    type=int,
    default=5_000_000,
    help="""Maximum length in bp of off-target desert segments eligible for post-PSCBS
            merging. [Default: %(default)d]""",
)
P_segment.add_argument(
    "--unweighted-pscbs",
    action="store_true",
    help="""Use legacy unweighted Non-Paired PSCBS instead of weighted WES PSCBS
            (WGS mode always uses unweighted PSCBS).""",
)
P_segment.add_argument(
    "--no-ivw-antitarget",
    action="store_true",
    help="""Disable per-sample empirical inverse-variance calibration of WES Antitarget
            weights in weighted PSCBS.""",
)
P_segment.add_argument(
    "--min-width",
    type=int,
    default=5,
    help="""Minimum bin width for weighted TCN CBS segmentation. [Default: %(default)d]""",
)
P_segment.add_argument(
    "--sdundo-sd-mode",
    choices=["unweighted", "weighted"],
    default="unweighted",
    help="""Trimmed-SD scale used for weighted-median sdundo merging [Default: %(default)s].""",
)
P_segment.add_argument(
    "--sdundo-se-w0",
    type=float,
    default=0.0,
    help="""Optional finite-sample SE penalty W0 in sdundo cutoff * sqrt(1 + W0 / W_min)
            [Default: %(default)g].""",
)
P_segment.add_argument(
    "--r-lib-dnacopy",
    default="",
    help="""Optional explicit R library directory containing patched DNAcopy >= 1.86.0.9001
            (auto-resolved/compiled offline from workflow/vendor/ when omitted).""",
)
P_segment.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop isolated very-low-coverage bins before segmentation while rescuing
            contiguous focal deletions.""",
)
P_segment.add_argument(
    "--drop-outliers",
    metavar="FACTOR",
    type=float,
    default=3,
    help="""Drop isolated outlier bins more than this many multiples of the 95th quantile away
            from the average within a rolling window (contiguous >=4-bin focal runs are protected).
            Set to 0 for no outlier filtering. [Default: %(default)g]""",
)
P_segment.add_argument(
    "--rscript-path",
    metavar="PATH",
    default="Rscript",
    help="""Path to the Rscript executable to use for running R code. [Default: %(default)s]""",
)
P_segment.add_argument(
    "-p",
    "--processes",
    nargs="?",
    type=int,
    const=1,
    default=1,
    help="""Number of parallel R workers for PSCBS. [Default: 1]""",
)

P_segment_vcf = P_segment.add_argument_group(
    "To additionally segment SNP b-allele frequencies"
)
P_segment_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="VCF_filepath",
    help="""VCF file name containing variants for segmentation by allele
            frequencies.""",
)
P_segment_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Specify the name of the sample in the VCF (-v/--vcf) to use for b-allele
            frequency extraction.""",
)
P_segment_vcf.add_argument(
    "-n",
    "--normal-id",
    help="""Corresponding normal sample ID in the input VCF (-v/--vcf).""",
)
P_segment_vcf.add_argument(
    "--min-variant-depth",
    type=int,
    default=0,
    help="""Minimum read depth for a SNV to be loaded from VCF. [Default: %(default)s]""",
)
P_segment_vcf.add_argument(
    "-z",
    "--zygosity-freq",
    metavar="ALT_FREQ",
    nargs="?",
    type=float,
    const=0.05,
    default=0.05,
    help="""Ignore VCF's genotypes (GT field) and instead infer zygosity from allele
            frequencies. [Default: %(default)s]""",
)

P_segment.set_defaults(func=__main__)
if __name__ == "__main__":
    args = P_segment.parse_args()
    __main__(args)
