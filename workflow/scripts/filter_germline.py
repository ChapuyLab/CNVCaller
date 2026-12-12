#!/usr/bin/env python3
"""Extract high-confidence heterozygous germline SNPs for BAF segmentation & calibration.

Invoked by Snakemake rules `filterGermline` (Pass 1) and `filterGermline_high_purity`
(Pass 2, widening tumor-only AF bounds from `(0.15, 0.85)` to `(0.05, 0.95)`) via
`shell:` (pure Python stdlib, zero Snakemake/conda dependencies) so they run directly
under the master container without spawning nested sub-Snakemakes.
"""

import argparse
import contextlib
import gzip
import os
import shutil
import statistics
import subprocess
from pathlib import Path


IGNORE_FILTERS = {
    "blatReject", "clustered_events", "t_lod", "str_contraction",
    "read_position", "position", "fragment_length", "multiallelic", "clipping",
    "strand_artifact", "strand_bias", "slippage", "weak_evidence", "orientation",
    "haplotype",
}


@contextlib.contextmanager
def _smart_open(filename, mode="rt"):
    fname = str(filename)
    if fname.endswith(".gz") and mode in ("r", "rt"):
        decomp = shutil.which("pigz") or shutil.which("gzip")
        if decomp:
            proc = subprocess.Popen(
                [decomp, "-dc", fname],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
                bufsize=1024 * 1024,
            )
            try:
                yield proc.stdout
            finally:
                if proc.stdout:
                    proc.stdout.close()
                err = proc.stderr.read() if proc.stderr else ""
                if proc.stderr:
                    proc.stderr.close()
                rc = proc.wait()
                if rc not in (0, -13, 141):
                    raise RuntimeError(f"{decomp} -dc {fname} failed (rc={rc}): {err}")
            return
        with gzip.open(fname, mode) as fh:
            yield fh
        return
    with (gzip.open(fname, mode) if fname.endswith(".gz") else open(fname, mode)) as fh:
        yield fh


def _norm_chrom(chrom):
    c = str(chrom).strip()
    return c[3:] if c.lower().startswith("chr") else c


def _parse_sample_dp_alt_af(format_str, sample_str, ref_allele, alt_allele):
    fmt = format_str.split(":")
    vals = sample_str.split(":")
    fmap = {k: vals[idx] for idx, k in enumerate(fmt) if idx < len(vals)}

    ref_cnt = None
    alt_cnt = None
    dp = None
    af = None

    ad_raw = fmap.get("AD")
    if ad_raw and ad_raw != ".":
        parts = ad_raw.split(",")
        if len(parts) >= 2 and parts[0] != "." and parts[1] != ".":
            try:
                ref_cnt = int(parts[0])
                alt_cnt = int(parts[1])
                dp = ref_cnt + alt_cnt
            except ValueError:
                return None, None, None

    if dp is None and len(ref_allele) == 1 and len(alt_allele) == 1:
        rk = ref_allele.upper() + "U"
        ak = alt_allele.upper() + "U"
        if rk in fmap and ak in fmap:
            try:
                ref_cnt = int(fmap[rk].split(",")[0])
                alt_cnt = int(fmap[ak].split(",")[0])
                dp = ref_cnt + alt_cnt
            except (ValueError, IndexError):
                return None, None, None

    af_raw = fmap.get("AF")
    if af_raw and af_raw != "." and "," not in af_raw:
        try:
            af = float(af_raw)
        except ValueError:
            af = None
    if af is None and dp and dp > 0 and alt_cnt is not None:
        af = alt_cnt / float(dp)

    if dp is None:
        dp_raw = fmap.get("DP")
        if dp_raw and dp_raw != ".":
            try:
                dp = int(dp_raw)
                if af is not None:
                    alt_cnt = int(round(dp * af))
            except ValueError:
                return None, None, None

    if dp is None or alt_cnt is None or af is None:
        return None, None, None
    return dp, alt_cnt, af


def _extract_global_af(info_field):
    for token in info_field.split(";"):
        if token.startswith("AF="):
            val = token[3:]
            if "," in val or val in ("", "."):
                return None
            try:
                return float(val)
            except ValueError:
                return None
    return None


def _recenter_tumor_sample_field(format_str, sample_str, ref_allele, alt_allele, bias_b):
    dp, alt, af = _parse_sample_dp_alt_af(format_str, sample_str, ref_allele, alt_allele)
    if dp is None or dp <= 0 or alt is None:
        return sample_str, None
    ref_cnt = dp - alt
    if ref_cnt <= 0 and alt <= 0:
        return sample_str, None
    alt_adj = alt / bias_b
    denom = ref_cnt + alt_adj
    if denom <= 0:
        return sample_str, None
    af_corr = alt_adj / denom
    alt_corr = int(round(dp * af_corr))
    alt_corr = max(0, min(dp, alt_corr))
    ref_corr = dp - alt_corr
    af_final = alt_corr / float(dp)

    fmt = format_str.split(":")
    vals = sample_str.split(":")
    if len(vals) < len(fmt):
        vals.extend(["."] * (len(fmt) - len(vals)))

    for idx, key in enumerate(fmt):
        if key == "AD" and vals[idx] != ".":
            ad_parts = vals[idx].split(",")
            if len(ad_parts) >= 2:
                ad_parts[0] = str(ref_corr)
                ad_parts[1] = str(alt_corr)
                vals[idx] = ",".join(ad_parts)
        elif key == "AF" and vals[idx] != "." and "," not in vals[idx]:
            vals[idx] = "{:.4f}".format(af_final)
    return ":".join(vals), af_final


def run_filter_germline(
    tumor_vcf,
    germline_db,
    g1000_path,
    out_vcf,
    log_path,
    wgs_mode_flag,
    rg_normal_name,
    rg_tumor_name,
    high_purity_flag,
    cell_line_flag,
    recenter_baf_flag,
):
    """Filter VCF to high-confidence heterozygous germline SNPs, writing output atomically."""
    # Load optional ASCAT G1000 loci whitelist (`norm_chrom:pos`) in WGS mode
    g1000_loci = set()
    if wgs_mode_flag and g1000_path:
        with _smart_open(g1000_path, "rt") as handle:
            for line in handle:
                parts = line.strip().split("\t")
                if len(parts) >= 2:
                    g1000_loci.add("{}:{}".format(_norm_chrom(parts[0]), parts[1]))

    # In tumor-only mode, build lookup set of common 1000G SNPs (global AF > 0.001)
    germline_snv = set()
    if not rg_normal_name:
        with _smart_open(germline_db, "rt") as handle:
            if str(germline_db).endswith(".txt") or ".txt." in str(germline_db):
                add_snv = germline_snv.add
                for line in handle:
                    s = line.strip()
                    if not s:
                        continue
                    if s[:3].lower() == "chr":
                        s = s[3:]
                    add_snv(s)
            else:
                add_snv = germline_snv.add
                for line in handle:
                    if line[0] == "#":
                        continue
                    cols = line.split("\t", 8)
                    if len(cols) < 8:
                        continue
                    af_val = _extract_global_af(cols[7])
                    if af_val is not None and af_val > 0.001:
                        c0 = cols[0]
                        if c0[:3].lower() == "chr":
                            c0 = c0[3:]
                        add_snv(f"{c0}:{cols[1]}:{cols[3]}:{cols[4]}")

    def _af_in_tumor_only_window(af):
        if af is None:
            return False
        if cell_line_flag:
            return 0.01 < af < 0.99
        if high_purity_flag:
            return 0.05 < af < 0.95
        return 0.15 < af < 0.85

    def is_tumor_only_het(cols, tumor_index, check_af_window=True):
        dp, alt, af = _parse_sample_dp_alt_af(
            cols[8], cols[tumor_index], cols[3], cols[4]
        )
        if dp is None or dp <= 10 or alt <= 3:
            return False
        key = "{}:{}:{}:{}".format(_norm_chrom(cols[0]), cols[1], cols[3], cols[4])
        if key not in germline_snv:
            return False
        if not check_af_window:
            return 0.01 < af < 0.99
        return _af_in_tumor_only_window(af)

    def is_tumor_normal_het(cols, normal_index):
        if len(cols[3]) != 1 or len(cols[4]) != 1:
            return False
        dp, alt, af = _parse_sample_dp_alt_af(
            cols[8], cols[normal_index], cols[3], cols[4]
        )
        if dp is None:
            return False
        return dp > 10 and alt > 3 and 0.35 < af < 0.65

    tumor_index = None
    normal_index = None
    total_records = 0
    kept_records = 0
    autosomes = {str(i) for i in range(1, 23)}

    baf_log_note = "recenter_baf=False"

    target = Path(out_vcf)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp_vcf = target.with_name(".{}.{}.tmp".format(target.name, os.getpid()))

    try:
        if not recenter_baf_flag:
            with _smart_open(tumor_vcf, "rt") as handle, open(tmp_vcf, "wt") as handle_out:
                for line in handle:
                    if line.startswith("#"):
                        if line.startswith("#CHROM"):
                            header_cols = line.strip().split("\t")
                            if rg_tumor_name not in header_cols:
                                raise ValueError(
                                    "Tumor sample '{}' not found in VCF header columns: {}".format(
                                        rg_tumor_name, header_cols[9:]
                                    )
                                )
                            tumor_index = header_cols.index(rg_tumor_name)
                            if rg_normal_name:
                                if rg_normal_name not in header_cols:
                                    raise ValueError(
                                        "Normal sample '{}' not found in VCF header columns: {}".format(
                                            rg_normal_name, header_cols[9:]
                                        )
                                    )
                                normal_index = header_cols.index(rg_normal_name)
                        handle_out.write(line)
                        continue

                    if tumor_index is None:
                        raise ValueError("Input VCF is missing a '#CHROM' header line.")

                    total_records += 1
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) <= max(tumor_index, normal_index or 0):
                        continue

                    filter_tokens = set(cols[6].split(";"))
                    if filter_tokens & IGNORE_FILTERS:
                        continue

                    if not rg_normal_name:
                        keep = is_tumor_only_het(cols, tumor_index)
                    else:
                        keep = is_tumor_normal_het(cols, normal_index)

                    if keep and g1000_loci:
                        if "{}:{}".format(_norm_chrom(cols[0]), cols[1]) not in g1000_loci:
                            keep = False

                    if keep:
                        handle_out.write(line)
                        kept_records += 1
        else:
            # Streaming two-pass recenter-before-filter (O(1) VCF line memory, WGS-safe):
            # Pass 1 streams tumor_vcf to estimate capture-bias factor `bias_b` on clean
            # interior autosomal het-SNPs (DP >= 20, 0.20 <= raw_AF <= 0.80).
            est_ratios_norm = []
            est_ratios_tum = []
            raw_tum_afs = []

            with _smart_open(tumor_vcf, "rt") as handle:
                for line in handle:
                    if line.startswith("#"):
                        if line.startswith("#CHROM"):
                            header_cols = line.strip().split("\t")
                            if rg_tumor_name not in header_cols:
                                raise ValueError(
                                    "Tumor sample '{}' not found in VCF header columns: {}".format(
                                        rg_tumor_name, header_cols[9:]
                                    )
                                )
                            tumor_index = header_cols.index(rg_tumor_name)
                            if rg_normal_name:
                                if rg_normal_name not in header_cols:
                                    raise ValueError(
                                        "Normal sample '{}' not found in VCF header columns: {}".format(
                                            rg_normal_name, header_cols[9:]
                                        )
                                    )
                                normal_index = header_cols.index(rg_normal_name)
                        continue

                    if tumor_index is None:
                        raise ValueError("Input VCF is missing a '#CHROM' header line.")

                    cols = line.rstrip("\n").split("\t")
                    if len(cols) <= max(tumor_index, normal_index or 0):
                        continue
                    if _norm_chrom(cols[0]) not in autosomes or len(cols[3]) != 1 or len(cols[4]) != 1:
                        continue

                    filter_tokens = set(cols[6].split(";"))
                    if filter_tokens & IGNORE_FILTERS:
                        continue

                    if not rg_normal_name:
                        cand = is_tumor_only_het(cols, tumor_index, check_af_window=False)
                    else:
                        cand = is_tumor_normal_het(cols, normal_index)

                    if cand and g1000_loci:
                        if "{}:{}".format(_norm_chrom(cols[0]), cols[1]) not in g1000_loci:
                            cand = False

                    if cand:
                        t_dp, t_alt, t_af = _parse_sample_dp_alt_af(
                            cols[8], cols[tumor_index], cols[3], cols[4]
                        )
                        if t_dp is not None and t_dp >= 20 and t_alt is not None and 0.20 <= t_af <= 0.80:
                            t_ref = t_dp - t_alt
                            if t_ref > 0 and t_alt > 0:
                                est_ratios_tum.append(t_alt / float(t_ref))
                                raw_tum_afs.append(t_af)
                        if normal_index is not None:
                            n_dp, n_alt, n_af = _parse_sample_dp_alt_af(
                                cols[8], cols[normal_index], cols[3], cols[4]
                            )
                            if n_dp is not None and n_dp >= 20 and n_alt is not None and 0.20 <= n_af <= 0.80:
                                n_ref = n_dp - n_alt
                                if n_ref > 0 and n_alt > 0:
                                    est_ratios_norm.append(n_alt / float(n_ref))

            if len(est_ratios_norm) >= 500:
                bias_src = "matched_normal"
                bias_ratios = est_ratios_norm
            else:
                bias_src = "tumor_germline"
                bias_ratios = est_ratios_tum

            raw_med_af = statistics.median(raw_tum_afs) if raw_tum_afs else float("nan")
            apply_recenter = False
            bias_b = 1.0
            if len(bias_ratios) >= 500:
                raw_b = statistics.median(bias_ratios)
                est_med_af = raw_b / (1.0 + raw_b)
                if abs(est_med_af - 0.50) > 0.015:
                    bias_b = max(0.65, min(1.15, raw_b))
                    apply_recenter = True

            # Pass 2 streams tumor_vcf line-by-line: recenters first, then applies the
            # symmetric tumor-only AF window on `af_corr` so upper & lower LOH bands
            # are filtered identically without buffering VCF records in RAM.
            corr_tum_afs = []
            with _smart_open(tumor_vcf, "rt") as handle, open(tmp_vcf, "wt") as handle_out:
                for line in handle:
                    if line.startswith("#"):
                        if apply_recenter and line.startswith("#CHROM"):
                            handle_out.write(
                                "##CNVKIT_BAF_RECENTER=bias_b={:.6f};raw_med={:.4f};source={}\n".format(
                                    bias_b, raw_med_af, bias_src
                                )
                            )
                        handle_out.write(line)
                        continue

                    total_records += 1
                    cols = line.rstrip("\n").split("\t")
                    if len(cols) <= max(tumor_index, normal_index or 0):
                        continue

                    filter_tokens = set(cols[6].split(";"))
                    if filter_tokens & IGNORE_FILTERS:
                        continue

                    if not rg_normal_name:
                        keep = is_tumor_only_het(cols, tumor_index, check_af_window=(not apply_recenter))
                    else:
                        keep = is_tumor_normal_het(cols, normal_index)

                    if keep and g1000_loci:
                        if "{}:{}".format(_norm_chrom(cols[0]), cols[1]) not in g1000_loci:
                            keep = False

                    if not keep:
                        continue

                    if apply_recenter:
                        new_sample, af_corr = _recenter_tumor_sample_field(
                            cols[8], cols[tumor_index], cols[3], cols[4], bias_b
                        )
                        if (not rg_normal_name) and (not _af_in_tumor_only_window(af_corr)):
                            continue
                        cols[tumor_index] = new_sample
                        if (
                            af_corr is not None
                            and _norm_chrom(cols[0]) in autosomes
                            and len(cols[3]) == 1
                            and len(cols[4]) == 1
                            and 0.20 <= af_corr <= 0.80
                        ):
                            corr_tum_afs.append(af_corr)

                    handle_out.write("\t".join(cols) + "\n")
                    kept_records += 1

            corr_med_af = statistics.median(corr_tum_afs) if corr_tum_afs else raw_med_af
            baf_log_note = (
                "recenter_baf=True, applied={}, source={}, "
                "n_bias_snps={}, bias_b={:.4f}, "
                "raw_het_med_baf={:.4f}, corr_het_med_baf={:.4f}"
            ).format(apply_recenter, bias_src, len(bias_ratios), bias_b, raw_med_af, corr_med_af)

        os.replace(tmp_vcf, target)
    except Exception:
        if tmp_vcf.exists():
            tmp_vcf.unlink()
        raise

    Path(log_path).parent.mkdir(parents=True, exist_ok=True)
    Path(log_path).write_text(
        (
            "filterGermline completed: mode={}, "
            "high_purity={}, cell_line={}, "
            "total_variants={}, kept_het_snps={}, "
            "g1000_whitelist_size={}, {}\n"
        ).format(
            "tumor-normal" if rg_normal_name else "tumor-only",
            high_purity_flag,
            cell_line_flag,
            total_records,
            kept_records,
            len(g1000_loci),
            baf_log_note,
        )
    )


def main():
    parser = argparse.ArgumentParser(
        description="Filter VCF to high-confidence heterozygous germline SNPs."
    )
    parser.add_argument("--tumor-vcf", required=True, help="Input tumor (or paired) VCF.")
    parser.add_argument("--germline-db", default=None, help="1000G germline DB for tumor-only mode.")
    parser.add_argument("--g1000", default=None, help="Optional WGS ASCAT G1000 loci whitelist.")
    parser.add_argument("--out-vcf", required=True, help="Output filtered germline VCF.")
    parser.add_argument("--log", required=True, help="Output diagnostic log path.")
    parser.add_argument("--rg-tumor", required=True, help="Tumor sample column name in VCF.")
    parser.add_argument("--rg-normal", default="", help="Optional matched-normal sample name in VCF.")
    parser.add_argument("--wgs-mode", action="store_true", help="Enable WGS G1000 whitelist filtering.")
    parser.add_argument("--high-purity", action="store_true", help="Widen tumor-only AF window to (0.05, 0.95).")
    parser.add_argument("--cell-line", action="store_true", help="Widen tumor-only AF window to (0.01, 0.99).")
    parser.add_argument("--recenter-baf", action="store_true", help="Recenter capture-bias BAF in tumor column.")
    args = parser.parse_args()

    run_filter_germline(
        tumor_vcf=args.tumor_vcf,
        germline_db=args.germline_db or None,
        g1000_path=args.g1000 or None,
        out_vcf=args.out_vcf,
        log_path=args.log,
        wgs_mode_flag=args.wgs_mode,
        rg_normal_name=args.rg_normal or "",
        rg_tumor_name=args.rg_tumor,
        high_purity_flag=args.high_purity,
        cell_line_flag=args.cell_line,
        recenter_baf_flag=args.recenter_baf,
    )


if __name__ == "__main__":
    main()
