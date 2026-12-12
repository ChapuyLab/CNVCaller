#!/usr/bin/env python3
"""Format genome-wide copy-number plot titles at shell runtime.

Moves dynamic CSV/CNS/checkpoint-flag reads out of Snakemake `params:` lambdas
so Snakemake rule metadata remains 100% deterministic across DAG evaluations,
cluster group jobs, and single-pass or two-pass runs.
"""

import argparse
import csv
import math
import os
import shlex
from pathlib import Path


def norm_sex_label(raw_sex):
    """Normalize sex strings ('male'/'M'/'female'/'F') to compact display labels ('M'/'F')."""
    if not raw_sex:
        return ""
    s = str(raw_sex).strip().upper()
    if s in ("M", "MALE", "Y"):
        return "M"
    if s in ("F", "FEMALE", "X"):
        return "F"
    return str(raw_sex).strip()


def detect_sex_from_cns(cns_path):
    """Infer 'male' or 'female' directly from a CNVkit .cns/.cns-seg file."""
    autosomes = {str(i) for i in range(1, 23)}

    def _to_float(val):
        if val is None:
            return None
        s = str(val).strip()
        if s in ("", ".", "NA", "NaN", "nan", "None", "-"):
            return None
        try:
            v = float(s)
            return v if math.isfinite(v) else None
        except ValueError:
            return None

    def _wmed(vw):
        vw = [(v, w) for v, w in vw if v is not None and w is not None and w > 0]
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

    auto_d, x_d, y_d = [], [], []
    auto_l, x_l, y_l = [], [], []
    x_het_w, x_baf_w = 0.0, 0.0

    with open(cns_path, "rt", newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return "female"
        cmap = {c.strip().lower(): c for c in reader.fieldnames}
        col_chr = cmap.get("chromosome") or cmap.get("chrom") or cmap.get("chr")
        col_st = cmap.get("start") or cmap.get("start.bp")
        col_en = cmap.get("end") or cmap.get("end.bp")
        col_l2 = cmap.get("log2")
        col_dp = cmap.get("depth")
        col_baf = cmap.get("baf")
        col_pr = cmap.get("probes") or cmap.get("n_probes")
        col_wt = cmap.get("weight")
        if not col_chr:
            return "female"

        for row in reader:
            ch = str(row.get(col_chr, "")).strip()
            if ch.lower().startswith("chr"):
                ch = ch[3:]
            ch = ch.upper()
            if ch == "23":
                ch = "X"
            elif ch == "24":
                ch = "Y"
            if ch not in autosomes and ch not in ("X", "Y"):
                continue

            st = _to_float(row.get(col_st)) if col_st else None
            en = _to_float(row.get(col_en)) if col_en else None
            w = _to_float(row.get(col_pr)) if col_pr else None
            if w is None or w <= 0:
                w = _to_float(row.get(col_wt)) if col_wt else None
            if w is None or w <= 0:
                w = max(1.0, en - st) if (st is not None and en is not None) else 1.0

            l2 = _to_float(row.get(col_l2)) if col_l2 else None
            d = _to_float(row.get(col_dp)) if col_dp else None
            if d is not None and d < 0:
                d = None
            baf = _to_float(row.get(col_baf)) if col_baf else None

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
    xr = (xd / ad) if (ad is not None and ad > 0 and xd is not None) else None
    yr = (yd / ad) if (ad is not None and ad > 0 and yd is not None) else None
    yx = (yd / xd) if (xd is not None and xd > 0 and yd is not None) else None
    xl_rel = (xl - al) if (al is not None and xl is not None) else None
    yl_rel = (yl - al) if (al is not None and yl is not None) else None
    x_het = (x_het_w / x_baf_w) if x_baf_w > 0 else None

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


def read_purity_metadata(purity_file):
    """Read purity, ploidy, sex, method/fallback, and flags from an estimator CSV."""
    raw_purity = None
    raw_ploidy = None
    raw_sex = ""
    fit_method = ""
    flagged = False
    hp_detected = False

    with open(purity_file, "rt", newline="") as f:
        reader = csv.DictReader(f)
        row = next(reader, None)
        if row and "Purity" in row and "Ploidy" in row:
            raw_purity = (row.get("Purity") or "").strip()
            raw_ploidy = (row.get("Ploidy") or "").strip()
            raw_sex = (row.get("Sex") or row.get("sex") or "").strip()
            fit_method = (row.get("FitMethod") or "").strip()
            flagged = (row.get("Flagged") or "").strip().upper() == "TRUE"
            hp_detected = (row.get("HighPurityDetected") or "").strip().upper() == "TRUE"
        else:
            f.seek(0)
            lines = f.readlines()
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
        if not (math.isfinite(purity_val) and math.isfinite(ploidy_val)):
            raise ValueError("non-finite")
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Invalid Purity ({!r}) or Ploidy ({!r}) in estimator output '{}'.".format(
                raw_purity, raw_ploidy, purity_file
            )
        ) from exc

    if not fit_method:
        fit_method = "PureCN"
    return {
        "purity": purity_val,
        "ploidy": ploidy_val,
        "sex": raw_sex,
        "fit_method": fit_method,
        "flagged": flagged,
        "hp_detected": hp_detected,
    }


def parse_manual_override_title_fields(override_str):
    """Extract `(purity_str, ploidy_str, sex_str)` from a manual `purity_ploidy` CLI string."""
    p_val = ""
    psi_val = ""
    sex_val = ""
    tokens = shlex.split(override_str)
    i = 0
    while i < len(tokens):
        tok = tokens[i]
        nxt = tokens[i + 1] if (i + 1) < len(tokens) else ""
        if tok in ("--purity", "-p") and nxt:
            p_val = nxt
            i += 2
        elif tok.startswith("--purity="):
            p_val = tok.split("=", 1)[1]
            i += 1
        elif tok in ("--ploidy", "-y") and nxt:
            psi_val = nxt
            i += 2
        elif tok.startswith("--ploidy="):
            psi_val = tok.split("=", 1)[1]
            i += 1
        elif tok in ("-x", "--sample-sex", "-g", "--gender") and nxt:
            sex_val = norm_sex_label(nxt)
            i += 2
        elif tok.startswith("--sample-sex=") or tok.startswith("--gender="):
            sex_val = norm_sex_label(tok.split("=", 1)[1])
            i += 1
        else:
            i += 1
    return p_val, psi_val, sex_val


def format_title(
    pid,
    tumour,
    calibrate,
    mode_tag,
    config_sex="",
    purity_file=None,
    uncalibrated_cns=None,
    hp_flag_file=None,
    purity_ploidy_override="",
    use_purecn=False,
):
    """Build exact plot title string matching the CNVkit pipeline conventions."""
    sample_label = (
        "{} ({})".format(pid, tumour)
        if pid and pid != tumour
        else (pid or tumour)
    )
    if calibrate != "calibrated":
        return "{} {}".format(pid, tumour)

    cfg_sex_label = norm_sex_label(config_sex)

    if purity_ploidy_override:
        p_raw, psi_raw, ov_sex = parse_manual_override_title_fields(purity_ploidy_override)
        try:
            p_fmt = "{:.3f}".format(float(p_raw))
        except (TypeError, ValueError):
            p_fmt = p_raw or "NA"
        try:
            psi_fmt = "{:.2f}".format(float(psi_raw))
        except (TypeError, ValueError):
            psi_fmt = psi_raw or "NA"
        cns_sex = (
            norm_sex_label(detect_sex_from_cns(uncalibrated_cns))
            if (uncalibrated_cns and os.path.exists(uncalibrated_cns))
            else ""
        )
        sex_fmt = ov_sex or cfg_sex_label or cns_sex or "Unknown"
        return (
            "{} | Purity: {} | Ploidy: {} | Sex: {} | Method: MANUAL_OVERRIDE ({})".format(
                sample_label, p_fmt, psi_fmt, sex_fmt, mode_tag
            )
        )

    if purity_file and os.path.exists(purity_file):
        meta = read_purity_metadata(purity_file)
        p_fmt = "{:.3f}".format(meta["purity"])
        psi_fmt = "{:.2f}".format(max(1.0, meta["ploidy"]))
        method_tags = [mode_tag]
        if hp_flag_file and Path(hp_flag_file).exists():
            if Path(hp_flag_file).read_text().strip().upper().startswith("HIGH_PURITY"):
                method_tags.append("HP-Pass2")
        if use_purecn and meta["flagged"]:
            method_tags.append("Flagged")
        method_str = "{} ({})".format(meta["fit_method"], ", ".join(method_tags))

        csv_sex_label = norm_sex_label(meta["sex"])
        cns_sex_label = (
            norm_sex_label(detect_sex_from_cns(uncalibrated_cns))
            if (uncalibrated_cns and os.path.exists(uncalibrated_cns))
            else ""
        )
        sex_fmt = cfg_sex_label or csv_sex_label or cns_sex_label or "Unknown"
        return (
            "{} | Purity: {} | Ploidy: {} | Sex: {} | Method: {}".format(
                sample_label, p_fmt, psi_fmt, sex_fmt, method_str
            )
        )

    default_method = "PureCN" if use_purecn else "fast"
    return (
        "{} | Purity: pending | Ploidy: pending | Sex: pending | Method: {} ({})".format(
            sample_label, default_method, mode_tag
        )
    )


def main():
    parser = argparse.ArgumentParser(description="Format genome-wide CNV plot title.")
    parser.add_argument("--pid", default="", help="Patient ID.")
    parser.add_argument("--tumour", required=True, help="Tumour sample name.")
    parser.add_argument("--calibrate", required=True, help="'uncalibrated' or 'calibrated'.")
    parser.add_argument("--mode", default="TO", help="Pipeline mode tag ('TN' or 'TO').")
    parser.add_argument("--config-sex", default="", help="Optional static sex from config.")
    parser.add_argument("--purity-file", default="", help="Estimator CSV output path.")
    parser.add_argument("--uncalibrated-cns", default="", help="Uncalibrated CNS fallback for sex.")
    parser.add_argument("--hp-flag-file", default="", help="Optional check_high_purity flag path.")
    parser.add_argument("--purity-ploidy-override", default="", help="Manual override CLI string.")
    parser.add_argument("--use-purecn", action="store_true", help="Whether PureCN mode is active.")
    args = parser.parse_args()

    print(
        format_title(
            pid=args.pid,
            tumour=args.tumour,
            calibrate=args.calibrate,
            mode_tag=args.mode,
            config_sex=args.config_sex,
            purity_file=args.purity_file or None,
            uncalibrated_cns=args.uncalibrated_cns or None,
            hp_flag_file=args.hp_flag_file or None,
            purity_ploidy_override=args.purity_ploidy_override,
            use_purecn=args.use_purecn,
        )
    )


if __name__ == "__main__":
    main()
