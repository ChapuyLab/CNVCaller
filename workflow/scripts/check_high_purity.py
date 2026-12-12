#!/usr/bin/env python3
"""Evaluate Pass-1 purity/ploidy fit and write HIGH_PURITY or STANDARD checkpoint flag.

Invoked by Snakemake `checkpoint check_high_purity` via `shell:` (pure Python
stdlib, zero Snakemake/conda package dependencies) so it executes directly under
the master container without spawning a recursive sub-Snakemake process.
"""

import argparse
import csv
import math
import os
from pathlib import Path


def _read_purity_csv(purity_file):
    """Parse `(purity_float, ploidy_float, hp_detected_bool)` from fast or PureCN CSV."""
    raw_purity = None
    raw_ploidy = None
    hp_detected = False

    with open(purity_file, "rt", newline="") as handle:
        reader = csv.DictReader(handle)
        row = next(reader, None)
        if row and "Purity" in row and "Ploidy" in row:
            raw_purity = (row.get("Purity") or "").strip()
            raw_ploidy = (row.get("Ploidy") or "").strip()
            hp_detected = (row.get("HighPurityDetected") or "").strip().upper() == "TRUE"
        else:
            handle.seek(0)
            lines = handle.readlines()
            if len(lines) >= 2:
                cols = lines[1].split(",")
                if len(cols) >= 3:
                    raw_purity = cols[1].strip()
                    raw_ploidy = cols[2].strip()

    try:
        purity_val = float(raw_purity)
        ploidy_val = float(raw_ploidy)
        if not (math.isfinite(purity_val) and math.isfinite(ploidy_val)):
            raise ValueError("non-finite")
    except (TypeError, ValueError) as exc:
        raise ValueError(
            "Invalid Purity ({!r}) or Ploidy ({!r}) in estimator output '{}'. "
            "Check purity/ploidy fit or set 'purity_ploidy' manually.".format(
                raw_purity, raw_ploidy, purity_file
            )
        ) from exc

    return purity_val, ploidy_val, hp_detected


def _atomic_write_text(path, text):
    """Write text to a sibling temporary file and atomically replace target path."""
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(".{}.{}.tmp".format(target.name, os.getpid()))
    try:
        tmp.write_text(text)
        os.replace(tmp, target)
    except Exception:
        if tmp.exists():
            tmp.unlink()
        raise


def run_check(purity_file, threshold, flag_out, log_path):
    p_val, psi_val, hp_col = _read_purity_csv(purity_file)
    thresh = float(threshold)
    # Effective tumor DNA fraction governs BAF band positions (equals p for diploid,
    # and captures WGD/tetraploid LOH clipping such as p=0.56, ploidy=3.9 -> f_DNA=0.71).
    denom = p_val * psi_val + 2.0 * (1.0 - p_val)
    f_dna = (p_val * psi_val / denom) if denom > 1e-6 else p_val
    is_hp = (f_dna >= thresh) or hp_col
    status = "HIGH_PURITY" if is_hp else "STANDARD"

    _atomic_write_text(flag_out, "{}\n".format(status))
    _atomic_write_text(
        log_path,
        "Pass-1 Purity={:.4f}, Ploidy={:.4f}, f_DNA={:.4f}, "
        "HighPurityDetected={}, Threshold={} -> {}\n".format(
            p_val, psi_val, f_dna, hp_col, thresh, status
        ),
    )


def main():
    parser = argparse.ArgumentParser(
        description="Evaluate Pass-1 purity fit and write HIGH_PURITY/STANDARD flag."
    )
    parser.add_argument("--purity-file", required=True, help="Pass-1 estimator CSV.")
    parser.add_argument("--threshold", type=float, required=True, help="High-purity threshold.")
    parser.add_argument("--out", required=True, help="Output checkpoint flag file.")
    parser.add_argument("--log", required=True, help="Diagnostic log file path.")
    args = parser.parse_args()
    run_check(args.purity_file, args.threshold, args.out, args.log)


if __name__ == "__main__":
    main()
