#!/usr/bin/env python3
"""Export calibrated `.cns`, `.seg`, `.png`, and `.csv` files for alternative purity/ploidy
solutions (#2-#5) into `{outdir}/rank{r}_p{p}_psi{psi}/` for fast manual review & swapping.

Modes:
  - `manual_review`: Export when `manual_review=TRUE` (any QC warning), `Flagged=TRUE`,
    OR selected `Purity <= low_purity_threshold` (default 0.30).
  - `all`: Always export alternatives #2-#5.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import csv
import math
import subprocess
import sys
import tempfile
from pathlib import Path


def _read_primary_csv(path: Path) -> dict[str, str]:
    with open(path, "rt", newline="") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise ValueError(f"Empty purity CSV: {path}")
    return rows[0]


def _read_solutions(path: Path) -> list[dict[str, str]]:
    with open(path, "rt", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _tumor_dna_frac(purity: float, ploidy: float) -> float:
    den = purity * ploidy + 2.0 * (1.0 - purity)
    return (purity * ploidy / den) if den > 1e-6 else purity


def _should_export(primary: dict[str, str], mode: str, low_purity_threshold: float) -> tuple[bool, str]:
    if mode == "all":
        return True, "mode=all"
    reasons: list[str] = []
    comment = str(primary.get("Comment", ""))
    if "manual_review=TRUE" in comment:
        reasons.append("qc_warning")
    if str(primary.get("Flagged", "")).strip().upper() == "TRUE":
        reasons.append("flagged")
    try:
        p_val = float(primary.get("Purity", "nan"))
        if math.isfinite(p_val) and p_val <= low_purity_threshold:
            reasons.append(f"low_purity({p_val:.3f}<={low_purity_threshold:.2f})")
    except ValueError:
        pass
    if reasons:
        return True, ";".join(reasons)
    return False, "clean_primary"


def _run(cmd: list[str]) -> None:
    res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if res.returncode != 0:
        raise RuntimeError(f"Command failed ({res.returncode}): {' '.join(cmd)}\n{res.stdout}")


def _filter_table_chroms(in_path: Path, out_path: Path, allowed: set[str]) -> None:
    with open(in_path, "rt") as fin, open(out_path, "wt") as fout:
        header = fin.readline()
        if header:
            fout.write(header)
        for line in fin:
            tab = line.find("\t")
            if tab <= 0:
                continue
            chrom = line[:tab]
            norm = chrom[3:] if chrom[:3].lower() == "chr" else chrom
            if chrom in allowed or norm in allowed:
                fout.write(line)


def main() -> None:
    parser = argparse.ArgumentParser(description="Export calibrated outputs for #2-#5 candidate solutions.")
    parser.add_argument("--mode", choices=["manual_review", "all"], required=True)
    parser.add_argument("--low-purity-threshold", type=float, default=0.30)
    parser.add_argument("--hp-threshold", type=float, default=0.65)
    parser.add_argument("--purity-file", required=True)
    parser.add_argument("--solutions-tsv", required=True)
    parser.add_argument("--cns", required=True, help="Uncalibrated chrom-filtered .cns (winning pass)")
    parser.add_argument("--cnr", required=True, help="Chrom-filtered .cnr")
    parser.add_argument("--germline-vcf", required=True)
    parser.add_argument("--call-script", required=True, help="Path to workflow/scripts/cnvkit_call.py")
    parser.add_argument("--wgs-plot-script", default="", help="Path to cnvkit_wgs_plot.py (WGS mode)")
    parser.add_argument("--fai", default="", help="Reference .fai (WGS mode)")
    parser.add_argument("--wgs-mode", action="store_true")
    parser.add_argument("--pid", required=True)
    parser.add_argument("--tumour", required=True)
    parser.add_argument("--rg-tumour", required=True)
    parser.add_argument("--rg-normal", default="")
    parser.add_argument("--sex-override", default="", help="Optional configured sex (male|female)")
    parser.add_argument("--parx-genome", default="", help="Optional --diploid-parx-genome value (hg19|hg38)")
    parser.add_argument("--z-threshold", type=float, default=0.05)
    parser.add_argument(
        "--chromosomes",
        nargs="+",
        default=None,
        help="Optional canonical chromosome whitelist to filter permanent .cns/.cnr on the fly.",
    )
    parser.add_argument(
        "--threads",
        type=int,
        default=1,
        help="Number of alternative ranks to calibrate/plot concurrently (default: 1).",
    )
    parser.add_argument("--outdir", required=True)
    parser.add_argument("--manifest", required=True)
    args = parser.parse_args()

    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    manifest_path = Path(args.manifest)
    manifest_path.parent.mkdir(parents=True, exist_ok=True)

    primary = _read_primary_csv(Path(args.purity_file))
    do_export, trigger_reason = _should_export(primary, args.mode, args.low_purity_threshold)

    manifest_cols = [
        "rank", "status", "trigger_reason", "purity", "ploidy", "f_dna",
        "sex", "dir", "cns", "seg", "png", "csv", "loh_rescue_note",
    ]
    manifest_rows: list[dict[str, str]] = []

    if not do_export:
        manifest_rows.append(
            {
                "rank": "-",
                "status": "SKIPPED",
                "trigger_reason": trigger_reason,
                "purity": primary.get("Purity", ""),
                "ploidy": primary.get("Ploidy", ""),
                "f_dna": "",
                "sex": primary.get("Sex", ""),
                "dir": "",
                "cns": "",
                "seg": "",
                "png": "",
                "csv": "",
                "loh_rescue_note": "",
            }
        )
        with open(manifest_path, "wt", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=manifest_cols, delimiter="\t")
            w.writeheader()
            w.writerows(manifest_rows)
        print(f"Skipping alternative export ({trigger_reason}); wrote {manifest_path}")
        return

    sex_raw = (args.sex_override or primary.get("Sex", "")).strip().upper()
    sex_flag_val = "male" if sex_raw in ("M", "MALE") else ("female" if sex_raw in ("F", "FEMALE") else "")
    primary_hp = str(primary.get("HighPurityDetected", "")).strip().upper() == "TRUE"
    is_to = not bool(args.rg_normal)
    mode_tag = "TO" if is_to else "TN"
    sample_id = primary.get("Sampleid", args.tumour)

    sols = _read_solutions(Path(args.solutions_tsv))
    alt_sols = [s for s in sols if str(s.get("ID", "")).strip() not in ("", "1")]

    valid_alts: list[tuple[str, float, float]] = []
    for s in alt_sols:
        rank = str(s["ID"]).strip()
        try:
            p_val = float(s["purity_val"])
            psi_val = float(s["ploidy_val"])
        except (KeyError, ValueError):
            continue
        if math.isfinite(p_val) and math.isfinite(psi_val) and p_val > 0 and psi_val > 0:
            valid_alts.append((rank, p_val, psi_val))

    with tempfile.TemporaryDirectory(prefix="export_alt_") as tmpdir_str:
        cns_input = args.cns
        cnr_input = args.cnr
        if args.chromosomes and valid_alts:
            allowed = {str(c) for c in args.chromosomes}
            allowed.update({c[3:] for c in list(allowed) if c[:3].lower() == "chr"})
            tmp_cns = Path(tmpdir_str) / f"{args.tumour}.filterchrom.cns"
            tmp_cnr = Path(tmpdir_str) / f"{args.tumour}.filterchrom.cnr"
            _filter_table_chroms(Path(args.cns), tmp_cns, allowed)
            _filter_table_chroms(Path(args.cnr), tmp_cnr, allowed)
            cns_input = str(tmp_cns)
            cnr_input = str(tmp_cnr)

        def _process_one(item: tuple[str, float, float]) -> dict[str, str]:
            rank, p_val, psi_val = item
            fdna = _tumor_dna_frac(p_val, psi_val)
            rank_dir = outdir / f"rank{rank}_p{p_val:.3f}_psi{psi_val:.2f}"
            rank_dir.mkdir(parents=True, exist_ok=True)

            alt_csv = rank_dir / f"{args.tumour}.csv"
            alt_cns = rank_dir / f"{args.tumour}_calibrated.cns"
            alt_seg = rank_dir / f"{args.tumour}_calibrated.seg"
            alt_png = rank_dir / f"{args.tumour}_calibrated.png"

            # Write matching 1-row purity CSV so switching is a direct copy
            with open(alt_csv, "wt", newline="") as fh:
                w = csv.writer(fh)
                w.writerow(["Sampleid", "Purity", "Ploidy", "Sex", "FitMethod", "Flagged", "HighPurityDetected", "Comment"])
                w.writerow([
                    sample_id,
                    f"{p_val:.4f}",
                    f"{psi_val:.4f}",
                    primary.get("Sex", ""),
                    f"ALT_RANK_{rank}",
                    "FALSE",
                    "TRUE" if fdna >= args.hp_threshold else "FALSE",
                    f"alternative_rank={rank};source_trigger={trigger_reason}",
                ])

            # 1. Calibrate CNS with cnvkit_call.py
            call_cmd = [
                sys.executable, args.call_script, cns_input,
                "-v", args.germline_vcf,
                "-i", args.rg_tumour,
                "--purity", f"{p_val:.4f}",
                "--ploidy", f"{psi_val:.4f}",
                "-o", str(alt_cns),
                "-m", "clonal",
                "-z", str(args.z_threshold),
                "--drop-low-coverage",
                "--center", "linear_mean",
            ]
            if args.rg_normal:
                call_cmd.extend(["-n", args.rg_normal])
            if sex_flag_val:
                call_cmd.extend(["-x", sex_flag_val])
            if args.parx_genome:
                call_cmd.extend(["--diploid-parx-genome", args.parx_genome])
            _run(call_cmd)

            # 2. Export DNAcopy/GISTIC SEG (numeric chroms 1..24 matching rule createseg)
            _run(["cnvkit.py", "export", "seg", str(alt_cns), "--enumerate-chroms", "-o", str(alt_seg)])

            # 3. Render genome-wide scatter + BAF plot
            title = (
                f"{args.pid} ({args.tumour}) | ALT #{rank} | "
                f"Purity: {p_val:.3f} | Ploidy: {psi_val:.2f} | Sex: {primary.get('Sex', '?')} ({mode_tag})"
            )
            if args.wgs_mode and args.wgs_plot_script:
                plot_cmd = [
                    sys.executable, args.wgs_plot_script,
                    "--cnr_file", cnr_input,
                    "--cns_file", str(alt_cns),
                    "--vcf_file", args.germline_vcf,
                    "--rg_tumor", args.rg_tumour,
                    "--sample_name", title,
                    "--output_plot", str(alt_png),
                ]
                if args.fai:
                    plot_cmd.extend(["--fai", args.fai])
                _run(plot_cmd)
            else:
                plot_cmd = [
                    "cnvkit.py", "scatter", cnr_input,
                    "-s", str(alt_cns),
                    "-v", args.germline_vcf,
                    "-o", str(alt_png),
                    "-i", args.rg_tumour,
                    "--title", title,
                    "--y-max", "4", "--y-min", "-4", "--fig-size", "10", "5",
                ]
                if args.rg_normal:
                    plot_cmd.extend(["-n", args.rg_normal])
                _run(plot_cmd)

            loh_note = (
                "Primary ran Pass 1 (AF 0.15-0.85); if selecting this high-f_DNA alternative, "
                "re-run with high_purity: true or purity_ploidy override to rescue clipped LOH bands."
                if (is_to and (not primary_hp) and fdna >= args.hp_threshold)
                else ""
            )
            return {
                "rank": rank,
                "status": "EXPORTED",
                "trigger_reason": trigger_reason,
                "purity": f"{p_val:.4f}",
                "ploidy": f"{psi_val:.4f}",
                "f_dna": f"{fdna:.3f}",
                "sex": primary.get("Sex", ""),
                "dir": str(rank_dir),
                "cns": str(alt_cns),
                "seg": str(alt_seg),
                "png": str(alt_png),
                "csv": str(alt_csv),
                "loh_rescue_note": loh_note,
            }

        max_workers = max(1, min(int(args.threads), len(valid_alts))) if valid_alts else 1
        if max_workers == 1:
            manifest_rows = [_process_one(item) for item in valid_alts]
        else:
            with concurrent.futures.ThreadPoolExecutor(max_workers=max_workers) as pool:
                manifest_rows = list(pool.map(_process_one, valid_alts))

    with open(manifest_path, "wt", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=manifest_cols, delimiter="\t")
        w.writeheader()
        w.writerows(manifest_rows)
    print(f"Exported {len(manifest_rows)} alternative solution(s) ({trigger_reason}) -> {manifest_path}")


if __name__ == "__main__":
    main()
