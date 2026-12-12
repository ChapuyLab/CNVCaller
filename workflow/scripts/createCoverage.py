"""Compute CNVkit-compatible target and antitarget `.cnn` coverage tables via mosdepth.

Combines target and antitarget BED files into a single coordinate-sorted BED4
file, runs `mosdepth -n -b` once across all regions, converts per-bin mean depth
to log2 (`-20` for 0 depth, matching CNVkit's NULL_LOG2_COVERAGE), and splits
rows into `--cov_target` and `--cov_antitarget`.
"""

from __future__ import annotations

import argparse
import gzip
import subprocess
import tempfile
from pathlib import Path

import numpy as np

ANTITARGET_LABELS = {"Antitarget", "Background"}
CNN_COLUMNS = ["chromosome", "start", "end", "gene", "depth", "log2"]


def load_bed4_rows(bed_path: Path, default_label: str) -> list[tuple[str, int, int, str]]:
    """Read a BED file into normalized 4-tuples `(chrom, start, end, name)`."""
    rows: list[tuple[str, int, int, str]] = []
    if not bed_path.exists() or bed_path.stat().st_size == 0:
        return rows
    with open(bed_path, "rt") as handle:
        for line in handle:
            s = line.strip()
            if not s or s.startswith(("#", "track", "browser")):
                continue
            parts = s.split("\t")
            if len(parts) < 3:
                continue
            chrom = parts[0]
            start = int(parts[1])
            end = int(parts[2])
            name = parts[3] if len(parts) >= 4 and parts[3] else default_label
            rows.append((chrom, start, end, name))
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Calculate CNVkit target and antitarget coverage using mosdepth."
    )
    parser.add_argument("--bam", type=str, required=True, help="Path to the input BAM/CRAM file.")
    parser.add_argument("--target", type=str, required=True, help="Path to target BED.")
    parser.add_argument("--antitarget", type=str, required=True, help="Path to antitarget BED.")
    parser.add_argument("--ref", type=str, required=True, help="Path to reference FASTA.")
    parser.add_argument(
        "--mosdepth_folder", type=str, required=True, help="Temporary output directory for mosdepth."
    )
    parser.add_argument(
        "--cov_target", type=str, required=True, help="Output target coverage `.cnn` path."
    )
    parser.add_argument(
        "--cov_antitarget", type=str, required=True, help="Output antitarget coverage `.cnn` path."
    )
    parser.add_argument(
        "--threads", type=int, default=1, help="Number of mosdepth decompression threads [default: 1]."
    )

    args = parser.parse_args()

    mosdepth_folder = Path(args.mosdepth_folder)
    mosdepth_folder.mkdir(parents=True, exist_ok=True)
    mosdepth_prefix = mosdepth_folder / "mosdepth"
    regions_bed_gz = mosdepth_folder / "mosdepth.regions.bed.gz"

    target_out = Path(args.cov_target)
    antitarget_out = Path(args.cov_antitarget)
    target_out.parent.mkdir(parents=True, exist_ok=True)
    antitarget_out.parent.mkdir(parents=True, exist_ok=True)

    # Combine and deterministically coordinate-sort target + antitarget BED4 records
    print("Combining and sorting BED files...")
    rows = load_bed4_rows(Path(args.target), default_label="-")
    rows.extend(load_bed4_rows(Path(args.antitarget), default_label="Antitarget"))
    rows.sort(key=lambda r: (r[0], r[1], r[2]))

    with tempfile.NamedTemporaryFile(
        mode="wt", suffix=".bed", dir=str(mosdepth_folder), delete=True
    ) as temp_bed:
        for chrom, start, end, name in rows:
            temp_bed.write(f"{chrom}\t{start}\t{end}\t{name}\n")
        temp_bed.flush()

        # Run mosdepth (`-n`: skip per-base BED; `-f`: reference FASTA for CRAM support)
        print(f"Running mosdepth on {args.bam} ({len(rows)} bins, {args.threads} threads)...")
        mosdepth_cmd = [
            "mosdepth",
            "-t",
            str(max(1, args.threads)),
            "-b",
            temp_bed.name,
            "-n",
            "-f",
            args.ref,
            str(mosdepth_prefix),
            args.bam,
        ]
        subprocess.run(mosdepth_cmd, check=True)

    # Convert mosdepth `<prefix>.regions.bed.gz` into CNVkit target & antitarget `.cnn` tables
    print("Formatting mosdepth regions into CNVkit .cnn files...")
    n_target = 0
    n_antitarget = 0
    with gzip.open(regions_bed_gz, "rt") as handle, \
         open(target_out, "wt") as target_handle, \
         open(antitarget_out, "wt") as antitarget_handle:

        header = "\t".join(CNN_COLUMNS) + "\n"
        target_handle.write(header)
        antitarget_handle.write(header)

        for line in handle:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 4:
                continue
            chrom, start, end = parts[0], parts[1], parts[2]
            if len(parts) >= 5:
                gene = parts[3]
                depth = float(parts[4])
            else:
                gene = "-"
                depth = float(parts[3])

            log2_val = "-20" if depth <= 0.0 else f"{np.log2(depth):.5f}"
            out_line = f"{chrom}\t{start}\t{end}\t{gene}\t{depth:.5f}\t{log2_val}\n"

            if gene in ANTITARGET_LABELS:
                antitarget_handle.write(out_line)
                n_antitarget += 1
            else:
                target_handle.write(out_line)
                n_target += 1

    print(
        f"Finished! Wrote {n_target} target bins to {target_out} and "
        f"{n_antitarget} antitarget bins to {antitarget_out}."
    )


if __name__ == "__main__":
    main()
