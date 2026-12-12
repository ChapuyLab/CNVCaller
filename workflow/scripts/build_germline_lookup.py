#!/usr/bin/env python3
"""Build a pre-stripped `chrom:pos:ref:alt` gzipped lookup table (AF > threshold)
from a 1000 Genomes VCF so `filterGermline` loads in seconds instead of minutes.

Example (run on SLURM compute node):
    srun -p compute --cpus-per-task=2 --mem=4G --time=00:30:00 \
        python workflow/scripts/build_germline_lookup.py \
        --vcf ALL.chrALL.SNP.phase3_integrated_v5a.20130502.genotypes.vcf.gz \
        --out 1000g_hg19_af001.txt.gz
"""

import argparse
import gzip
import os
import shutil
import subprocess
from pathlib import Path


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


def main():
    parser = argparse.ArgumentParser(description="Pre-strip a 1000G VCF into a fast chrom:pos:ref:alt .txt.gz lookup.")
    parser.add_argument("--vcf", required=True, help="Input 1000G VCF (.vcf or .vcf.gz).")
    parser.add_argument("--out", required=True, help="Output lookup path (e.g. 1000g_hg19_af001.txt.gz).")
    parser.add_argument("--min-af", type=float, default=0.001, help="Minimum global INFO/AF (default: 0.001).")
    args = parser.parse_args()

    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_name(f".{out_path.name}.{os.getpid()}.tmp")

    decomp = shutil.which("pigz") or shutil.which("gzip")
    is_gz_in = str(args.vcf).endswith(".gz")
    is_gz_out = str(out_path).endswith(".gz")

    total = 0
    kept = 0
    proc_in = None
    try:
        if is_gz_in and decomp:
            proc_in = subprocess.Popen(
                [decomp, "-dc", args.vcf],
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
                universal_newlines=True,
                bufsize=1024 * 1024,
            )
            fin = proc_in.stdout
        else:
            fin = gzip.open(args.vcf, "rt") if is_gz_in else open(args.vcf, "rt")

        fout = gzip.open(tmp_path, "wt", compresslevel=3) if is_gz_out else open(tmp_path, "wt")
        try:
            for line in fin:
                if not line or line[0] == "#":
                    continue
                total += 1
                cols = line.split("\t", 8)
                if len(cols) < 8:
                    continue
                af_val = _extract_global_af(cols[7])
                if af_val is not None and af_val > args.min_af:
                    c0 = cols[0]
                    if c0[:3].lower() == "chr":
                        c0 = c0[3:]
                    fout.write(f"{c0}:{cols[1]}:{cols[3]}:{cols[4]}\n")
                    kept += 1
        finally:
            fout.close()
            if proc_in is None:
                fin.close()
            else:
                fin.close()
                err = proc_in.stderr.read() if proc_in.stderr else ""
                if proc_in.stderr:
                    proc_in.stderr.close()
                rc = proc_in.wait()
                if rc not in (0, -13, 141):
                    raise RuntimeError(f"{decomp} -dc {args.vcf} failed (rc={rc}): {err}")

        os.replace(tmp_path, out_path)
    except Exception:
        if tmp_path.exists():
            tmp_path.unlink()
        raise

    print(f"Wrote {kept:,} / {total:,} variants (AF > {args.min_af}) -> {out_path}")


if __name__ == "__main__":
    main()
