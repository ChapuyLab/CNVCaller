#!/usr/bin/env python3
"""Filter CNVkit `.cnr` and/or `.cns` tables to canonical/configured chromosomes.

Invoked by Snakemake rules `FilterChromosome` and `FilterChromosome_high_purity`
via `shell:` (pure Python stdlib, zero Snakemake/conda dependencies) so they run
directly under the master container without spawning nested sub-Snakemakes.
"""

import argparse
import os
from pathlib import Path


def _normalize_chrom(chrom):
    c = str(chrom).strip()
    return c[3:] if c.lower().startswith("chr") else c


def _filter_tsv_atomic(file_in, file_out, allowed):
    """Filter TSV rows to allowed chromosomes, writing atomically via a temp file."""
    kept = 0
    dropped = 0
    target = Path(file_out)
    target.parent.mkdir(parents=True, exist_ok=True)
    tmp = target.with_name(".{}.{}.tmp".format(target.name, os.getpid()))
    try:
        with open(file_in, "rt") as in_handle, open(tmp, "wt") as out_handle:
            header = in_handle.readline()
            if header:
                out_handle.write(header)
            for line in in_handle:
                if not line.strip():
                    continue
                chrom = line.split("\t", 1)[0]
                if _normalize_chrom(chrom) in allowed:
                    out_handle.write(line)
                    kept += 1
                else:
                    dropped += 1
        os.replace(tmp, target)
    except Exception:
        if tmp.exists():
            tmp.unlink()
        raise
    return kept, dropped


def run_filter_chromosome(cnr_in, cns_in, cnr_out, cns_out, chromosomes, log_path):
    """Copy header and retain only canonical/configured chromosomes in `.cnr` and/or `.cns`."""
    allowed = {_normalize_chrom(c) for c in chromosomes}
    lines = []
    if cnr_in and cnr_out:
        cnr_kept, cnr_dropped = _filter_tsv_atomic(cnr_in, cnr_out, allowed)
        lines.append("CNR: kept={}, dropped={}".format(cnr_kept, cnr_dropped))
    if cns_in and cns_out:
        cns_kept, cns_dropped = _filter_tsv_atomic(cns_in, cns_out, allowed)
        lines.append("CNS: kept={}, dropped={}".format(cns_kept, cns_dropped))

    Path(log_path).parent.mkdir(parents=True, exist_ok=True)
    Path(log_path).write_text("\n".join(lines) + "\n")


def main():
    parser = argparse.ArgumentParser(
        description="Filter CNVkit .cnr and/or .cns files to canonical chromosomes."
    )
    parser.add_argument("--cnr-in", default=None, help="Input .cnr file path.")
    parser.add_argument("--cnr-out", default=None, help="Output filtered .cnr path.")
    parser.add_argument("--cns-in", default=None, help="Input .cns file path.")
    parser.add_argument("--cns-out", default=None, help="Output filtered .cns path.")
    parser.add_argument(
        "--chromosomes", nargs="+", required=True, help="Allowed chromosome names."
    )
    parser.add_argument("--log", required=True, help="Log output file path.")
    args = parser.parse_args()
    run_filter_chromosome(
        cnr_in=args.cnr_in,
        cns_in=args.cns_in,
        cnr_out=args.cnr_out,
        cns_out=args.cns_out,
        chromosomes=args.chromosomes,
        log_path=args.log,
    )


if __name__ == "__main__":
    main()
