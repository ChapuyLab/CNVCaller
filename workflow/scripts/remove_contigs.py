"""Filter BED files atomically to canonical human chromosomes (1-22, X, Y).

Invoked immediately after `cnvkit.py autobin` in `rule autoBin` (segmentation.smk)
to drop decoy, unplaced, alt, and mitochondrial contigs before coverage calculation.
Preserves each input file's original `chr` prefix style.
"""

import os
import sys
import tempfile
from pathlib import Path

CANONICAL_CHROMS = {str(i) for i in range(1, 23)} | {"X", "Y"}


def _is_canonical(chrom: str) -> bool:
    """Return True if chromosome belongs to canonical human 1-22, X, or Y."""
    c = chrom.strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper() in CANONICAL_CHROMS


def process_file(bed_path: str) -> None:
    """Atomically rewrite `bed_path`, retaining only canonical chromosome rows."""
    path = Path(bed_path)
    if not path.exists() or path.stat().st_size == 0:
        return

    fd, tmp_name = tempfile.mkstemp(dir=str(path.parent), prefix=path.name + ".tmp.")
    try:
        with open(path, "rt") as in_handle, os.fdopen(fd, "wt") as out_handle:
            for line in in_handle:
                s = line.strip()
                if not s or s.startswith(("#", "track", "browser")):
                    continue
                chrom = line.split("\t", 1)[0]
                if _is_canonical(chrom):
                    out_handle.write(line)
        os.replace(tmp_name, path)
    except Exception:
        if os.path.exists(tmp_name):
            os.unlink(tmp_name)
        raise


def main() -> None:
    for bed_path in sys.argv[1:]:
        process_file(bed_path)


if __name__ == "__main__":
    main()
