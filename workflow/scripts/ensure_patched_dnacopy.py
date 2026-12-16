#!/usr/bin/env python3
"""Ensure patched Bioconductor DNAcopy (>= 1.86.0.9001) is available offline for weighted PSCBS.

Fixes two Fortran bugs in upstream `DNAcopy/src/changepoints-wtd.f` (`wxperm` and `wtpermp`)
by compiling the vendored GPL-2 tarball (`workflow/vendor/DNAcopy_1.86.0.9001.tar.gz`) once
per R environment into a persistent, race-free cache directory:
  1. Explicit `--r-lib-dnacopy` if supplied and valid.
  2. Default R `.libPaths()` if already >= 1.86.0.9001.
  3. Env-local cache `$CONDA_PREFIX/lib/R/dnacopy_patched` (or repo/tmpdir fallback if read-only),
     populated atomically via PID-unique staging + rename so parallel SLURM jobs never race.
"""
from __future__ import annotations

import argparse
import logging
import os
from pathlib import Path
import platform
import shutil
import socket
import subprocess
import sys
from typing import Optional

MIN_DNACOPY_VERSION = (1, 86, 0, 9001)
MIN_DNACOPY_STR = "1.86.0.9001"
DEFAULT_TARBALL = Path(__file__).resolve().parent.parent / "vendor" / "DNAcopy_1.86.0.9001.tar.gz"


def _parse_ver(v: str) -> tuple[int, ...]:
    parts = []
    for tok in str(v).strip().replace("-", ".").split("."):
        try:
            parts.append(int(tok))
        except ValueError:
            break
    return tuple(parts)


def _version_ok(v: str) -> bool:
    pv = _parse_ver(v)
    if not pv:
        return False
    # Pad shorter tuples with zeros for comparison
    n = max(len(pv), len(MIN_DNACOPY_VERSION))
    return pv + (0,) * (n - len(pv)) >= MIN_DNACOPY_VERSION + (0,) * (n - len(MIN_DNACOPY_VERSION))


def _read_installed_version(lib_dir: Path) -> str:
    desc = lib_dir / "DNAcopy" / "DESCRIPTION"
    if not desc.is_file():
        return ""
    try:
        for line in desc.read_text(encoding="utf-8", errors="ignore").splitlines():
            if line.startswith("Version:"):
                return line.split(":", 1)[1].strip()
    except OSError:
        return ""
    return ""


def _query_r_info(rscript_path: str, extra_lib: str = "") -> tuple[str, str, str]:
    """Return (r_version, dnacopy_version, dnacopy_path) from Rscript."""
    code = (
        'lp <- .libPaths(); '
        + (f'lp <- c({extra_lib!r}, lp); .libPaths(lp); ' if extra_lib else '')
        + 'rv <- paste(R.version$major, R.version$minor, sep="."); '
        + 'dv <- tryCatch(as.character(packageVersion("DNAcopy")), error=function(e) ""); '
        + 'dp <- tryCatch(find.package("DNAcopy"), error=function(e) ""); '
        + 'cat(rv, "\\t", dv, "\\t", dp, "\\n", sep="")'
    )
    proc = subprocess.run(
        [rscript_path, "--no-restore", "--no-environ", "-e", code],
        capture_output=True,
        text=True,
    )
    if proc.returncode != 0:
        raise RuntimeError(
            f"Failed to query R environment via {rscript_path!r}:\n{proc.stderr.strip()}"
        )
    parts = proc.stdout.strip().split("\t")
    rv = parts[0] if len(parts) > 0 else "unknown"
    dv = parts[1] if len(parts) > 1 else ""
    dp = parts[2] if len(parts) > 2 else ""
    return rv, dv, dp


def _resolve_r_bin(rscript_path: str) -> tuple[str, str]:
    """Return (R_binary_path, bin_dir_for_PATH)."""
    resolved = shutil.which(rscript_path) or rscript_path
    rscript_p = Path(resolved).resolve()
    bin_dir = str(rscript_p.parent)
    r_bin = rscript_p.parent / "R"
    if r_bin.exists():
        return str(r_bin), bin_dir
    fallback_r = shutil.which("R") or "R"
    return fallback_r, bin_dir


def _pick_cache_dir(rscript_path: str, r_ver: str) -> Path:
    """Choose a writable env-scoped cache path for the compiled patched DNAcopy library."""
    arch = f"R{r_ver}_{platform.machine()}"
    candidates: list[Path] = []
    conda_prefix = os.environ.get("CONDA_PREFIX", "").strip()
    if conda_prefix:
        candidates.append(Path(conda_prefix) / "lib" / "R" / "dnacopy_patched")
    # Also derive prefix from resolved Rscript (<prefix>/bin/Rscript -> <prefix>/lib/R/dnacopy_patched)
    resolved = shutil.which(rscript_path)
    if resolved:
        prefix_p = Path(resolved).resolve().parent.parent
        p_cand = prefix_p / "lib" / "R" / "dnacopy_patched"
        if p_cand not in candidates:
            candidates.append(p_cand)
    candidates.append(DEFAULT_TARBALL.parent / ".r_lib_cache" / arch)
    tmp_root = Path(os.environ.get("TMPDIR") or "/tmp")
    candidates.append(tmp_root / f"cnvkit_dnacopy_patched_{os.getuid()}" / arch)

    for cand in candidates:
        parent = cand.parent
        try:
            parent.mkdir(parents=True, exist_ok=True)
            if os.access(parent, os.W_OK):
                return cand
        except OSError:
            continue
    return candidates[-1]


def ensure_patched_dnacopy(
    rscript_path: str = "Rscript",
    explicit_lib: str = "",
    tarball_path: Optional[Path] = None,
) -> str:
    """Return a library path containing patched DNAcopy (>= 1.86.0.9001), compiling once if needed.

    Returns `""` when the default R library already provides patched DNAcopy.
    """
    if explicit_lib:
        ep = Path(explicit_lib)
        ver = _read_installed_version(ep)
        if _version_ok(ver):
            return str(ep)
        raise RuntimeError(
            f"--r-lib-dnacopy={explicit_lib!r} does not contain patched DNAcopy >= {MIN_DNACOPY_STR} "
            f"(found: {ver or 'none'})."
        )

    r_ver, cur_ver, cur_path = _query_r_info(rscript_path)
    if _version_ok(cur_ver):
        logging.info("Using pre-installed patched DNAcopy %s from %s", cur_ver, cur_path)
        return ""

    cache_dir = _pick_cache_dir(rscript_path, r_ver)
    cached_ver = _read_installed_version(cache_dir)
    if _version_ok(cached_ver) and (cache_dir / "DNAcopy" / "libs" / "DNAcopy.so").exists():
        logging.info("Using cached patched DNAcopy %s from %s", cached_ver, cache_dir)
        return str(cache_dir)

    tb = Path(tarball_path) if tarball_path else DEFAULT_TARBALL
    if not tb.is_file():
        raise FileNotFoundError(
            f"Vendored patched DNAcopy tarball not found at {tb}. "
            "Cannot run weighted PSCBS safely with unpatched Bioconductor DNAcopy."
        )

    r_bin, bin_dir = _resolve_r_bin(rscript_path)
    cache_dir.parent.mkdir(parents=True, exist_ok=True)
    host_tag = socket.gethostname().split(".")[0]
    stage_dir = cache_dir.parent / f".build_dnacopy_{host_tag}_{os.getpid()}"
    if stage_dir.exists():
        shutil.rmtree(stage_dir, ignore_errors=True)
    stage_dir.mkdir(parents=True, exist_ok=True)

    env = os.environ.copy()
    env["PATH"] = f"{bin_dir}:{env.get('PATH', '')}"
    logging.info(
        "Compiling vendored patched DNAcopy (%s) offline into %s (one-time per R env)...",
        tb.name,
        cache_dir,
    )
    try:
        proc = subprocess.run(
            [r_bin, "CMD", "INSTALL", "--no-multiarch", "-l", str(stage_dir), str(tb)],
            capture_output=True,
            text=True,
            env=env,
        )
        if proc.returncode != 0:
            tail = "\n".join((proc.stderr or proc.stdout or "").strip().splitlines()[-25:])
            raise RuntimeError(
                f"Failed to compile vendored DNAcopy ({tb}) with {r_bin} CMD INSTALL:\n{tail}\n"
                "Ensure a C/Fortran compiler (c-compiler, fortran-compiler) is installed in the conda env."
            )

        built_ver = _read_installed_version(stage_dir)
        if not _version_ok(built_ver):
            raise RuntimeError(
                f"Compiled DNAcopy version ({built_ver!r}) is below required {MIN_DNACOPY_STR}."
            )

        # Atomic publication: race-free across parallel SLURM array jobs on shared NFS/GPFS
        try:
            os.rename(stage_dir, cache_dir)
            logging.info("Installed patched DNAcopy %s -> %s", built_ver, cache_dir)
        except OSError:
            # Another parallel worker likely published `cache_dir` first
            shutil.rmtree(stage_dir, ignore_errors=True)
            race_ver = _read_installed_version(cache_dir)
            if not _version_ok(race_ver):
                raise RuntimeError(
                    f"Concurrent DNAcopy installation race failed; cache_dir={cache_dir} has version={race_ver!r}."
                )
            logging.info("Using concurrently published patched DNAcopy %s from %s", race_ver, cache_dir)
    except Exception:
        shutil.rmtree(stage_dir, ignore_errors=True)
        raise

    return str(cache_dir)


def main() -> None:
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    p = argparse.ArgumentParser(
        description="Build or locate cached patched Bioconductor DNAcopy (>= 1.86.0.9001)."
    )
    p.add_argument("--rscript-path", default="Rscript", help="Path to Rscript executable.")
    p.add_argument("--r-lib-dnacopy", default="", help="Optional explicit library directory.")
    p.add_argument("--tarball", default="", help="Optional path to DNAcopy_1.86.0.9001.tar.gz.")
    args = p.parse_args()
    lib = ensure_patched_dnacopy(
        rscript_path=args.rscript_path,
        explicit_lib=args.r_lib_dnacopy,
        tarball_path=Path(args.tarball) if args.tarball else None,
    )
    print(lib)


if __name__ == "__main__":
    main()
