"""Genome-wide WGS copy-ratio (.cnr/.cns) and mirrored BAF (.vcf) plotter.

Invoked by `rule plot` in `segmentation.smk` when `wgs_mode` is enabled.
Supports any reference build via `--fai` (or automatically infers chromosome
lengths from the input `.cnr`/`.cns` files when `--fai` is omitted), handles
VCF-free runs gracefully, and uses vectorized coordinate offsets for speed.
"""

from __future__ import annotations

import argparse
import gzip
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns

CANONICAL_CHROMS = [str(i) for i in range(1, 23)] + ["X", "Y"]


def _strip_chr(series: pd.Series) -> pd.Series:
    return series.astype(str).str.replace(r"^chr", "", case=False, regex=True)


def parse_vcf(vcf_path: str, rg_tumor: str | None) -> pd.DataFrame:
    """Extract `(Chromosome, POS, AF)` records for `rg_tumor` from a VCF(.gz).

    Reads `FORMAT/AF` when available, falling back to `FORMAT/AD` (`alt / (ref + alt)`).
    Always returns a DataFrame with columns `['Chromosome', 'POS', 'AF']`.
    """
    snps = []
    open_func = gzip.open if str(vcf_path).endswith(".gz") else open
    tumor_index = None

    with open_func(vcf_path, "rt") as handle:
        for line in handle:
            if line.startswith("#"):
                if line.startswith("#CHROM"):
                    header = line.strip().split("\t")
                    if rg_tumor and rg_tumor in header:
                        tumor_index = header.index(rg_tumor)
                    elif len(header) > 9:
                        tumor_index = 9
                continue

            if tumor_index is None:
                continue

            entry = line.rstrip("\n").split("\t")
            if len(entry) <= tumor_index:
                continue

            chrom = entry[0]
            pos = int(entry[1])
            format_col = entry[8].split(":")
            tumor_data = entry[tumor_index].split(":")
            fmap = {k: tumor_data[idx] for idx, k in enumerate(format_col) if idx < len(tumor_data)}

            af_val = None
            if "AF" in fmap and fmap["AF"] not in ("", "."):
                af_str = fmap["AF"].split(",")[0]
                try:
                    af_val = float(af_str)
                except ValueError:
                    af_val = None
            if af_val is None and "AD" in fmap and fmap["AD"] not in ("", "."):
                ad_parts = fmap["AD"].split(",")
                if len(ad_parts) >= 2 and ad_parts[0] != "." and ad_parts[1] != ".":
                    try:
                        ref_dp = float(ad_parts[0])
                        alt_dp = float(ad_parts[1])
                        if ref_dp + alt_dp > 0:
                            af_val = alt_dp / (ref_dp + alt_dp)
                    except ValueError:
                        af_val = None

            if af_val is not None:
                snps.append({"Chromosome": chrom, "POS": pos, "AF": af_val})

    return pd.DataFrame(snps, columns=["Chromosome", "POS", "AF"])


def build_chromosome_offsets(
    fai_path: str | None, cnr_df: pd.DataFrame, cns_df: pd.DataFrame
) -> pd.DataFrame:
    """Compute per-chromosome lengths and cumulative offsets from a `.fai` or data tables."""
    if fai_path and Path(fai_path).exists():
        fai = pd.read_csv(
            fai_path,
            sep="\t",
            header=None,
            usecols=[0, 1],
            names=["chromosome", "pos"],
        )
        fai["chromosome"] = _strip_chr(fai["chromosome"])
        fai = fai[fai["chromosome"].isin(CANONICAL_CHROMS)].copy()
        fai["order"] = fai["chromosome"].map({c: i for i, c in enumerate(CANONICAL_CHROMS)})
        fai = fai.sort_values("order").drop(columns=["order"]).drop_duplicates("chromosome")
        fai["pos"] = fai["pos"].astype(int)
        fai["offset"] = fai["pos"].shift(1, fill_value=0).cumsum().astype(int)
        return fai.set_index("chromosome")[["pos", "offset"]]

    # Fallback: infer chromosome spans from input .cnr / .cns max End coordinates
    max_ends: dict[str, int] = {}
    for df in (cnr_df, cns_df):
        if df is not None and not df.empty:
            for chrom, max_end in df.groupby("Chromosome")["End"].max().items():
                max_ends[chrom] = max(max_ends.get(chrom, 0), int(max_end))
    ordered = [c for c in CANONICAL_CHROMS if c in max_ends]
    offsets_df = pd.DataFrame(
        {"chromosome": ordered, "pos": [max_ends[c] for c in ordered]}
    )
    offsets_df["offset"] = offsets_df["pos"].shift(1, fill_value=0).cumsum().astype(int)
    return offsets_df.set_index("chromosome")[["pos", "offset"]]


def plot_cnv_and_baf(
    cns_df: pd.DataFrame,
    cnr_df: pd.DataFrame,
    snp_df: pd.DataFrame,
    chromosome_offset: pd.DataFrame,
    title: str,
    output_plot: str,
    dpi: int,
) -> None:
    """Render genome-wide log2 copy-ratio (and optional mirrored BAF) figure to PNG."""
    offset_map = chromosome_offset["offset"]
    total_genome_len = int((chromosome_offset["offset"] + chromosome_offset["pos"]).max())

    if not cns_df.empty:
        cns_df = cns_df.copy()
        cns_offsets = cns_df["Chromosome"].map(offset_map)
        cns_df["Cum_Start"] = cns_offsets + cns_df["Start"]
        cns_df["Cum_End"] = cns_offsets + cns_df["End"]

    if not cnr_df.empty:
        cnr_df = cnr_df.copy()
        cnr_offsets = cnr_df["Chromosome"].map(offset_map)
        cnr_df["Cum_Start"] = cnr_offsets + cnr_df["Start"]
        cnr_df["Cum_End"] = cnr_offsets + cnr_df["End"]
        cnr_df["Cum_POS"] = (cnr_df["Cum_Start"] + cnr_df["Cum_End"]) / 2.0

    has_snps = snp_df is not None and not snp_df.empty
    if has_snps:
        snp_df = snp_df.copy()
        snp_df["Cum_POS"] = snp_df["Chromosome"].map(offset_map) + snp_df["POS"]

    sns.set_style("white")
    nrows = 2 if has_snps else 1
    fig, axes = plt.subplots(figsize=(12, 8 if has_snps else 4.5), nrows=nrows, ncols=1)
    ax_list = [axes] if nrows == 1 else list(axes)
    ax_cn = ax_list[0]

    # --- Panel 1: Log2 Copy Ratio ---
    if not cnr_df.empty:
        ax_cn.scatter(
            cnr_df["Cum_POS"],
            cnr_df["log2"],
            color="grey",
            s=3,
            alpha=0.35,
            linewidths=0,
            rasterized=True,
        )

    if not cns_df.empty:
        ax_cn.hlines(
            y=cns_df["log2"],
            xmin=cns_df["Cum_Start"],
            xmax=cns_df["Cum_End"],
            colors="blue",
            linewidth=2.5,
        )

    ax_cn.set_title("Copy Ratio (log2) Across Genome")
    ax_cn.set_xlabel("Genomic Position")
    ax_cn.set_ylabel("Log2 Copy Ratio")
    ax_cn.set_ylim(-3, 3)
    ax_cn.set_xlim(0, total_genome_len)
    ax_cn.axhline(0, color="gray", linestyle="--", alpha=0.5)

    # --- Panel 2: Mirrored BAF (when VCF SNPs are available) ---
    if has_snps:
        ax_baf = ax_list[1]
        major_af = np.maximum(snp_df["AF"].to_numpy(), 1.0 - snp_df["AF"].to_numpy())
        minor_af = np.minimum(snp_df["AF"].to_numpy(), 1.0 - snp_df["AF"].to_numpy())
        ax_baf.scatter(
            snp_df["Cum_POS"], minor_af, color="green", s=2, alpha=0.2, linewidths=0, rasterized=True
        )
        ax_baf.scatter(
            snp_df["Cum_POS"], major_af, color="red", s=2, alpha=0.2, linewidths=0, rasterized=True
        )
        ax_baf.set_title("B-Allele Frequency (Mirrored) Across Genome")
        ax_baf.set_xlabel("Genomic Position")
        ax_baf.set_ylabel("AF")
        ax_baf.set_ylim(0, 1)
        ax_baf.set_xlim(0, total_genome_len)

    # Chromosome boundaries and centered tick labels across all panels
    tick_positions = [
        chromosome_offset.loc[chrom, "offset"] + chromosome_offset.loc[chrom, "pos"] / 2.0
        for chrom in chromosome_offset.index
    ]
    for ax in ax_list:
        for offset_val in chromosome_offset["offset"].iloc[1:]:
            ax.axvline(offset_val, color="gray", linestyle="--", alpha=0.5)
        ax.set_xticks(tick_positions)
        ax.set_xticklabels(chromosome_offset.index, rotation=90)

    plt.suptitle(title)
    plt.tight_layout()
    Path(output_plot).parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(output_plot, dpi=dpi)
    plt.close(fig)
    print(f"Plot saved: {output_plot}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description="Plot genome-wide CNV/BAF from CNVkit (.cns, .cnr) and optional VCF."
    )
    parser.add_argument("--cns_file", required=True, help="Path to CNVkit .cns segments file")
    parser.add_argument("--cnr_file", required=True, help="Path to CNVkit .cnr bins file")
    parser.add_argument("--vcf_file", default=None, help="Optional path to hetSNP VCF(.gz) file")
    parser.add_argument("--fai", default=None, help="Optional reference FASTA .fai for chrom lengths")
    parser.add_argument("--purity", type=float, default=None, help="Optional tumor purity for subtitle")
    parser.add_argument("--ploidy", type=float, default=None, help="Optional tumor ploidy for subtitle")
    parser.add_argument("--output_plot", default="genome_plot.png", help="Output PNG file path")
    parser.add_argument("--rg_tumor", type=str, default=None, help="Tumor sample ID in VCF header")
    parser.add_argument("--sample_name", type=str, default="Tumor", help="Plot title / sample name")
    parser.add_argument("--dpi", type=int, default=150, help="DPI for output PNG")

    args = parser.parse_args()
    rename_dict = {"chromosome": "Chromosome", "start": "Start", "end": "End"}

    print("Processing CNVkit segment file (.cns)")
    cns_df = pd.read_csv(args.cns_file, sep="\t").rename(columns=rename_dict)
    cns_df["Chromosome"] = _strip_chr(cns_df["Chromosome"])
    cns_df["Start"] = cns_df["Start"].astype(int)
    cns_df["End"] = cns_df["End"].astype(int)
    cns_df["log2"] = cns_df["log2"].astype(float)

    print("Processing CNVkit bin file (.cnr)")
    cnr_df = pd.read_csv(args.cnr_file, sep="\t").rename(columns=rename_dict)
    cnr_df["Chromosome"] = _strip_chr(cnr_df["Chromosome"])
    cnr_df["Start"] = cnr_df["Start"].astype(int)
    cnr_df["End"] = cnr_df["End"].astype(int)
    cnr_df["log2"] = cnr_df["log2"].astype(float)

    chrom_offset = build_chromosome_offsets(args.fai, cnr_df, cns_df)
    cns_df = cns_df[cns_df["Chromosome"].isin(chrom_offset.index)].copy()
    cnr_df = cnr_df[cnr_df["Chromosome"].isin(chrom_offset.index)].copy()

    if args.vcf_file:
        print("Processing VCF file")
        snp_df = parse_vcf(args.vcf_file, args.rg_tumor)
        if not snp_df.empty:
            snp_df["Chromosome"] = _strip_chr(snp_df["Chromosome"])
            snp_df = snp_df[snp_df["Chromosome"].isin(chrom_offset.index)].copy()
    else:
        snp_df = pd.DataFrame(columns=["Chromosome", "POS", "AF"])

    title = args.sample_name
    if args.purity is not None and args.ploidy is not None:
        title = f"{title} (purity={args.purity:g}, ploidy={args.ploidy:g})"

    print("Generating plot")
    plot_cnv_and_baf(cns_df, cnr_df, snp_df, chrom_offset, title, args.output_plot, args.dpi)
    print("Done")


if __name__ == "__main__":
    main()
