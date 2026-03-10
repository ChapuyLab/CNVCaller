import argparse
from cnvlib.cmdutil import (
    load_het_snps,
    read_cna,
    verify_sample_sex,
    write_tsv,
    write_text,
    write_dataframe,
)
import locale
import logging
import tempfile
from io import StringIO
from typing import TYPE_CHECKING, Optional

import numpy as np
import pandas as pd
from skgenome import tabio
from skgenome.intersect import iter_slices
from skgenome import GenomicArray


from cnvlib.cnary import CopyNumArray as CNA
from cnvlib.segfilters import squash_by_groups
from cnvlib.vary import VariantArray
from cnvlib.segmentation import smoothing, core,params
import PSCBS

if TYPE_CHECKING:
    from cnvlib.vary import VariantArray

SEGMENT_METHODS = ["pscbs"]

def drop_outliers(cnarr: CNA, width: int, factor: int) -> CNA:
    """Drop outlier bins with log2 ratios too far from the trend line.

    Outliers are the log2 values `factor` times the 90th quantile of absolute
    deviations from the rolling average, within a window of given `width`. The
    90th quantile is about 1.97 standard deviations if the log2 values are
    Gaussian, so this is similar to calling outliers `factor` * 1.97 standard
    deviations from the rolling mean. For a window size of 50, the breakdown
    point is 2.5 outliers within a window, which is plenty robust for our needs.
    """
    if not len(cnarr):
        return cnarr
    outlier_mask = np.concatenate(
        [
            smoothing.rolling_outlier_quantile(subarr["log2"], width, 0.95, factor)
            for _chrom, subarr in cnarr.by_chromosome()
        ]
    )
    n_outliers = outlier_mask.sum()
    if n_outliers:
        logging.info(
            "Dropped %d outlier bins:\n%s%s",
            n_outliers,
            cnarr[outlier_mask].data.head(20),
            "\n..." if n_outliers > 20 else "",
        )
    return cnarr[~outlier_mask]

def transfer_fields(
    segments: CNA, cnarr: CNA, ignore: tuple[str, str, str] = params.IGNORE_GENE_NAMES
) -> CNA:
    """Map gene names, weights, depths from `cnarr` bins to `segarr` segments.

    Segment gene name is the comma-separated list of bin gene names. Segment
    weight is the sum of bin weights, and depth is the (weighted) mean of bin
    depths.

    Also: Post-process segmentation output.

    1. Ensure every chromosome has at least one segment.
    2. Ensure first and last segment ends match 1st/last bin ends
       (but keep log2 as-is).

    """

    def make_null_segment(chrom, orig_start, orig_end):
        """Closes over 'segments'."""
        vals = {
            "chromosome": chrom,
            "start": orig_start,
            "end": orig_end,
            "gene": "-",
            "depth": 0.0,
            "log2": 0.0,
            "probes": 0.0,
            "weight": 0.0,
        }
        row_vals = tuple(vals[c] for c in segments.data.columns)
        return row_vals

    if not len(cnarr):
        # This Should Never Happen (TM)
        # raise RuntimeError("No bins for:\n" + str(segments.data))
        logging.warning("No bins for:\n%s", segments.data)
        return segments
    
    # Adjust segment endpoints to cover the chromosome arm's original bins
    # (Stretch first and last segment endpoints to match first/last bins)
    bins_chrom = cnarr.chromosome.iat[0]
    bins_start = cnarr.start.iat[0]
    bins_end = cnarr.end.iat[-1]
    if not len(segments):
        # All bins in this chromosome arm were dropped: make a dummy segment
        return make_null_segment(bins_chrom, bins_start, bins_end)
    segments.start.iat[0] = bins_start
    segments.end.iat[-1] = bins_end

    # Aggregate segment depths, weights, gene names
    # ENH refactor so that np/CNA.data access is encapsulated in skgenome
    ignore += params.ANTITARGET_ALIASES
    assert bins_chrom == segments.chromosome.iat[0]
    cdata = cnarr.data.reset_index()
    if "depth" not in cdata.columns:
        cdata["depth"] = np.exp2(cnarr["log2"].to_numpy())
    bin_genes = cdata["gene"].to_numpy()
    bin_weights = cdata["weight"].to_numpy() if "weight" in cdata.columns else None
    bin_depths = cdata["depth"].to_numpy()
    seg_genes = ["-"] * len(segments)
    seg_weights = np.zeros(len(segments))
    seg_depths = np.zeros(len(segments))

    for i, bin_idx in enumerate(iter_slices(cdata, segments.data, "outer", False)):
        if bin_weights is not None:
            seg_wt = bin_weights[bin_idx].sum()
            if seg_wt > 0:
                seg_dp = np.average(bin_depths[bin_idx], weights=bin_weights[bin_idx])
            else:
                seg_dp = 0.0
        else:
            bin_count = len(cdata.iloc[bin_idx])
            seg_wt = float(bin_count)
            seg_dp = bin_depths[bin_idx].mean()
        subgenes = [g for g in pd.unique(bin_genes[bin_idx]) if g not in ignore]
        seg_gn = ",".join(subgenes) if subgenes else "-"
        seg_genes[i] = seg_gn
        seg_weights[i] = seg_wt
        seg_depths[i] = seg_dp

    segments.data = segments.data.assign(
        gene=seg_genes, weight=seg_weights, depth=seg_depths
    )
    return segments

def merge_logR_baf(cnr_df, vcf_df):
    # Prepare list to collect rows
    rows = []
    
    # Process per chromosome
    for chrom in cnr_df['chromosome'].unique():
        cnr_group = cnr_df[cnr_df['chromosome'] == chrom].sort_values('start')
        vcf_group = vcf_df[vcf_df['chromosome'] == chrom].sort_values('start') if not vcf_df.empty else pd.DataFrame()
        
        # For efficiency, if no VCF for this chrom, add midpoints for all bins
        if vcf_group.empty:
            for _, bin_row in cnr_group.iterrows():
                midpoint = (bin_row['start'] + bin_row['end']) // 2
                CT = bin_row.log2
                weight = bin_row.weight
                depth = bin_row.depth
                bin_start= bin_row.start
                bin_end=bin_row.end
                gene=bin_row.gene
                rows.append({'chromosome': chrom, 'x': midpoint, 'logR': CT, 'betaT': np.nan, 'gene': gene,
                'weight': weight, 'depth': depth, 'bin_start':bin_start, 'bin_end':bin_end})
            continue
        
        # VCF positions
        var_starts = vcf_group['start'].values
        
        # CNR starts and ends
        cnr_starts = cnr_group['start'].values
        cnr_ends = cnr_group['end'].values
        
        # Find bin for each variant using searchsorted
        bin_idxs = np.searchsorted(cnr_starts, var_starts, side='right') - 1  # Rightmost bin <= var_start
        
        # Group variants by bin
        for bin_idx, bin_row in enumerate(cnr_group.itertuples()):
            # Find variants in this bin: bin_idxs == bin_idx and var_start < bin.end
            var_in_bin_mask = (bin_idxs == bin_idx) & (var_starts < bin_row.end)
            vars_in_bin = vcf_group[var_in_bin_mask]
            
            CT = bin_row.log2
            weight = bin_row.weight
            depth = bin_row.depth
            bin_start= bin_row.start
            bin_end=bin_row.end
            gene=bin_row.gene
            if not vars_in_bin.empty:
                # Add one row per variant
                for _, var_row in vars_in_bin.iterrows():
                    rows.append({'chromosome': chrom, 'x': var_row['start'], 'logR': CT, 'betaT': var_row['alt_freq'], 'gene': gene,
                    'weight': weight, 'depth': depth, 'bin_start':bin_start, 'bin_end':bin_end})
            else:
                # Add midpoint row with betaT=NaN
                midpoint = (bin_row.start + bin_row.end) // 2
                rows.append({'chromosome': chrom, 'x': midpoint, 'logR': CT, 'betaT': np.nan, 'gene': gene, 'weight': weight, 'depth': depth, 'bin_start':bin_start, 'bin_end':bin_end})
    
    if not rows:
        raise ValueError("No data rows generated.")
    # Create DataFrame
    pscbs_df = pd.DataFrame(rows)
    # pscbs_df["betaT"]=pscbs_df["betaT"].fillna(0.5)
    # Convert chromosome to int (X=23, Y=24)    
    pscbs_df['chromosome'] = pscbs_df['chromosome'].apply(lambda c: 23 if c=='X' else 24 if c == 'Y' else c).astype(int)

    pscbs_df=pscbs_df[(pscbs_df["gene"]=="-") | (pscbs_df["logR"].between(-3.0, 3.0))]

    # pscbs_df=pscbs_df[(pscbs_df["gene"]=="-") | (pscbs_df["logR"]>-4.0)]
    
    # Sort by chromosome and x
    pscbs_df = pscbs_df.sort_values(['chromosome', 'x']).reset_index(drop=True)
    return pscbs_df



    


def do_segmentation(
    cnarr: CNA,
    method: str,
    threshold: Optional[float] = None,
    variants: Optional[VariantArray] = None,
    skip_low: bool = False,
    skip_outliers: int = 10,
    min_weight: int = 0.1,
    save_dataframe: bool = False,
    rscript_path: str = "Rscript",
    processes: int = 1,
    smooth_cbs: bool = False,
    output_prefix: str = '',
) -> CNA:
    """Infer copy number segments from the given coverage table."""
    if method not in SEGMENT_METHODS:
        raise ValueError(
            "'method' must be one of: "
            + ", ".join(SEGMENT_METHODS)
            + "; got: "
            + repr(method)
        )

    if threshold is None:
        threshold = {
            "cbs": 0.0001,
            "flasso": 0.0001,
            "haar": 0.0001,
            "pscbs": 2,
        }.get(method)
    msg = "Segmenting with method " + repr(method)
    if threshold is not None:
        if method.startswith("hmm"):
            msg += f", smoothing window size {threshold},"
        elif method == "pscbs":
            msg += f", undoTCN set to {threshold}"
        else:
            msg += f", significance threshold {threshold},"
    msg += f" in {processes} processes"
    logging.info(msg)

    cna = _do_segmentation(
        cnarr,
        method,
        threshold,
        variants,
        skip_low,
        skip_outliers,
        min_weight,
        save_dataframe,
        rscript_path,
        output_prefix=output_prefix,
    )
    if save_dataframe:
        cna, rstr = cna
        rstr = _to_str(rstr)



    cna.sort_columns()
    if save_dataframe:
        return cna, rstr
    return cna

def _do_segmentation(
    cnarr: CNA,
    method: str,
    threshold: Optional[float],
    variants: Optional[VariantArray] = None,
    skip_low: bool = False,
    skip_outliers: int = 10,
    min_weight: int = 0,
    save_dataframe: bool = False,
    rscript_path: str = "Rscript",
    smooth_cbs: bool = False,
    output_prefix: str =''
) -> CNA:
    """Infer copy number segments from the given coverage table."""
    if not len(cnarr):
        return cnarr
    filtered_cn = cnarr.copy()
    # Filter out bins with no or near-zero sequencing coverage
    if skip_low:
        filtered_cn = filtered_cn.drop_low_coverage(verbose=False)
    # Filter by distance from rolling quantiles
    if skip_outliers:
        filtered_cn = drop_outliers(filtered_cn, 50, skip_outliers)
    # Filter by bin weights
    if min_weight:
        weight_too_low = (filtered_cn["weight"] < min_weight).fillna(True)
    else:
        weight_too_low = (filtered_cn["weight"] == 0).fillna(True)
    n_weight_too_low = weight_too_low.sum() if len(weight_too_low) else 0
    if n_weight_too_low:
        filtered_cn = filtered_cn[~weight_too_low]
        if min_weight:
            logging.debug(
                "Dropped %d bins with weight below %s", n_weight_too_low, min_weight
            )
        else:
            logging.debug("Dropped %d bins with zero weight", n_weight_too_low)

    if len(filtered_cn) != len(cnarr):
        msg = f"Dropped {len(cnarr) - len(filtered_cn)} / {len(cnarr)} bins"
        if cnarr["chromosome"].iat[0] == cnarr["chromosome"].iat[-1]:
            msg += " on chromosome " + str(cnarr["chromosome"].iat[0])
        logging.info(msg)
    if not len(filtered_cn):
        return filtered_cn
    
    seg_out = ""
    rscript = {
        "pscbs": PSCBS.PSCBS_RSCRIPT,
    }[method]

    filtered_cn["start"] += 1  # Convert to 1-indexed coordinates for R
    # filtered_cn["baf"] = variants.baf_by_ranges(filtered_cn)
    # print(filtered_cn.data)
    var_df=merge_logR_baf(filtered_cn.data, variants.data)
    # print(filtered_cn[filtered_cn.chromosome=="17"].data)
    # import seaborn as sns
    # import matplotlib.pyplot as plt
    # sns.scatterplot(data=filtered_cn[filtered_cn.chromosome=="17"].data, x="start", y="alt_freq")
    # plt.savefig(output_prefix+"/lala.pdf")
    # exit()
    with tempfile.NamedTemporaryFile(suffix=".cnr", mode="w+t") as tmp:
        # TODO tabio.write(filtered_cn, tmp, 'seg')
        var_df.to_csv(
            tmp, index=False, sep="\t", float_format="%.6g", mode="w+t"
        )
        # var_df.to_csv(
        #     "test.txt", index=False, sep="\t", float_format="%.6g", mode="w+t"
        # )
        tmp.flush()
        import json
        script_strings = {
            "probes_fname": tmp.name,
            "sample_id": cnarr.sample_id,
            "threshold": threshold,
            "smooth_cbs": smooth_cbs,
            "output_prefix": output_prefix,
        }
        
        # with open("temp.txt", "w") as handle:
        #     handle.write(rscript % script_strings)
        with core.temp_write_text(
            rscript % script_strings, mode="w+t"
        ) as script_fname:
            seg_out = core.call_quiet(
                rscript_path, "--no-restore", "--no-environ", script_fname
            )
    
    # Convert R dataframe contents (SEG) to a proper CopyNumArray
    # NB: Automatically shifts 'start' back from 1- to 0-indexed
    # print(seg_out.decode())
    
    segarr = tabio.read(StringIO(seg_out.decode()), "seg", into=CNA)

    segarr.meta = cnarr.meta.copy()
    # print(segarr.data)
    segarr = transfer_fields(segarr, cnarr)
    if save_dataframe:
        return segarr, seg_out
    return segarr


def __main__(args: argparse.Namespace) -> None:
    cnarr = read_cna(args.filename)
    # Lowering z to as low as possible since germline file is already pre-filtered for germline hets
    # cnvkit thresholds is very conservative 
    # Need to understand what ´zygosity_from_freq´ does exactly
    variants = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        0,
        # args.zygosity_freq
        0.05 # since already providing a germline file filtered for hetsnp reduce this to as low as possible
    )
    results = do_segmentation(
        cnarr,
        args.method,
        args.threshold,
        variants=variants,
        skip_low=args.drop_low_coverage,
        skip_outliers=args.drop_outliers,
        save_dataframe=bool(args.dataframe),
        rscript_path=args.rscript_path,
        processes=args.processes,
        output_prefix=args.output_prefix,
    )
    if args.dataframe:
        segments, dframe = results
        with open(args.dataframe, "w") as handle:
            handle.write(dframe)
        logging.info("Wrote %s", args.dataframe)
    else:
        segments = results
    tabio.write(segments, args.output or segments.sample_id + ".cns")


P_segment = argparse.ArgumentParser(
    description="CNVkit, a command-line toolkit for copy number analysis.",
    
)


P_segment.add_argument(
    "filename", help="Bin-level log2 ratios (.cnr file), as produced by 'fix'."
)
P_segment.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output table file name (CNR-like table of segments, .cns).",
)
P_segment.add_argument(
    "-d",
    "--dataframe",
    help="""File name to save the raw R dataframe emitted by CBS or Fused Lasso. (Useful
            for debugging.)""",
)

P_segment.add_argument(
    "--output_prefix",
    help="""File path to save the raw segmentation emitted by PSCBS  (Useful for debugging.)""",
)


P_segment.add_argument(
    "-m",
    "--method",
    default="pscbs",
    help="""Segmentation method (see docs), or 'none' for chromosome arm-level averages
            as segments. [Default: %(default)s]""",
)
P_segment.add_argument(
    "-t",
    "--threshold",
    type=float,
    help="""Significance threshold (p-value or FDR, depending on method) to accept
            breakpoints during segmentation. For HMM methods, this is the smoothing
            window size.""",
)
P_segment.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop very-low-coverage bins before segmentation to avoid false-positive
            deletions in poor-quality tumor samples.""",
)
P_segment.add_argument(
    "--drop-outliers",
    metavar="FACTOR",
    type=float,
    default=10,
    help="""Drop outlier bins more than this many multiples of the 95th quantile away
            from the average within a rolling window. Set to 0 for no outlier filtering.
            [Default: %(default)g]""",
)
P_segment.add_argument(
    "--rscript-path",
    metavar="PATH",
    default="Rscript",
    help="""Path to the Rscript executable to use for running R code. Use this option
            to specify a non-default R installation. [Default: %(default)s]""",
)
P_segment.add_argument(
    "-p",
    "--processes",
    nargs="?",
    type=int,
    const=0,
    default=1,
    help="""Number of subprocesses to segment in parallel. Give 0 or a negative value to
            use the maximum number of available CPUs. [Default: use 1 process]""",
)

P_segment_vcf = P_segment.add_argument_group(
    "To additionally segment SNP b-allele frequencies"
)
P_segment_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="VCF_filepath",
    help="""VCF file name containing variants for segmentation by allele
            frequencies.""",
)
P_segment_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Specify the name of the sample in the VCF (-v/--vcf) to use for b-allele
            frequency extraction and as the default plot title.""",
)
P_segment_vcf.add_argument(
    "-n",
    "--normal-id",
    help="""Corresponding normal sample ID in the input VCF (-v/--vcf). This sample is
            used to select only germline SNVs to plot b-allele frequencies.""",
)
P_segment_vcf.add_argument(
    "--min-variant-depth",
    type=int,
    default=20,
    help="""Minimum read depth for a SNV to be displayed in the b-allele frequency plot.
            [Default: %(default)s]""",
)
P_segment_vcf.add_argument(
    "-z",
    "--zygosity-freq",
    metavar="ALT_FREQ",
    nargs="?",
    type=float,
    const=0.25,
    help="""Ignore VCF's genotypes (GT field) and instead infer zygosity from allele
            frequencies. [Default if used without a number: %(const)s]""",
)

P_segment.set_defaults(func=__main__)
if __name__== "__main__":
    args= P_segment.parse_args()
__main__(args)