# Extension to call command to make it accept non-integer ploidy
"""Call copy number variants from segmented log2 ratios."""

from __future__ import annotations
import logging
import argparse
import numpy as np
from cnvlib import segfilters

from cnvlib.cnary import CopyNumArray
from cnvlib.vary import VariantArray
from numpy import ndarray
from pandas.core.frame import DataFrame
from pandas.core.series import Series

from skgenome import tabio


from cnvlib.cmdutil import (
    load_het_snps,
    read_cna,
    verify_sample_sex,
    write_tsv,
    write_text,
    write_dataframe,
)

def do_call(
    cnarr: CopyNumArray,
    variants: VariantArray | None = None,
    method: str = "threshold",
    ploidy: float = 2,
    purity: float | None = None,
    is_haploid_x_reference: bool = False,
    is_sample_female: bool = False,
    diploid_parx_genome: str | None = None,
    filters: list[str] | None = None,
    thresholds: tuple[float, float, float, float] | ndarray = (
        -1.1,
        -0.25,
        0.2,
        0.7,
    ),
) -> CopyNumArray:

    if method not in ("threshold", "clonal", "none"):
        raise ValueError("Argument `method` must be one of: clonal, threshold")

    outarr = cnarr.copy()
    
    if variants:
        outarr["baf"] = variants.baf_by_ranges(outarr)

    if purity and purity < 1.0:
        print(purity, ploidy)
        print("Rescaling sample with purity %g, ploidy %g", purity, ploidy)
        absolutes = absolute_clonal(
            outarr,
            ploidy,
            purity,
            is_haploid_x_reference,
            diploid_parx_genome,
            is_sample_female,
        )
        # Recalculate sample log2 ratios after rescaling for purity
        outarr["log2"] = log2_ratios(
            outarr, absolutes, ploidy, is_haploid_x_reference, diploid_parx_genome
        )
        if variants:
            # Rescale b-allele frequencies for purity
            outarr["baf"] = rescale_baf(purity, outarr["baf"])
    
    if method != "none":
        outarr["cn"] = absolutes.round().astype("int")
        if "baf" in outarr:
            # Calculate major and minor allelic copy numbers (s.t. cn1 >= cn2)
            upper_baf = ((outarr["baf"] - 0.5).abs() + 0.5).fillna(1.0).to_numpy()
            outarr["cn1"] = (
                (absolutes * upper_baf).round().clip(0, outarr["cn"]).astype("int")
            )
            outarr["cn2"] = outarr["cn"] - outarr["cn1"]
            is_null = outarr["baf"].isna() & (outarr["cn"] > 0)
            outarr[is_null, "cn1"] = np.nan
            outarr[is_null, "cn2"] = np.nan

    outarr.sort_columns()
    return outarr


def log2_ratios(
    cnarr: CopyNumArray,
    absolutes: Series,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    min_abs_val: float = 1e-3,
    round_to_int: bool = False,
) -> Series:
    """Convert absolute copy numbers to log2 ratios.

    Optionally round copy numbers to integers.

    Account for reference sex & ploidy of sex chromosomes.
    """
    # Round absolute copy numbers to integer values
    if round_to_int:
        absolutes = absolutes.round()
    
    # Avoid a logarithm domain error
    ratios = np.log2(np.maximum(absolutes / ploidy, min_abs_val))
    # Adjust sex chromosomes to be relative to the reference
    if is_haploid_x_reference:
        ratios[(cnarr.chr_x_filter(diploid_parx_genome)).to_numpy()] += 1.0
    ratios[(cnarr.chr_y_filter(diploid_parx_genome)).to_numpy()] += 1.0
    print(ratios)
    return ratios

def absolute_clonal(
    cnarr: CopyNumArray,
    ploidy: float,
    purity: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> Series:
    """Calculate absolute copy number values from segment or bin log2 ratios."""
    df = absolute_dataframe(
        cnarr,
        ploidy,
        purity,
        is_haploid_x_reference,
        diploid_parx_genome,
        is_sample_female,
    )

    return df["absolute"]



def absolute_dataframe(
    cnarr: CopyNumArray,
    ploidy: float,
    purity: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> DataFrame:
    """Absolute, expected and reference copy number in a DataFrame."""
    df = get_as_dframe_and_set_reference_and_expect_copies(
        cnarr, ploidy, is_haploid_x_reference, diploid_parx_genome, is_sample_female
    )
    df["absolute"] = df.apply(
        lambda row: _log2_ratio_to_absolute(
            row["log2"], row["reference"], row["expect"], purity
        ),
        axis=1,
    )
    return df[["absolute", "expect", "reference"]]



def get_as_dframe_and_set_reference_and_expect_copies(
    cnarr: CopyNumArray,
    ploidy: float,
    is_haploid_x_reference: bool,
    diploid_parx_genome: str | None,
    is_sample_female: bool,
) -> DataFrame:
    """Determine the number copies of a chromosome expected and in reference.

    For sex chromosomes, these values may not be the same ploidy as the
    autosomes. The "reference" number is the chromosome's ploidy in the
    CNVkit reference, while "expect" is the chromosome's neutral ploidy in the
    given sample, based on the specified sex of each. E.g., given a female
    sample and a male reference, on chromosome X the "reference" value is 1 but
    "expect" is 2. Note that the "reference" value for chromosome Y is always 1
    (better: `ploidy / 2`, see implementation below) to avoid divide-by-zero
    problems. The default reference is thus XXY (i.e. Klinefelter syndrome).

    Returns
    -------
    tuple
        A pair of integers: number of copies in the reference, and expected in
        the sample.
    """
    df = cnarr.copy().data

    # Set all to default value (i.e. for autsosomes):
    df["reference"] = np.repeat(ploidy, len(df))

    #<-- expected ploidy in humans should be two not the value of ploidy which --->
    #<-- which is tumor specific for the overall pipeline maybe pass a argument -->
    #<-- which captures the normal ploidy of the species ------------------------->
    df["expect"] = np.repeat(2, len(df)) 


    df.loc[cnarr.chr_x_filter(diploid_parx_genome), "reference"] = (
        ploidy // 2 if is_haploid_x_reference else ploidy
    )
    df.loc[cnarr.chr_x_filter(diploid_parx_genome), "expect"] = (
        ploidy if is_sample_female else ploidy // 2
    )

    df.loc[cnarr.chr_y_filter(diploid_parx_genome), "reference"] = ploidy // 2
    df.loc[cnarr.chr_y_filter(diploid_parx_genome), "expect"] = (
        0 if is_sample_female else ploidy // 2
    )
    if diploid_parx_genome is not None:
        # PAR1/2 are not covered on Y at all.
        df.loc[cnarr.pary_filter(diploid_parx_genome), "reference"] = 0
        df.loc[cnarr.pary_filter(diploid_parx_genome), "expect"] = 0
    return df




def _log2_ratio_to_absolute(
    log2_ratio: float,
    ref_copies: int,
    expect_copies: int,
    purity: float | None = None,
) -> float:
    """Transform a log2 ratio to absolute linear scale (for an impure sample).

    Does not round to an integer absolute value here.

    Math::

        log2_ratio = log2(ncopies / ploidy)
        2^log2_ratio = ncopies / ploidy
        ncopies = ploidy * 2^log2_ratio

    With rescaling for purity::

        let v = log2 ratio value, p = tumor purity,
            r = reference ploidy, x = expected ploidy,
            n = tumor ploidy ("ncopies" above);

        v = log_2(p*n/r + (1-p)*x/r)
        2^v = p*n/r + (1-p)*x/r
        n*p/r = 2^v - (1-p)*x/r
        n = (r*2^v - x*(1-p)) / p

    If purity adjustment is skipped (p=1; e.g. if germline or if scaling for
    heterogeneity was done beforehand)::

        n = r*2^v
    """
    if purity and purity < 1.0:
        ncopies = (ref_copies * 2**log2_ratio - expect_copies * (1 - purity)) / purity
    else:
        ncopies = _log2_ratio_to_absolute_pure(log2_ratio, ref_copies)
    return ncopies


def _log2_ratio_to_absolute_pure(log2_ratio: float, ref_copies: float) -> float:
    """Transform a log2 ratio to absolute linear scale (for a pure sample).

    Purity adjustment is skipped. This is appropriate if the sample is germline
    or if scaling for tumor heterogeneity was done beforehand.

    .. math :: n = r*2^v
    """
    ncopies = ref_copies * 2**log2_ratio
    return ncopies


def rescale_baf(purity: float, observed_baf: Series, normal_baf: float = 0.5) -> Series:
    """Adjust B-allele frequencies for sample purity.

    Math::

        t_baf*purity + n_baf*(1-purity) = obs_baf
        obs_baf - n_baf * (1-purity) = t_baf * purity
        t_baf = (obs_baf - n_baf * (1-purity))/purity
    """
    # ENH: use normal_baf array if available
    tumor_baf = (observed_baf - normal_baf * (1 - purity)) / purity
    # ENH: warn if tumor_baf < 0 -- purity estimate may be too low
    return tumor_baf


def _cmd_call(args: argparse.Namespace) -> None:
    """Call copy number variants from segmented log2 ratios."""
    if args.purity_file:
        args.purity, args.ploidy = purity.read_purity_tsv(args.purity_file)
        logging.info(
            "Using purity %.4f and ploidy %g from %s",
            args.purity,
            args.ploidy,
            args.purity_file,
        )

    cnarr = read_cna(args.filename)
    if args.center_at:
        logging.info("Shifting log2 ratios by %f", -args.center_at)
        cnarr["log2"] -= args.center_at
    elif args.center:
        cnarr.center_all(
            args.center,
            skip_low=args.drop_low_coverage,
            verbose=True,
            diploid_parx_genome=args.diploid_parx_genome,
        )

    varr = load_het_snps(
        args.vcf,
        args.sample_id,
        args.normal_id,
        args.min_variant_depth,
        args.zygosity_freq,
    )
    is_sample_female = (
        verify_sample_sex(
            cnarr, args.sample_sex, args.male_reference, args.diploid_parx_genome
        )
        if args.purity and args.purity < 1.0
        else None
    )
    cnarr = do_call(
        cnarr,
        varr,
        args.method,
        args.ploidy,
        args.purity,
        args.male_reference,
        is_sample_female,  # type: ignore[arg-type]
        args.diploid_parx_genome,
        args.filters,
        args.thresholds,
    )
    print("hiu")
    tabio.write(cnarr, args.output or cnarr.sample_id + ".call.cns")


def csvstring(text):
    return tuple(map(float, text.split(",")))


def purity_value(text: str) -> float:
    """Argparse type: tumor purity/cellularity, must be in (0, 1]."""
    value = float(text)
    if not 0.0 < value <= 1.0:
        raise argparse.ArgumentTypeError(f"purity must be in (0, 1], got {value}")
    return value


def ploidy_value(text: str) -> float:
    """Argparse type: sample ploidy, must be >= 1."""
    value = float(text)
    if value < 1:
        raise argparse.ArgumentTypeError(f"ploidy must be >= 1, got {value}")
    return value

def add_sample_sex(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-x",
        "--sample-sex",
        "-g",
        "--gender",
        dest="sample_sex",
        choices=("m", "y", "male", "Male", "f", "x", "female", "Female"),
        help="""Specify the sample's chromosomal sex as male or female. (Otherwise
                guessed from X and Y coverage).""",
    )
def add_snp_vcf_args(P: argparse._ActionsContainer, *, short_min_depth: bool = False) -> None:
    """Add --normal-id, --min-variant-depth, and --zygosity-freq arguments."""
    P.add_argument(
        "-n",
        "--normal-id",
        help="Corresponding normal sample ID in the input VCF.",
    )

    min_depth_flags = (["-m", "--min-variant-depth"] if short_min_depth else ["--min-variant-depth"])
    P.add_argument(
        *min_depth_flags,
        type=int,
        default=20,
        help="""Minimum read depth for a SNV to be used in the b-allele frequency calculation. [Default: %(default)s]""",
    )
    P.add_argument(
        "-z",
        "--zygosity-freq",
        metavar="ALT_FREQ",
        nargs="?",
        type=float,
        const=0.25,
        help="""Ignore VCF's genotypes (GT field) and instead infer zygosity from allele frequencies. [Default if used without a number: %(const)s]""",
    )

def add_diploid_parx_genome(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "--diploid-parx-genome",
        type=str,
        help="Considers the given human genome's PAR of chromosome X as autosomal. Example: 'grch38'",
        )

def add_haploid_x_reference(P: argparse._ActionsContainer) -> None:
    P.add_argument(
        "-y",
        "--male-reference",
        "--haploid-x-reference",
        action="store_true",
        help="""Assume inputs were normalized to a male reference (i.e. female samples
                will have +1 log-CNR of chrX; otherwise male samples would have -1
                chrX).""",
    )


P_call = argparse.ArgumentParser(
    description="CNVkit, a command-line toolkit for copy number analysis.",
    
)

P_call.add_argument("filename", help="Copy ratios (.cnr or .cns).")
P_call.add_argument(
    "--center",
    nargs="?",
    const="median",
    choices=("mean", "median", "mode", "biweight"),
    help="""Re-center the log2 ratio values using this estimator of the center or
            average value. ('median' if no argument given.)""",
)
P_call.add_argument(
    "--center-at",
    type=float,
    help="""Subtract a constant number from all log2 ratios. For "manual" re-centering,
            in case the --center option gives unsatisfactory results.)""",
)
P_call.add_argument(
    "--filter",
    action="append",
    default=[],
    dest="filters",
    choices=(
        "ampdel",
        "cn",
        "ci",
        "sem",  # 'bic'
    ),
    help="""Merge segments flagged by the specified filter(s) with the adjacent
            segment(s).""",
)
P_call.add_argument(
    "-m",
    "--method",
    choices=("threshold", "clonal", "none"),
    default="threshold",
    help="""Calling method. [Default: %(default)s]""",
)
P_call.add_argument(
    "-t",
    "--thresholds",
    type=csvstring,
    default="-1.1,-0.25,0.2,0.7",
    help="""Hard thresholds for calling each integer copy number, separated by commas.
            Use the '=' sign on the command line, e.g.: -t=-1,0,1
            [Default: %(default)s]""",
)
P_call.add_argument(
    "--ploidy",
    type=ploidy_value,
    default=2,
    help="Ploidy of the sample cells. [Default: %(default)g]",
)
P_call.add_argument(
    "--purity",
    type=purity_value,
    help="Estimated tumor cell fraction, a.k.a. purity or cellularity.",
)
P_call.add_argument(
    "--purity-file",
    metavar="FILENAME",
    help="""Tab-separated file with columns 'purity', 'ploidy', and 'score'
            (e.g. output of the 'purity' command). Uses values from the first
            data row. Overrides --purity and --ploidy.""",
)
P_call.add_argument(
    "--drop-low-coverage",
    action="store_true",
    help="""Drop very-low-coverage bins before segmentation to avoid false-positive
            deletions in poor-quality tumor samples.""",
)

P_call.add_argument(
    "-o",
    "--output",
    metavar="FILENAME",
    help="Output table file name (CNR-like table of segments, .cns).",
)

P_call_vcf = P_call.add_argument_group(
    "To additionally process SNP b-allele frequencies for allelic copy number"
)
P_call_vcf.add_argument(
    "-v",
    "--vcf",
    metavar="FILENAME",
    help="""VCF file name containing variants for calculation of b-allele
            frequencies.""",
)
P_call_vcf.add_argument(
    "-i",
    "--sample-id",
    help="""Name of the sample in the VCF (-v/--vcf) to use for b-allele
            frequency extraction.""",
)

# P_call_vcf.add_argument(
#         "--diploid-parx-genome",
#         type=str,
#         help="Considers the given human genome's PAR of chromosome X as autosomal. Example: 'grch38'"
# )


add_sample_sex(P_call)
add_haploid_x_reference(P_call)
add_snp_vcf_args(P_call_vcf)
add_diploid_parx_genome(P_call)
P_call.set_defaults(func=_cmd_call)
# P_segment.set_defaults(func=__main__)
if __name__== "__main__":
    args= P_call.parse_args()
_cmd_call(args)