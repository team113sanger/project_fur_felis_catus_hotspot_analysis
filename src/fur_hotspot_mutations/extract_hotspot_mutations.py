import typing as t
import argparse
from pathlib import Path
import warnings

import pandas as pd

from utils.logging_utils import setup_logging, update_logger_level
from utils.maf_utils import is_maf_format
from utils import constants

LOGGER = setup_logging()

# CONSTANTS
# This constant is referenced by functions in other modules (e.g. cli.py)
# so do not factor it out.
COMMAND_NAME = constants.COMMAND_NAME__EXTRACT_HOTSPOT_MUTATIONS
DEFAULT_MIN_SAMPLES = 2

# Columns a hotspot variant file must contain, and the optional columns that
# are used for matching against the MAF if they are present.
HOTSPOT_REQUIRED_COLUMNS = [
    "Chromosome",
    "Start_Position",
    "Reference_Allele",
    "Tumor_Seq_Allele2",
]
HOTSPOT_OPTIONAL_COLUMNS = ["End_Position"]
# Cap on how many missing hotspot variants are named in the warning.
MAX_MISSING_HOTSPOTS_LOGGED = 10

# FUNCTIONS


def get_argparser(
    subparser: t.Optional[argparse._SubParsersAction] = None,
) -> argparse.ArgumentParser:
    """
    Either returns a new ArgumentParser instance or a subparser for the extract_hotspot_mutations command.

    A subparser is preferred, with unspecified behavior preserved for backwards
    compatibility.
    """
    description = constants.DESCRIPTION__EXTRACT_HOTSPOT_MUTATIONS
    if subparser is None:
        parser = argparse.ArgumentParser(description=description)
    else:
        short_help = constants.SHORT_HELP__EXTRACT_HOTSPOT_MUTATIONS
        parser = subparser.add_parser(
            COMMAND_NAME, description=description, help=short_help
        )

    parser.add_argument(
        "-i",
        metavar="INPUT_MAF",
        nargs=1,
        type=Path,
        required=True,
        help="Path to the input MAF file from which hotspot mutations will be extracted.",
    )
    parser.add_argument(
        "-m",
        metavar="MIN_SAMPLES",
        nargs=1,
        type=int,
        default=None,
        help=(
            "Minimum number of samples required for a mutation to be classified as a hotspot mutation. "
            f"Default value: {DEFAULT_MIN_SAMPLES}. Ignored when --hotspots is given."
        ),
    )
    parser.add_argument(
        "--hotspots",
        metavar="HOTSPOTS_TSV",
        type=Path,
        default=None,
        help=(
            "Path to a TSV file of known hotspot variants. When given, MAF variants "
            "matching an entry in this file are extracted instead of applying the "
            "recurrence (-m) filter. Required columns: "
            f"{', '.join(HOTSPOT_REQUIRED_COLUMNS)}. Optional columns: "
            f"{', '.join(HOTSPOT_OPTIONAL_COLUMNS)}. Positions and alleles must follow "
            "MAF conventions. Only variants present in at least one sample of the "
            "MAF can be extracted."
        ),
    )
    parser.add_argument(
        "-o",
        metavar="OUTPUT_MAF",
        nargs=1,
        type=Path,
        required=True,
        help="Path to the output MAF file where extracted hotspot mutations will be saved.",
    )
    parser.add_argument(
        "--log-level",
        type=str,
        choices=["DEBUG", "INFO", "WARNING", "ERROR", "CRITICAL"],
        default="INFO",
        help="Set the logging level (default: INFO)",
    )

    return parser


def _parse_hotspot_positions(
    hotspot_df: pd.DataFrame, hotspot_file: Path
) -> pd.DataFrame:
    """Cast the position columns of a hotspot variant DataFrame to int."""
    for col in ["Start_Position", "End_Position"]:
        if col not in hotspot_df.columns:
            continue
        try:
            hotspot_df[col] = hotspot_df[col].astype(int)
        except ValueError as e:
            raise ValueError(
                f"Column '{col}' in hotspot variant file {str(hotspot_file)} "
                f"must contain integers: {e}"
            ) from e
    return hotspot_df


def load_hotspot_variants(hotspot_file: Path) -> pd.DataFrame:
    """
    Load a TSV file of known hotspot variants.

    The file must contain the columns in HOTSPOT_REQUIRED_COLUMNS and may
    contain those in HOTSPOT_OPTIONAL_COLUMNS; any other columns are ignored.
    Lines starting with '#' are treated as comments.

    Parameters:
    hotspot_file (Path): Path to the hotspot variant TSV file.

    Returns:
    pd.DataFrame: Deduplicated hotspot variants with string chromosomes and
    alleles, and integer positions.
    """
    LOGGER.info(f"Loading hotspot variants from {str(hotspot_file)} ...")
    hotspot_df = pd.read_csv(
        hotspot_file, sep="\t", comment="#", dtype=str, keep_default_na=False
    )
    hotspot_df.columns = hotspot_df.columns.str.strip()

    missing = [c for c in HOTSPOT_REQUIRED_COLUMNS if c not in hotspot_df.columns]
    if missing:
        raise ValueError(
            f"Required column(s) {', '.join(missing)} not found in the hotspot "
            f"variant file {str(hotspot_file)}."
        )

    columns = HOTSPOT_REQUIRED_COLUMNS + [
        c for c in HOTSPOT_OPTIONAL_COLUMNS if c in hotspot_df.columns
    ]
    hotspot_df = hotspot_df[columns].apply(lambda col: col.str.strip())

    empty_rows = (hotspot_df == "").any(axis=1)
    if empty_rows.any():
        raise ValueError(
            f"Hotspot variant file {str(hotspot_file)} has empty values in "
            f"{int(empty_rows.sum())} row(s)."
        )

    hotspot_df = _parse_hotspot_positions(hotspot_df, hotspot_file)
    hotspot_df = hotspot_df.drop_duplicates().reset_index(drop=True)
    if hotspot_df.empty:
        raise ValueError(
            f"Hotspot variant file {str(hotspot_file)} contains no variants."
        )

    LOGGER.info(f"Loaded {len(hotspot_df)} unique hotspot variants.")
    return hotspot_df


def _variant_key_index(df: pd.DataFrame, columns: t.List[str]) -> pd.MultiIndex:
    """
    Build a MultiIndex of variant keys with all values cast to string, so that
    MAF and hotspot file values compare equal regardless of dtype (e.g. a
    chromosome read as int in one and str in the other). Positions are
    normalised through a nullable integer first so that e.g. 100.0 and 100
    give the same key.
    """
    keys = df[columns].copy()
    for col in ["Start_Position", "End_Position"]:
        if col in keys.columns:
            keys[col] = pd.to_numeric(keys[col], errors="coerce").astype("Int64")
    return pd.MultiIndex.from_frame(keys.astype(str))


def _select_listed_hotspots(
    maf_df: pd.DataFrame, hotspot_df: pd.DataFrame
) -> pd.DataFrame:
    """
    Return the MAF rows matching a variant in the hotspot variant DataFrame.

    Matching is on chromosome, start position and alleles (plus end position
    if the hotspot file provides it); gene symbols are not used. Hotspot
    variants absent from the MAF are reported, since they cannot be rescued
    downstream without a MAF row to use as a template.
    """
    match_columns = list(hotspot_df.columns)
    maf_keys = _variant_key_index(maf_df, match_columns)
    hotspot_keys = _variant_key_index(hotspot_df, match_columns)

    found_in_maf = hotspot_keys.isin(maf_keys)
    n_found = int(found_in_maf.sum())
    LOGGER.info(
        f"{n_found} of {len(hotspot_keys)} hotspot variants were found in the MAF."
    )
    n_missing = len(hotspot_keys) - n_found
    if n_missing:
        missing = [":".join(key) for key in hotspot_keys[~found_in_maf]]
        examples = ", ".join(missing[:MAX_MISSING_HOTSPOTS_LOGGED])
        if n_missing > MAX_MISSING_HOTSPOTS_LOGGED:
            examples += ", ... (run with --log-level DEBUG for the full list)"
        LOGGER.warning(
            f"{n_missing} of {len(hotspot_keys)} hotspot variants were not found in "
            "the MAF and will not be extracted (a variant must be called in at least "
            f"one sample to be rescued): {examples}"
        )
        LOGGER.debug(f"Hotspot variants not found in the MAF: {', '.join(missing)}")

    return maf_df[maf_keys.isin(hotspot_keys)]


def extract_hotspot_mutations(
    maf_file,
    min_samples=DEFAULT_MIN_SAMPLES,
    output_maf=None,
    save_to_file=True,
    hotspot_variants: t.Optional[pd.DataFrame] = None,
):
    """
    Extract hotspot mutations from a MAF file.

    By default hotspots are defined by recurrence: the same gene, genomic
    position and alleles occurring in at least `min_samples` samples.

    If `hotspot_variants` is given, it replaces the recurrence filter: every
    MAF variant matching an entry in `hotspot_variants` is extracted, however
    many samples it occurs in, and `min_samples` is ignored.

    Parameters:
    maf_file (str): Path to the input MAF file.
    min_samples (int): Minimum number of samples for a recurrence hotspot.
    output_maf (str, optional): Path to save the new MAF file containing hotspot mutations.
    save_to_file (bool): Whether to save the result to a file. Defaults to True.
    hotspot_variants (pd.DataFrame, optional): Known hotspot variants, as
        returned by load_hotspot_variants().

    Returns:
    pd.DataFrame: DataFrame of the hotspot mutations.
    """
    LOGGER.info(f"Extracting hotspot mutations from {str(maf_file)} ...")

    # Load the MAF file into a DataFrame
    maf_df = pd.read_csv(maf_file, sep="\t", comment="#", low_memory=False)

    # Ensure required columns are present
    required_columns = [
        "Hugo_Symbol",
        "Chromosome",
        "Start_Position",
        "End_Position",
        "Reference_Allele",
        "Tumor_Seq_Allele2",
        "Tumor_Sample_Barcode",
    ]
    for col in required_columns:
        if col not in maf_df.columns:
            raise ValueError(f"Required column '{col}' not found in the MAF file.")

    # Remove duplicate rows for the same mutation-sample pair
    maf_df = maf_df.drop_duplicates(
        subset=[
            "Hugo_Symbol",
            "Chromosome",
            "Start_Position",
            "End_Position",
            "Reference_Allele",
            "Tumor_Seq_Allele2",
            "Tumor_Sample_Barcode",
        ]
    )

    if hotspot_variants is not None:
        LOGGER.info("Identifying MAF variants matching the hotspot variant list ...")
        hotspot_maf = _select_listed_hotspots(maf_df, hotspot_variants).reset_index(
            drop=True
        )
    else:
        # Group by mutation-specific attributes and count unique samples
        grouped = (
            maf_df.groupby(
                [
                    "Hugo_Symbol",
                    "Chromosome",
                    "Start_Position",
                    "End_Position",
                    "Reference_Allele",
                    "Tumor_Seq_Allele2",
                ]
            )
            .agg({"Tumor_Sample_Barcode": pd.Series.nunique})
            .reset_index()
        )

        # Filter for mutations occurring in at least the minimum number of samples
        LOGGER.info(
            f"Identifying hotspot muations present in at least {min_samples} samples ..."
        )
        hotspot_mutations = grouped[grouped["Tumor_Sample_Barcode"] >= min_samples]

        # Merge with the original MAF to retain all details for hotspot mutations
        hotspot_maf = pd.merge(
            maf_df,
            hotspot_mutations[
                [
                    "Hugo_Symbol",
                    "Chromosome",
                    "Start_Position",
                    "End_Position",
                    "Reference_Allele",
                    "Tumor_Seq_Allele2",
                ]
            ],
            on=[
                "Hugo_Symbol",
                "Chromosome",
                "Start_Position",
                "End_Position",
                "Reference_Allele",
                "Tumor_Seq_Allele2",
            ],
            how="inner",
        )

    # Sort by chromosome and position
    hotspot_maf["Chromosome"] = hotspot_maf["Chromosome"].astype(str)
    hotspot_maf["Start_Position"] = hotspot_maf["Start_Position"].astype(int)
    hotspot_maf.sort_values(by=["Chromosome", "Start_Position"], inplace=True)

    # Save the hotspot mutations to a new MAF file (if required)
    if save_to_file and output_maf:
        hotspot_maf.to_csv(output_maf, sep="\t", index=False)
        LOGGER.info(
            f"Output MAF file with hotspot mutations written to {str(output_maf)}"
        )

    return hotspot_maf


def main(args: argparse.Namespace) -> None:
    # Parse command line arguments
    input_maf = args.i[0]
    min_samples = args.m[0] if args.m is not None else DEFAULT_MIN_SAMPLES
    output_maf = args.o[0]
    hotspot_file = args.hotspots
    update_logger_level(LOGGER, args.log_level)

    LOGGER.debug(f"Input MAF: {input_maf}")
    LOGGER.debug(f"Minimum number of samples: {min_samples}")
    LOGGER.debug(f"Hotspot variant file: {hotspot_file}")
    LOGGER.debug(f"Output MAF: {output_maf}")

    hotspot_variants = None
    if hotspot_file is not None:
        if args.m is not None:
            LOGGER.warning(
                "Both -m and --hotspots were given: -m is ignored and hotspots "
                "are taken from the hotspot variant file."
            )
        if not hotspot_file.is_file():
            raise FileNotFoundError(
                f"Hotspot variant file not found: {str(hotspot_file)}"
            )
        hotspot_variants = load_hotspot_variants(hotspot_file)

    # Check if input file is in MAF format
    if is_maf_format(input_maf):
        extract_hotspot_mutations(
            input_maf,
            min_samples=min_samples,
            output_maf=output_maf,
            save_to_file=True,
            hotspot_variants=hotspot_variants,
        )
    else:
        raise ValueError(
            f"{str(input_maf)} is not a valid MAF file. Please check input data."
        )


if __name__ == "__main__":
    # The if-name-equals-main block is no-longer the preferred way to run scripts, as
    # we have moved to using a unified entry point for the CLI.
    #
    # However for backwards compatibility we show the user a deprecation warning.
    warnings.warn(
        (
            f"The script `{__file__}` should be run using the CLI program "
            f"running `{constants.PROGRAM_NAME}`."
        ),
        FutureWarning,
    )
    parser = get_argparser(subparser=None)
    args = parser.parse_args()
    main(args)
