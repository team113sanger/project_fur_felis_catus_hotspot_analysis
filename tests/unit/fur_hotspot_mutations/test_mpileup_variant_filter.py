from collections import Counter
import logging
from pathlib import Path

import pandas as pd
import pytest

from fur_hotspot_mutations.mpileup_variant_filter import (
    tsv_to_df,
    extract_true_positives_from_mpileup_df,
    extract_false_negatives_from_mpileup_df,
    _check_tn_pairs,
    _extract_tn_pairs_from_df,
    _count_germline_tn_pairs,
    _resolve_overlapping_candidates,
    _get_matched_normal,
    _convert_chromosome_to_string,
    _construct_variant_file_row,
    write_variants_to_variant_file,
    process_true_positives,
    process_false_negatives,
    ensure_variant_file_header,
    get_argparser,
    main,
    VARIANT_FILE_HEADER,
)
from tests.mocks.mock_files import (
    get_example_mpileup_file,
    get_example_tn_pairs_file,
)

from utils import constants


# FIXTURES
@pytest.fixture
def mpileup_file() -> Path:
    """
    Fixture to provide an example mpileup file.

    Returns:
        Path: The path to the example mpileup file.
    """
    example_mpileup_file = get_example_mpileup_file()
    return example_mpileup_file


@pytest.fixture
def mpileup_df(mpileup_file) -> pd.DataFrame:
    """
    Fixture to provide a DataFrame of the example mpileup data.

    Returns:
        pd.DataFrame: The mpileup DataFrame.
    """
    df = pd.read_csv(mpileup_file, sep="\t", comment="#")
    return df


@pytest.fixture
def tn_pairs_file() -> Path:
    """
    Fixture to provide an example tumour-normal pairs file.

    Returns:
        Path: The path to the example tumour-normal pairs file.
    """
    example_tn_pairs_file = get_example_tn_pairs_file()
    return example_tn_pairs_file


@pytest.fixture
def tn_pairs_df(tn_pairs_file) -> pd.DataFrame:
    """
    Fixture to provide a DataFrame of the tumour-normal pairs data.

    Returns:
        pd.DataFrame: The tumour-normal pairs DataFrame.
    """
    df = pd.read_csv(tn_pairs_file, sep="\t")
    return df


# TESTS


# Tests for tsv_to_df


def test_tsv_to_df_valid_file(mpileup_file):
    """
    Test that tsv_to_df correctly reads a valid TSV file into a DataFrame.
    """
    # When
    df = tsv_to_df(mpileup_file)

    # Then
    assert isinstance(df, pd.DataFrame)
    assert not df.empty


def test_tsv_to_df_file_not_found(tmp_path):
    """
    Test that tsv_to_df raises a ValueError when the file does not exist.
    """
    # Given
    non_existent_file = tmp_path / "non_existent_file.tsv"

    # Then
    with pytest.raises(
        ValueError, match=r"Error: .* does not exist\. Please check the file path\."
    ):
        tsv_to_df(non_existent_file)


def test_tsv_to_df_empty_file(tmp_path):
    """
    Test that tsv_to_df raises a ValueError when the file is empty.
    """
    # Given
    empty_file = tmp_path / "empty_file.tsv"
    empty_file.write_text("")

    # Then
    with pytest.raises(ValueError, match=r"Error: .* is empty"):
        tsv_to_df(empty_file)


def test_tsv_to_df_invalid_format(tmp_path):
    """
    Test that tsv_to_df raises a ValueError when the file cannot be read due to invalid format.
    """
    # Given
    invalid_data = "This is not a valid TSV content"
    invalid_file = tmp_path / "invalid_file.tsv"
    invalid_file.write_text(invalid_data)

    # Then
    with pytest.raises(ValueError, match=r".* is not tab-delimited"):
        tsv_to_df(invalid_file)


# Tests for extract_true_positives_from_mpileup_df
def test_extract_true_positives_from_mpileup_df_valid_data(mpileup_df, caplog):
    """
    Test that extract_true_positives_from_mpileup_df correctly extracts true positives from valid data.
    """
    # Given
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)
    expected_true_pos_genes = ["TP53", "EGFR", "BRAF", "IDH1", "KRAS"]

    # When
    result_df = extract_true_positives_from_mpileup_df(mpileup_df)

    # Then
    assert list(result_df["Hugo_Symbol"]) == expected_true_pos_genes
    assert len(result_df) == len(expected_true_pos_genes)
    assert f"Detected {result_df.shape[0]} true positive variants." in caplog.text


def test_extract_true_positives_from_mpileup_df_no_true_pos(tmp_path, caplog):
    """
    Test that extract_true_positives_from_mpileup_df handles cases where there are no true positives.
    """
    # Given
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)
    no_true_pos_data = """Hugo_Symbol\tGene\tHGVSp_Short\tChromosome\tStart_Position\tEnd_Position\tVariant_Type\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tVar_in_MAF\tStatus
TP53\tTP53\tp.R175H\t17\t7579472\t7579472\tSNP\tC\tT\tSample_T1\t45\t100\t0.45\tPRESENT_IN_MAF\tFALSE_NEGATIVE
"""
    no_true_pos_file = tmp_path / "no_true_pos.tsv"
    no_true_pos_file.write_text(no_true_pos_data)
    no_true_pos_df = pd.read_csv(no_true_pos_file, sep="\t", comment="#")

    # When
    result_df = extract_true_positives_from_mpileup_df(no_true_pos_df)

    # Then
    assert result_df.empty
    assert "No true positives detected" in caplog.text


# Tests for extract_false_negatives_from_mpileup_df
def test_extract_false_negatives_from_mpileup_df_valid_data(mpileup_df, caplog):
    """
    Test that extract_false_negatives_from_mpileup_df correctly extracts false negatives from valid data.
    """
    # Given
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)
    expected_false_neg_counts = Counter(
        {"TP53": 2, "EGFR": 3, "BRAF": 8, "IDH1": 3, "KRAS": 2}
    )

    # When
    result_df = extract_false_negatives_from_mpileup_df(mpileup_df)
    actual_false_neg_counts = Counter(result_df["Hugo_Symbol"])

    # Then
    assert actual_false_neg_counts == expected_false_neg_counts
    assert f"Detected {result_df.shape[0]} false negative variants." in caplog.text


def test_extract_false_negatives_from_mpileup_df_no_false_neg(tmp_path, caplog):
    """
    Test that extract_false_negatives_from_mpileup_df handles cases where there are no false negatives.
    """
    # Given
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)
    no_false_neg_data = """Hugo_Symbol\tGene\tHGVSp_Short\tChromosome\tStart_Position\tEnd_Position\tVariant_Type\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tVar_in_MAF\tStatus
TP53\tTP53\tp.R175H\t17\t7579472\t7579472\tSNP\tC\tT\tSample_T1\t45\t100\t0.45\tPRESENT_IN_MAF\tTRUE_POSITIVE
"""
    no_false_neg_file = tmp_path / "no_false_neg.tsv"
    no_false_neg_file.write_text(no_false_neg_data)
    no_false_neg_df = pd.read_csv(no_false_neg_file, sep="\t", comment="#")

    # When
    result_df = extract_false_negatives_from_mpileup_df(no_false_neg_df)

    # Then
    assert result_df.empty
    assert "No false negatives detected" in caplog.text


# Tests for _check_tn_pairs
def test_check_tn_pairs_valid_data(mpileup_df, tn_pairs_df):
    """
    Test that _check_tn_pairs passes when mpileup and tumour-normal pairs have matching samples.
    """
    # Given
    # This test should pass as all samples in the example tumour-normal pairs are present in the mpileup DataFrame

    # When and Then
    _check_tn_pairs(mpileup_df, tn_pairs_df)


def test_check_tn_pairs_missing_sample_in_mpileup(mpileup_df, tn_pairs_df):
    """
    Test that _check_tn_pairs raises an error when a sample is missing in the mpileup DataFrame.
    """
    # Given
    sample_to_remove = "TUMOUR_SAMPLE_001"
    mpileup_df_filtered = mpileup_df[
        mpileup_df["Tumor_Sample_Barcode"] != sample_to_remove
    ]

    # When and Then
    with pytest.raises(
        ValueError, match=f"Missing samples in mpileup file: {sample_to_remove}"
    ):
        _check_tn_pairs(mpileup_df_filtered, tn_pairs_df)


def test_check_tn_pairs_missing_sample_in_tn_pairs(mpileup_df, tn_pairs_df):
    """
    Test that _check_tn_pairs raises an error when a sample is missing in the tumour-normal pairs DataFrame.
    """
    # Given
    sample_to_remove = "TUMOUR_SAMPLE_001"
    tn_pairs_df_filtered = tn_pairs_df[tn_pairs_df["TUMOUR"] != sample_to_remove]

    # When and Then
    with pytest.raises(
        ValueError,
        match=f"Missing samples in tumour-normal pair file: NORMAL_SAMPLE_001,TUMOUR_SAMPLE_001",
    ):
        _check_tn_pairs(mpileup_df, tn_pairs_df_filtered)


# Tests for _extract_tn_pairs_from_file
def test_extract_tn_pairs_from_df_valid_data(tn_pairs_df):
    """
    Test that _extract_tn_pairs_from_file correctly extracts tumour-normal pairs from valid data.
    """
    # Given
    expected_result = {
        "TUMOUR_SAMPLE_001_NORMAL_SAMPLE_001": {
            "TUMOUR": "TUMOUR_SAMPLE_001",
            "NORMAL": "NORMAL_SAMPLE_001",
        },
        "TUMOUR_SAMPLE_002_NORMAL_SAMPLE_002": {
            "TUMOUR": "TUMOUR_SAMPLE_002",
            "NORMAL": "NORMAL_SAMPLE_002",
        },
        "TUMOUR_SAMPLE_003_NORMAL_SAMPLE_003": {
            "TUMOUR": "TUMOUR_SAMPLE_003",
            "NORMAL": "NORMAL_SAMPLE_003",
        },
    }

    # When
    result = _extract_tn_pairs_from_df(tn_pairs_df)

    # Then
    for key in expected_result:
        assert key in result
        assert result[key] == expected_result[key]


# # Tests for _count_tn_pairs
# def test_count_tn_pairs(mpileup_df, tn_pairs_df):
#     """
#     Test that _count_tn_pairs correctly counts the number of tumour-normal pairs in the DataFrame.
#     """
#     # Given
#     tn_pairs = _extract_tn_pairs_from_df(tn_pairs_df)
#     # Assume we have a variant that exists in all tumour-normal pairs
#     variant_rows_df = mpileup_df.copy()

#     # When
#     pair_count = _count_tn_pairs(variant_rows_df, tn_pairs)

#     # Then
#     assert pair_count == len(tn_pairs)


# def test_count_tn_pairs_no_pairs(mpileup_df, tn_pairs_df):
#     """
#     Test that _count_tn_pairs returns zero when no pairs are present in the DataFrame.
#     """
#     # Given
#     tn_pairs = _extract_tn_pairs_from_df(tn_pairs_df)
#     # Create a DataFrame with no matching sample IDs
#     variant_rows_df = mpileup_df[
#         mpileup_df["Tumor_Sample_Barcode"] == "Nonexistent_Sample"
#     ]

#     # When
#     pair_count = _count_tn_pairs(variant_rows_df, tn_pairs)

#     # Then
#     assert pair_count == 0


# # Tests for _count_alt_reads_in_normals


# def test_count_alt_reads_in_normals():
#     # Sample variant rows DataFrame
#     data = {
#         "Hugo_Symbol": ["TP53", "TP53", "TP53", "TP53", "TP53", "TP53"],
#         "Chromosome": ["chr17", "chr17", "chr17", "chr17", "chr17", "chr17"],
#         "Start_Position": [7579472, 7579472, 7579472, 7579472, 7579472, 7579472],
#         "Tumor_Sample_Barcode": [
#             "TUMOUR_SAMPLE_1",
#             "NORMAL_SAMPLE_1",
#             "TUMOUR_SAMPLE_2",
#             "NORMAL_SAMPLE_2",
#             "TUMOUR_SAMPLE_3",
#             "NORMAL_SAMPLE_3",
#         ],
#         "Alt_Count": [10, 5, 8, 2, 15, 4],
#         "Status": [
#             "FALSE_NEGATIVE",
#             "TRUE_NEGATIVE",
#             "FALSE_NEGATIVE",
#             "TRUE_NEGATIVE",
#             "FALSE_NEGATIVE",
#             "TRUE_NEGATIVE",
#         ],
#     }
#     variant_rows_df = pd.DataFrame(data)

#     # Sample tumor-normal pairs
#     tn_pairs = {
#         "PAIR_1": {"TUMOUR": "TUMOUR_SAMPLE_1", "NORMAL": "NORMAL_SAMPLE_1"},
#         "PAIR_2": {"TUMOUR": "TUMOUR_SAMPLE_2", "NORMAL": "NORMAL_SAMPLE_2"},
#         "PAIR_3": {"TUMOUR": "TUMOUR_SAMPLE_3", "NORMAL": "NORMAL_SAMPLE_3"},
#     }

#     # Set the minimum ALT reads threshold
#     min_alt_norm_reads = 3

#     # Expected count:
#     # NORMAL_SAMPLE_1 has Alt_Count = 5 (>3) --> counts
#     # NORMAL_SAMPLE_2 has Alt_Count = 2 (<=3) --> does not count
#     # NORMAL_SAMPLE_3 has Alt_Count = 4 (>3) --> counts
#     # Expected count = 2

#     # Call the function
#     count = _count_alt_reads_in_normals(variant_rows_df, tn_pairs, min_alt_norm_reads)

#     # Assert the expected count
#     assert count == 2, f"Expected count of 2, but got {count}"


# Tests for _count_germline_tn_pairs


def test_count_germline_tn_pairs():
    # Given
    variant_row_data = {
        "Tumor_Sample_Barcode": ["TUM1", "NORM1", "TUM2", "NORM2"],
        "Status": [
            "TRUE_NEGATIVE",
            "FALSE_NEGATIVE",
            "FALSE_NEGATIVE",
            "FALSE_NEGATIVE",
        ],
        "Alt_Count": [0, 10, 3, 12],
        "Alt_Perc": [0.0, 10.0, 3.0, 12.0],
    }
    variant_row_df = pd.DataFrame(variant_row_data)

    tn_pairs = {
        "PAIR1": {"TUMOUR": "TUM1", "NORMAL": "NORM1"},
        "PAIR2": {"TUMOUR": "TUM2", "NORMAL": "NORM2"},
    }

    min_vaf = 1.0
    min_alt_norm_reads = 8

    # When
    germline_pair_count = _count_germline_tn_pairs(
        variant_row_df, tn_pairs, min_vaf, min_alt_norm_reads
    )

    # Then
    assert (
        germline_pair_count == 2
    ), f"Expected 2 germline pairs, got {germline_pair_count}"


# Tests for _get_matched_normal


def test_get_matched_normal_found(tn_pairs_df):
    tn_pairs = _extract_tn_pairs_from_df(tn_pairs_df)

    tumor_sample = "TUMOUR_SAMPLE_001"
    expected_normal = "NORMAL_SAMPLE_001"
    assert _get_matched_normal(tumor_sample, tn_pairs) == expected_normal


def test_get_matched_normal_not_found(tn_pairs_df):
    tn_pairs = _extract_tn_pairs_from_df(tn_pairs_df)

    tumor_sample = "NotASample"  # This tumor sample does not exist in the pairs
    with pytest.raises(ValueError, match="Error when extracting matched normal"):
        _get_matched_normal(tumor_sample, tn_pairs)


def test_get_matched_normal_empty_dict():
    tumor_sample = "TumorA"
    tn_pairs = {}  # Empty dictionary
    with pytest.raises(ValueError, match="Error when extracting matched normal"):
        _get_matched_normal(tumor_sample, tn_pairs)


# Tests for _convert_chromosome_to_string
def test_convert_chromosome_to_string():
    # Test with integer input
    assert _convert_chromosome_to_string(1) == "1"
    assert _convert_chromosome_to_string(23) == "23"

    # Test with string input
    assert _convert_chromosome_to_string("X") == "X"
    assert _convert_chromosome_to_string("Y") == "Y"

    # Test with edge cases
    with pytest.raises(ValueError, match="Value for chromosome is empty."):
        _convert_chromosome_to_string("")


# Tests for _construct_variant_file_row
def test_construct_variant_file_row(tn_pairs_df):
    # Given
    variant_row = pd.Series(
        {
            "Tumor_Sample_Barcode": "TUMOUR_SAMPLE_001",
            "Hugo_Symbol": "TP53",
            "Chromosome": 17,
            "Start_Position": 100000,
            "End_Position": 200000,
            "Reference_Allele": "C",
            "Tumour_Seq_Allele2": "T",
        }
    )
    tn_pairs = {
        "TUMOUR_SAMPLE_001_tNORMAL_SAMPLE_001": {
            "TUMOUR": "TUMOUR_SAMPLE_001",
            "NORMAL": "NORMAL_SAMPLE_001",
        }
    }
    add_to_maf = True

    expected_row = (
        "TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001\tTP53\t17\t100000\t200000\tC\tT\tADD\n"
    )

    # When
    result_row = _construct_variant_file_row(variant_row, tn_pairs, add_to_maf)

    # Then
    assert result_row == expected_row


# Test with missing field
def test_construct_variant_file_row_missing_field(tn_pairs_df):
    # Given
    variant_row = pd.Series(
        {
            "Tumor_Sample_Barcode": "TUMOUR_SAMPLE_001",
            "Hugo_Symbol": "TP53",
            "Chromosome": 17,
            "Start_Position": 100000,
            "End_Position": 200000,
            "Reference_Allele": "C"
            #'Tumour_Seq_Allele2': 'T'
        }
    )
    tn_pairs = {
        "TUMOUR_SAMPLE_001_tNORMAL_SAMPLE_001": {
            "TUMOUR": "TUMOUR_SAMPLE_001",
            "NORMAL": "NORMAL_SAMPLE_001",
        }
    }
    add_to_maf = True

    # When and Then
    with pytest.raises(ValueError, match="Variant row is missing one or more fields"):
        _construct_variant_file_row(variant_row, tn_pairs, add_to_maf)


def test_write_variants_to_variant_file(tmp_path):
    # Given
    variant_file = tmp_path / "variants_output.tsv"

    # A single variant row with required fields
    variant_row = pd.Series(
        {
            "Tumor_Sample_Barcode": "TUMOUR_SAMPLE_001",
            "Hugo_Symbol": "TP53",
            "Chromosome": "17",
            "Start_Position": 7579472,
            "End_Position": 7579472,
            "Reference_Allele": "C",
            "Tumour_Seq_Allele2": "T",
        }
    )

    # Tumour-normal pairs dictionary, must include a pair for "TUMOUR_SAMPLE_001"
    tn_pairs = {
        "TUMOUR_SAMPLE_001_NORMAL_SAMPLE_001": {
            "TUMOUR": "TUMOUR_SAMPLE_001",
            "NORMAL": "NORMAL_SAMPLE_001",
        }
    }

    # When first writing with add_to_maf=True
    write_variants_to_variant_file(variant_row, tn_pairs, True, variant_file)

    # Then
    # Check that the file now exists and contains the header + the variant row
    assert variant_file.exists(), "Variant file should be created."
    contents = variant_file.read_text().strip().split("\n")
    assert len(contents) == 2, "Should have a header and one variant line."
    assert (
        contents[0]
        == "TUMOUR\tNORMAL\tHugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tAlternate_Allele\tAction"
    )
    expected_line = (
        "TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001\tTP53\t17\t7579472\t7579472\tC\tT\tADD"
    )
    assert contents[1] == expected_line, "Variant line should match expected."

    # When writing the same variant again
    write_variants_to_variant_file(variant_row, tn_pairs, True, variant_file)

    # Then
    # There should still be only one variant line (no duplicates)
    contents = variant_file.read_text().strip().split("\n")
    assert len(contents) == 2, "No duplicate variants should be appended."
    assert contents[1] == expected_line, "Duplicate line should not have been added."

    # When writing the same variant with add_to_maf=False (remove)
    write_variants_to_variant_file(variant_row, tn_pairs, False, variant_file)

    # Then
    # A remove action for the same variant should now be appended
    # since it differs by the 'Action' field.
    contents = variant_file.read_text().strip().split("\n")
    assert len(contents) == 3, "Should now have a remove action line appended."
    expected_remove_line = (
        "TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001\tTP53\t17\t7579472\t7579472\tC\tT\tREMOVE"
    )
    assert (
        contents[2] == expected_remove_line
    ), "The remove action line should match expected."


# Tests for process_true_positives


def test_process_true_positives_germline_classification(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    # Given:
    # Create a mock mpileup file with:
    # - One TRUE_POSITIVE variant (in TUMOUR_SAMPLE_001)
    # - The same variant present as FALSE_NEGATIVE in multiple other pairs
    # - Normals with ALT reads above threshold
    mpileup_data = """#Comment line
Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t10\t100\t10.0\tTRUE_POSITIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t0\t50\t0.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_002\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_002\t4\t100\t4.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_003\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_003\t4\t100\t4.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_004\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_004\t4\t100\t4.0\tFALSE_NEGATIVE
"""

    mpileup_file = tmp_path / "mpileup_test.tsv"
    mpileup_file.write_text(mpileup_data)

    # Create a tumour-normal pairs file that includes the samples:
    # We have T1-N1, T2-N2, T3-N3, T4-N4 pairs.
    # The TRUE_POSITIVE variant is in T1. The FALSE_NEGATIVE ones are in T2, T3, T4.
    # Normal samples have ALT reads >3 to qualify as germline.
    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_002\tNORMAL_SAMPLE_002
TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003
TUMOUR_SAMPLE_004\tNORMAL_SAMPLE_004
"""
    tn_pairs_file = tmp_path / "tn_pairs_test.tsv"
    tn_pairs_file.write_text(tn_pairs_data)

    # The output variant file
    variant_file = tmp_path / "variants_output.tsv"

    # Parameters:
    # Setting a low min_germline_tn_pairs to 3 means that if 3 or more pairs are flagged as FALSE_NEGATIVE,
    # we start considering germline classification. We have T2, T3, T4 as false negatives (3 pairs).
    # min_alt_norm_reads=3 means normals with >3 ALT reads are considered germline.
    # In this data, NORMAL_SAMPLE_002, NORMAL_SAMPLE_003, and NORMAL_SAMPLE_004 have 4 ALT reads each.
    min_germline_tn_pairs = 3
    min_alt_norm_reads = 3
    min_vaf = 2.0

    # When:
    process_true_positives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_germline_tn_pairs=min_germline_tn_pairs,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
    )

    # Then:
    # We expect that the TRUE_POSITIVE variant for TP53 has been reclassified as germline and thus should be marked as REMOVE.
    assert variant_file.exists()
    contents = variant_file.read_text().strip().split("\n")

    # Check the header and the REMOVE line
    assert len(contents) == 2, "There should be a header plus one variant line."
    assert contents[0].startswith(
        "TUMOUR\tNORMAL\tHugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tAlternate_Allele\tAction"
    )
    expected_remove_line = (
        "TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001\tTP53\t17\t7579472\t7579472\tC\tT\tREMOVE"
    )
    assert (
        contents[1] == expected_remove_line
    ), f"Expected remove line:\n{expected_remove_line}\nbut got:\n{contents[1]}"

    # Check logs for expected messages
    assert "Variant flagged as germline" in caplog.text


def test_process_true_positives_not_germline_due_to_insufficient_pairs(
    tmp_path, caplog
):
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    # Given:
    # TRUE_POSITIVE in TUMOUR_SAMPLE_001
    # FALSE_NEGATIVE in TUMOUR_SAMPLE_002 and NORMAL_SAMPLE_002
    mpileup_data = """# Comment
Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t10\t100\t10.0\tTRUE_POSITIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t0\t50\t0.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_002\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_002\t2\t100\t2.0\tFALSE_NEGATIVE
"""
    mpileup_file = tmp_path / "mpileup_insufficient_pairs.tsv"
    mpileup_file.write_text(mpileup_data)

    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_002\tNORMAL_SAMPLE_002
"""
    tn_pairs_file = tmp_path / "tn_pairs_insufficient_pairs.tsv"
    tn_pairs_file.write_text(tn_pairs_data)

    variant_file = tmp_path / "variants_output_insufficient_pairs.tsv"

    # Set thresholds so germline classification is not possible
    min_vaf = 2.0
    min_germline_tn_pairs = 3
    min_alt_norm_reads = 3

    # When
    process_true_positives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_germline_tn_pairs=min_germline_tn_pairs,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
    )

    # Then
    assert not variant_file.exists(), "No germline variants should be flagged."
    assert "likely somatic" in caplog.text


def test_process_true_positives_not_germline_due_to_norm_reads(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    # Given:
    # - One TRUE_POSITIVE in TUMOUR_SAMPLE_001
    # - FALSE_NEGATIVE in T2, T3, T4 and their NORMALs, meeting min_germline_tn_pairs,
    #   but the NORMAL samples do not meet the alt reads threshold (>3).
    # - We now include 'Alt_Perc' to reflect the new VAF filter logic.
    mpileup_data = """# Comment line
Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t10\t100\t10.0\tTRUE_POSITIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t0\t50\t0.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_002\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_002\t2\t100\t2.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_003\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_003\t2\t100\t2.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_004\t5\t100\t5.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_004\t2\t100\t2.0\tFALSE_NEGATIVE
"""
    mpileup_file = tmp_path / "mpileup_norm_reads_fail.tsv"
    mpileup_file.write_text(mpileup_data)

    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_002\tNORMAL_SAMPLE_002
TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003
TUMOUR_SAMPLE_004\tNORMAL_SAMPLE_004
"""
    tn_pairs_file = tmp_path / "tn_pairs_norm_reads_fail.tsv"
    tn_pairs_file.write_text(tn_pairs_data)

    variant_file = tmp_path / "variants_output_norm_reads_fail.tsv"

    min_vaf = 2.0
    min_germline_tn_pairs = 3
    min_alt_norm_reads = 3

    # When
    process_true_positives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_germline_tn_pairs=min_germline_tn_pairs,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
    )

    # Then
    assert not variant_file.exists(), "No germline variant should be output."


def test_process_true_positives_expected_mutations_in_output(
    mpileup_file, tn_pairs_file, tmp_path, caplog
):
    caplog.set_level(logging.DEBUG, logger=constants.LOGGER_NAME)

    # Define thresholds that we know from the fixture data will classify BRAF as germline.
    # The BRAF variant (TUMOUR_SAMPLE_D) is TRUE_POSITIVE, but there are multiple FALSE_NEGATIVE pairs
    # with normal samples having ALT_Perc >= min_vaf and Alt_Count >= min_alt_norm_reads,
    # thus meeting the germline reclassification criteria.
    min_vaf = 0.5
    min_germline_tn_pairs = 3
    min_alt_norm_reads = 3

    variant_file = tmp_path / "variants_output.tsv"

    # Run process_true_positives with the updated min_vaf filter
    process_true_positives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_germline_tn_pairs=min_germline_tn_pairs,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
    )

    # After processing, we expect the known germline variant to appear in the variant file as REMOVE.
    expected_variant_line = (
        "TUMOUR_SAMPLE_D\tNORMAL_SAMPLE_D\tBRAF\t7\t140453136\t140453136\tT\tA\tREMOVE"
    )

    # Read the variant file and check if the expected line is present
    assert variant_file.exists(), "Variant file should be created."
    contents = variant_file.read_text().strip().split("\n")
    # Header line is always first
    assert (
        contents[0]
        == "TUMOUR\tNORMAL\tHugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tAlternate_Allele\tAction"
    )
    assert (
        expected_variant_line in contents
    ), f"Expected germline variant line not found: {expected_variant_line}"

    # Verify log messages for germline classification
    assert (
        "Variant flagged as germline" in caplog.text
    ), "Log should indicate the variant was flagged as germline."


# Tests for process_false_negatives
def test_process_false_negatives_adds_variant_when_criteria_met(
    mpileup_file, tn_pairs_file, tmp_path, caplog
):
    caplog.set_level(logging.DEBUG, logger=constants.LOGGER_NAME)

    # Given thresholds that allow a known false negative variant to be added.
    min_vaf = 0.5
    min_alt_tum_reads = 5
    min_alt_norm_reads = 3

    variant_file = tmp_path / "variants_output.tsv"

    # Create an empty set of germline variants to simulate no pre-existing germline exclusions
    germline_variant_ids = set()

    # When
    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_alt_tum_reads=min_alt_tum_reads,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
        germline_variant_ids=germline_variant_ids,
    )

    # Then
    assert variant_file.exists(), "Variant file should be created."
    contents = variant_file.read_text().strip().split("\n")
    # Check the header
    assert (
        contents[0]
        == "TUMOUR\tNORMAL\tHugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tAlternate_Allele\tAction"
    )

    # Check that at least one expected variant line is present
    expected_line = (
        "TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001\tTP53\tchr17\t7579472\t7579472\tG\tA\tADD"
    )
    assert (
        expected_line in contents
    ), f"Expected variant line not found: {expected_line}"

    # Check logs for confirmation
    assert "Adding FN variant to MAF" in caplog.text


def test_process_false_negatives_no_add_when_criteria_not_met(
    mpileup_file, tn_pairs_file, tmp_path, caplog
):
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    # Set thresholds so that no variants meet the criteria:
    # 1. Extremely high tumour ALT reads (100000)
    # 2. Impossibly low normal ALT reads (<0)
    # 3. A large min_vaf that no variant in your mock data satisfies (e.g., 50%)
    min_vaf = 50.0
    min_alt_tum_reads = 100000
    min_alt_norm_reads = 0

    variant_file = tmp_path / "variants_output.tsv"
    germline_variant_ids = set()  # No pre-existing germline exclusions

    # When
    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_alt_tum_reads=min_alt_tum_reads,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
        germline_variant_ids=germline_variant_ids,
    )

    # Then
    if variant_file.exists():
        contents = variant_file.read_text().strip().split("\n")
        # If the file was created at all, it should only contain a header
        assert (
            len(contents) == 1
        ), "No variants should be added when criteria are not met."
    else:
        # File may not even be created if nothing is added
        pass

    # Check logs
    assert (
        "No false negative variants found. Nothing to add." in caplog.text
        or "No variants met the criteria" in caplog.text
    ), "Logs should indicate no variants were added."


def test_process_false_negatives_only_tumour_samples_added(
    mpileup_file, tn_pairs_file, tmp_path, caplog
):
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    # Choose thresholds that might tempt adding normal samples if not filtered out.
    min_vaf = 2.0
    min_alt_tum_reads = 1
    min_alt_norm_reads = 5
    variant_file = tmp_path / "variants_output.tsv"

    # Create an empty set of germline variants to simulate no pre-existing germline exclusions
    germline_variant_ids = set()

    # When
    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_alt_tum_reads=min_alt_tum_reads,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
        germline_variant_ids=germline_variant_ids,
    )

    # Then
    # Verify that all added variants (if any) belong to known tumour samples.
    if variant_file.exists():
        contents = variant_file.read_text().strip().split("\n")
        # First line is header
        for line in contents[1:]:
            fields = line.split("\t")
            tumour_sample = fields[0]
            # Check that this sample is listed as a TUMOUR in tn_pairs_file
            tn_pairs_df = tsv_to_df(tn_pairs_file)
            assert (
                tumour_sample in tn_pairs_df["TUMOUR"].values
            ), f"Sample {tumour_sample} is not a tumour sample."
    else:
        # If no variants added, test still passes since no normal samples were added
        pass


def test_prevent_germline_readdition(tmp_path, caplog):
    """
    Test that variants flagged as germline are not re-added as false-negative variants using mock data,
    now incorporating a VAF (Alt_Perc) requirement.
    """
    caplog.set_level(logging.DEBUG, logger=constants.LOGGER_NAME)

    # Step 1: Create mock mpileup data with an 'Alt_Perc' column for VAF filtering
    mpileup_data = """Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t10\t100\t10.0\tTRUE_POSITIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t0\t50\t0.0\tTRUE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_002\t5\t50\t10.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_002\t4\t50\t8.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_003\t20\t50\t40.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_003\t1\t50\t2.0\tFALSE_NEGATIVE
"""

    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_002\tNORMAL_SAMPLE_002
TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003
"""

    # Write mock data to temporary files
    mpileup_file = tmp_path / "mock_mpileup.tsv"
    tn_pairs_file = tmp_path / "mock_tn_pairs.tsv"
    variant_file = tmp_path / "mock_variant_output.tsv"
    mpileup_file.write_text(mpileup_data)
    tn_pairs_file.write_text(tn_pairs_data)

    # Step 2: Process TRUE_POSITIVE variants to flag as germline (REMOVE).
    min_vaf = 1.0  # Low VAF threshold to ensure easy germline detection
    min_germline_tn_pairs = (
        1  # Low threshold so just 1 T/N pair with enough ALT reads triggers germline
    )
    min_alt_norm_reads = 3  # Normals with ALT_Count >3 are flagged

    # Process true positives and get the germline variant IDs
    germline_variant_ids = process_true_positives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_germline_tn_pairs=min_germline_tn_pairs,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
    )

    logging.debug(
        f"Germline variant IDs after processing true positives: {germline_variant_ids}"
    )

    # Assert that the germline variant was flagged for removal
    assert variant_file.exists(), "Variant file should be created."
    with open(variant_file, "r") as vf:
        contents = vf.readlines()
    assert len(contents) > 1, "Variant file should have a REMOVE entry."
    assert "REMOVE" in contents[-1], "The last action should be REMOVE."

    # Step 3: Process FALSE_NEGATIVES and ensure germline variants are NOT re-added
    # We keep the same (or slightly relaxed) thresholds for addition, but the germline variant should be skipped.
    min_alt_tum_reads = 1
    min_alt_norm_reads = 3

    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,  # Include VAF threshold
        min_alt_tum_reads=min_alt_tum_reads,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
        germline_variant_ids=germline_variant_ids,
    )

    # Re-read the variant file after false-negative processing
    with open(variant_file, "r") as vf:
        updated_contents = vf.readlines()

    # Ensure no ADD actions for previously flagged germline variant
    assert all(
        "ADD" not in line for line in updated_contents if "TP53" in line
    ), "Variants flagged as germline should not be re-added to the variant file."

    # Check logs: "Skipping variant" typically indicates germline variants were not re-added
    assert (
        "Skipping variant" in caplog.text
    ), "Log should indicate that a germline variant was skipped during false-negative processing."


# Tests to check VAF filtering


def test_vaf_filtering_in_true_positives(tmp_path, caplog):
    """
    Test that variants with normal sample VAF below the threshold are excluded during true positives processing.
    """
    caplog.set_level("DEBUG", logger=constants.LOGGER_NAME)

    # Given:
    # We have one TRUE_POSITIVE variant in TUMOUR_SAMPLE_003 with normal at ~2% VAF
    mpileup_data = """Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t10\t100\t10.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t1\t100\t1.0\tFALSE_NEGATIVE

TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_003\t12\t100\t12.0\tTRUE_POSITIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_003\t2\t100\t2.0\tFALSE_NEGATIVE
"""

    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003
"""

    # Write mock data to files
    mpileup_file = tmp_path / "mock_mpileup_truepos_vaf.tsv"
    mpileup_file.write_text(mpileup_data)
    tn_pairs_file = tmp_path / "mock_tn_pairs_vaf.tsv"
    tn_pairs_file.write_text(tn_pairs_data)

    variant_file = tmp_path / "variant_output.tsv"

    # VAF filter parameters
    min_vaf = 2  # Normal must have Alt_Perc >= 2% to be considered germline
    min_germline_tn_pairs = 1  # Only one T/N pair needed to flag as germline
    min_alt_norm_reads = (
        1  # Normal samples must have >=1 ALT read for germline classification
    )

    # When
    process_true_positives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_germline_tn_pairs=min_germline_tn_pairs,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
    )

    # Then
    assert variant_file.exists(), "Variant file should be created."
    contents = variant_file.read_text().strip().split("\n")
    # Header line plus one REMOVE action for the variant with normal VAF >= 2%
    assert (
        len(contents) == 2
    ), f"Expected 2 lines in the file but found: {len(contents)}"

    expected_remove_line = (
        "TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003\tTP53\t17\t7579472\t7579472\tC\tT\tREMOVE"
    )
    assert (
        expected_remove_line in contents
    ), f"Expected line:\n{expected_remove_line}\nnot found in file."

    # Check log message ensures variants with normal VAF < threshold were skipped
    assert (
        "likely somatic" in caplog.text
    ), "Variants with normal VAF < threshold should be skipped."


def test_vaf_filtering_in_false_negatives(tmp_path, caplog):
    """
    Test that variants with VAF below the threshold are excluded during false negatives processing.
    Here, we set a high min_vaf (15%) and create mock data that meets that threshold for TUMOUR_SAMPLE_003.
    """
    caplog.set_level("INFO", logger=constants.LOGGER_NAME)

    # Given: Mock mpileup data with a TUMOUR_SAMPLE_003 FALSE_NEGATIVE variant at 20% VAF.
    # This ensures it passes the min_vaf=15 threshold and gets "added" to the variant file.
    mpileup_data = """Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t1\t100\t1.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t0\t100\t0.0\tTRUE_NEGATIVE

TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_003\t20\t100\t20.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_003\t0\t100\t0.0\tFALSE_NEGATIVE
"""
    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003
"""

    # Write mock data to temporary files
    mpileup_file = tmp_path / "mock_mpileup_false_neg_vaf.tsv"
    mpileup_file.write_text(mpileup_data)
    tn_pairs_file = tmp_path / "mock_tn_pairs_false_neg_vaf.tsv"
    tn_pairs_file.write_text(tn_pairs_data)

    # Output variant file
    variant_file = tmp_path / "variant_output.tsv"

    # No germline exclusions for this test
    germline_variant_ids = set()

    # Very high threshold for min_vaf=15. TUMOUR_SAMPLE_003 meets this with a 20% VAF, TUMOUR_SAMPLE_001 does not.
    min_vaf = 15
    min_alt_tum_reads = 5
    min_alt_norm_reads = 1

    # When
    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_alt_tum_reads=min_alt_tum_reads,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
        germline_variant_ids=germline_variant_ids,
    )

    # Then
    assert variant_file.exists(), "Variant file should be created."
    contents = variant_file.read_text().strip().split("\n")
    # Header line plus one ADD action
    assert len(contents) == 2, f"Expected 2 lines in the file but found {len(contents)}"

    expected_add_line = (
        "TUMOUR_SAMPLE_003\tNORMAL_SAMPLE_003\tTP53\t17\t7579472\t7579472\tC\tT\tADD"
    )
    assert (
        expected_add_line in contents
    ), f"Expected line:\n{expected_add_line}\nnot found in file."

    # Ensure VAF filtering worked
    assert (
        "Skipping variant" in caplog.text
    ), "Variants with VAF < threshold should be skipped."


def test_vaf_filter_excludes_all_below_threshold(tmp_path, caplog):
    """
    Test that no variants are included if all have VAF below the threshold.
    """
    caplog.set_level("INFO", logger=constants.LOGGER_NAME)

    # Given: Mock mpileup data where all variants have <5% VAF
    mpileup_data = """Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\tAlt_Count\tTot_Count\tAlt_Perc\tStatus
TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_001\t2\t100\t2.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_001\t1\t100\t1.0\tFALSE_NEGATIVE

TP53\t17\t7579472\t7579472\tC\tT\tTUMOUR_SAMPLE_002\t3\t100\t3.0\tFALSE_NEGATIVE
TP53\t17\t7579472\t7579472\tC\tT\tNORMAL_SAMPLE_002\t2\t100\t2.0\tFALSE_NEGATIVE
"""

    tn_pairs_data = """TUMOUR\tNORMAL
TUMOUR_SAMPLE_001\tNORMAL_SAMPLE_001
TUMOUR_SAMPLE_002\tNORMAL_SAMPLE_002
"""

    mpileup_file = tmp_path / "mock_mpileup_excludes_vaf.tsv"
    mpileup_file.write_text(mpileup_data)
    tn_pairs_file = tmp_path / "mock_tn_pairs_excludes_vaf.tsv"
    tn_pairs_file.write_text(tn_pairs_data)

    variant_file = tmp_path / "variant_output.tsv"
    germline_variant_ids = set()

    # All below 25% threshold
    min_vaf = 25
    min_alt_tum_reads = 5
    min_alt_norm_reads = 1

    # When
    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=min_vaf,
        min_alt_tum_reads=min_alt_tum_reads,
        min_alt_norm_reads=min_alt_norm_reads,
        variant_file=variant_file,
        germline_variant_ids=germline_variant_ids,
    )

    # Then
    if variant_file.exists():
        contents = variant_file.read_text().strip().split("\n")
        # If the file exists, it should contain only the header
        assert (
            len(contents) == 1
        ), "No variants should be added when VAF threshold is unmet."
    # File may not be created if nothing is added, which is also valid

    # Ensure logs reflect filtering
    assert (
        "No false negative variants found. Nothing to add." in caplog.text
        or "No variants met the criteria" in caplog.text
    ), "Logs should indicate no variants were added."


def test_ensure_variant_file_header_creates_header_only_file(tmp_path):
    # Given
    variant_file = tmp_path / "variants_output.tsv"

    # When
    ensure_variant_file_header(variant_file)

    # Then
    assert variant_file.read_text() == VARIANT_FILE_HEADER


def test_ensure_variant_file_header_leaves_existing_rows(tmp_path):
    # Given
    variant_file = tmp_path / "variants_output.tsv"
    existing = VARIANT_FILE_HEADER + "T1\tN1\tTP53\t17\t1\t1\tC\tT\tADD\n"
    variant_file.write_text(existing)

    # When
    ensure_variant_file_header(variant_file)

    # Then
    assert variant_file.read_text() == existing


def test_main_writes_header_only_file_when_no_variants(
    mpileup_file, tn_pairs_file, tmp_path
):
    # Given thresholds no variant in the mock data can meet
    variant_file = tmp_path / "variants_output.tsv"
    args = get_argparser(subparser=None).parse_args(
        [
            "--mpileup_file",
            str(mpileup_file),
            "--tn_pairs_file",
            str(tn_pairs_file),
            "--variant_file",
            str(variant_file),
            "--vaf",
            "100",
            "--alt_tumour_reads",
            "100000",
            "--alt_normal_reads",
            "0",
            "--germline_tn_pairs",
            "100000",
        ]
    )

    # When
    main(args)

    # Then
    assert variant_file.exists(), "Variant file should always be written."
    assert variant_file.read_text() == VARIANT_FILE_HEADER


# -----------------------------------------------------------------------------
#  OVERLAPPING SNV / DNP CANDIDATES (CAPN5 p.L113P)
# -----------------------------------------------------------------------------
# Hotspot list holds both forms of CAPN5 p.L113P: the SNV T>C at 77093734 and
# the DNP TG>CT at 77093734-77093735. Counts are from the schwannoma cohort,
# with DNP rows summarised by their limiting position.
CAPN5_MPILEUP_HEADER = (
    "Hugo_Symbol\tGene\tHGVSp_Short\tChromosome\tStart_Position\tEnd_Position\t"
    "Variant_Type\tReference_Allele\tTumour_Seq_Allele2\tTumor_Sample_Barcode\t"
    "Alt_Count\tTot_Count\tAlt_Perc\tVar_in_MAF\tStatus\n"
)
CAPN5_SNV = "CAPN5\tENSG00000149260\tp.L113P\tchr11\t77093734\t77093734\tSNP\tT\tC"
CAPN5_DNP = "CAPN5\tENSG00000149260\tp.L113P\tchr11\t77093734\t77093735\tDNP\tTG\tCT"

CAPN5_TN_PAIRS = """TUMOUR\tNORMAL
PD69523a\tPD69523b
PD70599a\tPD70599b
PD70606a\tPD70606b
PD70610a\tPD70610b
PD69879a\tPD69879b
"""


def _capn5_mpileup(pd70610a_snv_presence="OVERLAPS_MAF_CALL"):
    snv_status = (
        "OVERLAPS_MAF_CALL"
        if pd70610a_snv_presence == "OVERLAPS_MAF_CALL"
        else "FALSE_NEGATIVE"
    )
    rows = [
        # SNV T>C
        f"{CAPN5_SNV}\tPD69523a\t9\t118\t7.627119\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_SNV}\tPD69523b\t0\t109\t0\tABSENT_FROM_MAF\tTRUE_NEGATIVE",
        f"{CAPN5_SNV}\tPD70599a\t16\t113\t14.159292\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_SNV}\tPD70599b\t1\t108\t0.925926\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_SNV}\tPD70606a\t11\t62\t17.741935\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_SNV}\tPD70606b\t2\t33\t6.060606\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_SNV}\tPD70610a\t25\t94\t26.595745\t{pd70610a_snv_presence}\t{snv_status}",
        f"{CAPN5_SNV}\tPD70610b\t1\t97\t1.030928\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_SNV}\tPD69879a\t50\t115\t43.478261\tPRESENT_IN_MAF\tTRUE_POSITIVE",
        f"{CAPN5_SNV}\tPD69879b\t0\t95\t0\tABSENT_FROM_MAF\tTRUE_NEGATIVE",
        # DNP TG>CT
        f"{CAPN5_DNP}\tPD69523a\t0\t116\t0\tABSENT_FROM_MAF\tPART_MATCH",
        f"{CAPN5_DNP}\tPD69523b\t0\t109\t0\tABSENT_FROM_MAF\tTRUE_NEGATIVE",
        f"{CAPN5_DNP}\tPD70599a\t0\t112\t0\tABSENT_FROM_MAF\tPART_MATCH",
        f"{CAPN5_DNP}\tPD70599b\t0\t108\t0\tABSENT_FROM_MAF\tPART_MATCH",
        f"{CAPN5_DNP}\tPD70606a\t11\t62\t17.741935\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_DNP}\tPD70606b\t2\t33\t6.060606\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        f"{CAPN5_DNP}\tPD70610a\t25\t94\t26.595745\tPRESENT_IN_MAF\tTRUE_POSITIVE",
        f"{CAPN5_DNP}\tPD70610b\t1\t97\t1.030928\tABSENT_FROM_MAF\tFALSE_NEGATIVE",
        # SNV-only tumour with a single noise read at the DNP's second base:
        # no longer PART_MATCH, but 1 read is far below the rescue threshold.
        f"{CAPN5_DNP}\tPD69879a\t1\t113\t0.884956\tOVERLAPS_MAF_CALL\tOVERLAPS_MAF_CALL",
        f"{CAPN5_DNP}\tPD69879b\t0\t95\t0\tABSENT_FROM_MAF\tTRUE_NEGATIVE",
    ]
    return CAPN5_MPILEUP_HEADER + "\n".join(rows) + "\n"


def _run_capn5_false_negatives(tmp_path, mpileup_text):
    mpileup_file = tmp_path / "capn5_mpileup.tsv"
    mpileup_file.write_text(mpileup_text)
    tn_pairs_file = tmp_path / "capn5_tn_pairs.tsv"
    tn_pairs_file.write_text(CAPN5_TN_PAIRS)
    variant_file = tmp_path / "capn5_variants.tsv"
    process_false_negatives(
        mpileup_file=mpileup_file,
        tn_pairs_file=tn_pairs_file,
        min_vaf=1,
        min_alt_tum_reads=5,
        min_alt_norm_reads=3,
        variant_file=variant_file,
        germline_variant_ids=set(),
    )
    return variant_file.read_text().strip().split("\n")


CAPN5_EXPECTED_ADDS = {
    "PD69523a\tPD69523b\tCAPN5\tchr11\t77093734\t77093734\tT\tC\tADD",
    "PD70599a\tPD70599b\tCAPN5\tchr11\t77093734\t77093734\tT\tC\tADD",
    "PD70606a\tPD70606b\tCAPN5\tchr11\t77093734\t77093735\tTG\tCT\tADD",
}


def test_process_false_negatives_prefers_dnp_over_its_snv(tmp_path, caplog):
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    contents = _run_capn5_false_negatives(tmp_path, _capn5_mpileup())

    assert contents[0] == VARIANT_FILE_HEADER.strip()
    # PD70606a gets only the DNP; PD70610a (DNP already in the MAF) gets nothing.
    assert set(contents[1:]) == CAPN5_EXPECTED_ADDS
    assert len(contents) == 1 + len(CAPN5_EXPECTED_ADDS)
    assert (
        "Not adding CAPN5 chr11:77093734-77093734 T>C in tumour PD70606a: "
        "overlaps CAPN5 chr11:77093734-77093735 TG>CT, which is being added instead."
    ) in caplog.text


def test_process_false_negatives_skips_snv_overlapping_maf_call_legacy_input(
    tmp_path, caplog
):
    # An mpileup file from before OVERLAPS_MAF_CALL existed reports PD70610a's
    # SNV row as ABSENT_FROM_MAF / FALSE_NEGATIVE. The PRESENT_IN_MAF DNP row
    # for the same tumour still blocks the add.
    caplog.set_level(logging.INFO, logger=constants.LOGGER_NAME)

    contents = _run_capn5_false_negatives(
        tmp_path, _capn5_mpileup(pd70610a_snv_presence="ABSENT_FROM_MAF")
    )

    assert set(contents[1:]) == CAPN5_EXPECTED_ADDS
    assert (
        "Not adding CAPN5 chr11:77093734-77093734 T>C in tumour PD70610a: "
        "overlaps existing MAF call CAPN5 chr11:77093734-77093735 TG>CT."
    ) in caplog.text


def test_process_false_negatives_never_adds_part_match(tmp_path):
    contents = _run_capn5_false_negatives(tmp_path, _capn5_mpileup())
    part_match_dnp_adds = [
        line
        for line in contents
        if line.startswith(("PD69523a", "PD70599a")) and "\tTG\tCT\t" in line
    ]
    assert part_match_dnp_adds == []


def _candidate(tumour, start, end, ref, alt, alt_count, var_in_maf="ABSENT_FROM_MAF"):
    return pd.Series(
        {
            "Hugo_Symbol": "CAPN5",
            "Chromosome": "chr11",
            "Start_Position": start,
            "End_Position": end,
            "Reference_Allele": ref,
            "Tumour_Seq_Allele2": alt,
            "Tumor_Sample_Barcode": tumour,
            "Alt_Count": alt_count,
            "Var_in_MAF": var_in_maf,
        }
    )


def test_resolve_overlapping_candidates_ignores_germline_maf_call():
    # The DNP in the MAF is being removed as germline, so it must not block
    # the SNV rescue in that tumour.
    maf_dnp = _candidate("T1", 77093734, 77093735, "TG", "CT", 25, "PRESENT_IN_MAF")
    snv = _candidate("T1", 77093734, 77093734, "T", "C", 25)
    mpileup_df = pd.DataFrame([maf_dnp, snv])
    germline_ids = {"CAPN5|chr11|77093734|77093735|TG|CT"}

    kept = _resolve_overlapping_candidates([snv], mpileup_df, germline_ids)
    assert [row["Tumour_Seq_Allele2"] for row in kept] == ["C"]

    kept = _resolve_overlapping_candidates([snv], mpileup_df, set())
    assert kept == []


def test_resolve_overlapping_candidates_keeps_other_tumours_and_loci():
    snv_t1 = _candidate("T1", 77093734, 77093734, "T", "C", 9)
    snv_t2 = _candidate("T2", 77093734, 77093734, "T", "C", 16)
    # Adjacent, not overlapping, in T1.
    other_t1 = _candidate("T1", 77093736, 77093736, "A", "G", 7)
    mpileup_df = pd.DataFrame([snv_t1, snv_t2, other_t1])

    kept = _resolve_overlapping_candidates(
        [snv_t1, snv_t2, other_t1], mpileup_df, set()
    )
    assert len(kept) == 3


def test_resolve_overlapping_candidates_same_span_prefers_more_reads():
    weaker = _candidate("T1", 77093734, 77093734, "T", "A", 6)
    stronger = _candidate("T1", 77093734, 77093734, "T", "C", 20)
    mpileup_df = pd.DataFrame([weaker, stronger])

    kept = _resolve_overlapping_candidates([weaker, stronger], mpileup_df, set())
    assert [row["Tumour_Seq_Allele2"] for row in kept] == ["C"]
