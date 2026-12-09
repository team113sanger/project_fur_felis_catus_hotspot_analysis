import pandas as pd
import pytest
from unittest.mock import patch, MagicMock

from fur_hotspot_mutations.extract_hotspot_mutations import (
    DEFAULT_MIN_SAMPLES,
    HOTSPOT_REQUIRED_COLUMNS,
    extract_hotspot_mutations,
    get_argparser,
    load_hotspot_variants,
    main,
)

# Sample mock data for testing
mock_maf_data = pd.DataFrame(
    {
        "Hugo_Symbol": ["TP53", "TP53", "TP53", "BRCA1", "BRCA1", "BRCA1", "EGFR"],
        "Chromosome": ["17", "17", "17", "17", "17", "17", "7"],
        "Start_Position": [
            7574000,
            7574000,
            7574000,
            43045629,
            43045629,
            43045629,
            55249071,
        ],
        "End_Position": [
            7574001,
            7574001,
            7574001,
            43045630,
            43045630,
            43045630,
            55249072,
        ],
        "Reference_Allele": ["C", "C", "C", "A", "A", "A", "G"],
        "Tumor_Seq_Allele2": ["T", "T", "T", "T", "T", "T", "A"],
        "Tumor_Sample_Barcode": [
            "Sample1",
            "Sample2",
            "Sample3",
            "Sample1",
            "Sample2",
            "Sample3",
            "Sample1",
        ],
    }
)

# Expected output (EGFR mutation is filtered out because it occurs in only one sample)
expected_output_data = pd.DataFrame(
    {
        "Hugo_Symbol": ["TP53", "TP53", "TP53", "BRCA1", "BRCA1", "BRCA1"],
        "Chromosome": ["17", "17", "17", "17", "17", "17"],
        "Start_Position": [7574000, 7574000, 7574000, 43045629, 43045629, 43045629],
        "End_Position": [7574001, 7574001, 7574001, 43045630, 43045630, 43045630],
        "Reference_Allele": ["C", "C", "C", "A", "A", "A"],
        "Tumor_Seq_Allele2": ["T", "T", "T", "T", "T", "T"],
        "Tumor_Sample_Barcode": [
            "Sample1",
            "Sample2",
            "Sample3",
            "Sample1",
            "Sample2",
            "Sample3",
        ],
    }
)


# Mock pd.read_csv and to_csv
@patch("pandas.read_csv")
@patch("pandas.DataFrame.to_csv")
def test_extract_hotspot_mutations(mock_to_csv, mock_read_csv):
    # Setup the mock for pd.read_csv
    mock_read_csv.return_value = mock_maf_data

    # Call the function
    output = extract_hotspot_mutations(
        "input_maf_file.maf", output_maf="output_maf_file.maf"
    )

    # Assert pd.read_csv was called correctly
    mock_read_csv.assert_called_once_with(
        "input_maf_file.maf", sep="\t", comment="#", low_memory=False
    )

    # Assert to_csv was called with correct arguments
    mock_to_csv.assert_called_once_with("output_maf_file.maf", sep="\t", index=False)

    # Verify the output DataFrame matches the expected result
    pd.testing.assert_frame_equal(output, expected_output_data)


def test_missing_required_columns():
    # Create mock data with missing columns
    mock_data = pd.DataFrame(
        {
            "Hugo_Symbol": ["TP53"],  # Missing other required columns
            "Chromosome": ["17"],
        }
    )

    with patch("pandas.read_csv", return_value=mock_data):
        with pytest.raises(
            ValueError,
            match="Required column 'Start_Position' not found in the MAF file.",
        ):
            extract_hotspot_mutations("input_maf_file.maf", "output_maf_file.maf")


def test_no_hotspot_mutations():
    # Create mock data where no mutation occurs in >2 samples
    mock_data = pd.DataFrame(
        {
            "Hugo_Symbol": ["TP53", "BRCA1"],
            "Chromosome": ["17", "17"],
            "Start_Position": [7574000, 43045629],
            "End_Position": [7574001, 43045630],
            "Reference_Allele": ["C", "A"],
            "Tumor_Seq_Allele2": ["T", "T"],
            "Tumor_Sample_Barcode": [
                "Sample1",
                "Sample1",
            ],  # Each mutation only in 1 sample
        }
    )

    with patch("pandas.read_csv", return_value=mock_data):
        output = extract_hotspot_mutations(
            "input_maf_file.maf", output_maf="output_maf_file.maf", save_to_file=False
        )

        # Output should be an empty DataFrame
        assert output.empty


def test_duplicate_sample_barcodes():
    # Create mock data with additional mutations
    mock_data = pd.DataFrame(
        {
            "Hugo_Symbol": ["TP53", "TP53", "TP53", "EGFR", "EGFR", "BRCA1", "BRCA1"],
            "Chromosome": ["17", "17", "17", "7", "7", "17", "17"],
            "Start_Position": [
                7574000,
                7574000,
                7574000,
                550000,
                550000,
                430000,
                430000,
            ],
            "End_Position": [7574001, 7574001, 7574001, 550001, 550001, 430001, 430001],
            "Reference_Allele": ["C", "C", "C", "A", "A", "G", "G"],
            "Tumor_Seq_Allele2": ["T", "T", "T", "G", "G", "A", "A"],
            "Tumor_Sample_Barcode": [
                "Sample1",
                "Sample1",
                "Sample2",  # TP53: meets criteria
                "Sample3",
                "Sample4",  # EGFR: meets criteria
                "Sample5",
                "Sample5",  # BRCA1: does NOT meet criteria
            ],
        }
    )

    with patch("pandas.read_csv", return_value=mock_data):
        output = extract_hotspot_mutations(
            "input_maf_file.maf", output_maf="output_maf_file.maf", save_to_file=False
        )

        # Check that the output is not empty
        assert not output.empty

        # Check the number of unique mutations that meet the criteria
        expected_hotspot_genes = ["TP53", "EGFR"]  # BRCA1 should not meet the criteria
        assert set(output["Hugo_Symbol"].unique()) == set(expected_hotspot_genes)

        # Ensure correct counts for individual genes
        tp53_samples = output[output["Hugo_Symbol"] == "TP53"]["Tumor_Sample_Barcode"]
        assert tp53_samples.nunique() == 2  # TP53 has 2 unique samples

        egfr_samples = output[output["Hugo_Symbol"] == "EGFR"]["Tumor_Sample_Barcode"]
        assert egfr_samples.nunique() == 2  # EGFR has 2 unique samples

        # Ensure BRCA1 does not appear in the output
        assert "BRCA1" not in output["Hugo_Symbol"].unique()

        # Ensure all rows in the output correspond to valid hotspots (deduplicated)
        assert len(output) == 4  # 2 for TP53 (deduplicated), 2 for EGFR


def test_min_samples_filtering():
    # Mock MAF data with varying sample counts
    mock_data = pd.DataFrame(
        {
            "Hugo_Symbol": ["TP53", "TP53", "TP53", "BRCA1", "BRCA1", "EGFR", "EGFR"],
            "Chromosome": ["17", "17", "17", "17", "17", "7", "7"],
            "Start_Position": [
                7574000,
                7574000,
                7574000,
                43045629,
                43045629,
                55249071,
                55249071,
            ],
            "End_Position": [
                7574001,
                7574001,
                7574001,
                43045630,
                43045630,
                55249072,
                55249072,
            ],
            "Reference_Allele": ["C", "C", "C", "A", "A", "G", "G"],
            "Tumor_Seq_Allele2": ["T", "T", "T", "T", "T", "A", "A"],
            "Tumor_Sample_Barcode": [
                "Sample1",
                "Sample2",
                "Sample3",  # TP53: 3 samples
                "Sample1",
                "Sample2",  # BRCA1: 2 samples
                "Sample1",
                "Sample2",  # EGFR: 2 samples
            ],
        }
    )

    with patch("pandas.read_csv", return_value=mock_data):
        # Test with min_samples=3 (only TP53 should be included)
        output_3 = extract_hotspot_mutations(
            "input_maf_file.maf", min_samples=3, save_to_file=False
        )
        assert set(output_3["Hugo_Symbol"].unique()) == {"TP53"}  # Only TP53 qualifies

        # Test with min_samples=2 (TP53, BRCA1, and EGFR should be included)
        output_2 = extract_hotspot_mutations(
            "input_maf_file.maf", min_samples=2, save_to_file=False
        )
        assert set(output_2["Hugo_Symbol"].unique()) == {"TP53", "BRCA1", "EGFR"}

        # Test with min_samples=4 (no mutations qualify)
        output_4 = extract_hotspot_mutations(
            "input_maf_file.maf", min_samples=4, save_to_file=False
        )
        assert output_4.empty  # No mutation meets the criteria


def test_save_to_file_false():
    # Mock MAF data
    mock_data = pd.DataFrame(
        {
            "Hugo_Symbol": ["TP53", "TP53", "BRCA1", "BRCA1", "EGFR"],
            "Chromosome": ["17", "17", "17", "17", "7"],
            "Start_Position": [7574000, 7574000, 43045629, 43045629, 55249071],
            "End_Position": [7574001, 7574001, 43045630, 43045630, 55249072],
            "Reference_Allele": ["C", "C", "A", "A", "G"],
            "Tumor_Seq_Allele2": ["T", "T", "T", "T", "A"],
            "Tumor_Sample_Barcode": [
                "Sample1",
                "Sample2",  # TP53: 2 samples
                "Sample1",
                "Sample2",  # BRCA1: 2 samples
                "Sample1",  # EGFR: 1 sample
            ],
        }
    )

    with patch("pandas.read_csv", return_value=mock_data):
        with patch("pandas.DataFrame.to_csv") as mock_to_csv:
            # Call the function with save_to_file=False
            output = extract_hotspot_mutations(
                "input_maf_file.maf", min_samples=2, save_to_file=False
            )

            # Assert that to_csv was NOT called
            mock_to_csv.assert_not_called()

            # Validate the output DataFrame
            expected_output = mock_data[
                mock_data["Hugo_Symbol"].isin(["TP53", "BRCA1"])
            ]
            pd.testing.assert_frame_equal(output, expected_output)


# --- Hotspot variant list (--hotspots) ---

# MAF with: TP53 in 3 samples, BRCA1 in 2 samples, EGFR in 1 sample, and a
# KRAS deletion in 1 sample.
mock_maf_for_hotspot_list = pd.DataFrame(
    {
        "Hugo_Symbol": ["TP53", "TP53", "TP53", "BRCA1", "BRCA1", "EGFR", "KRAS"],
        "Chromosome": [17, 17, 17, 17, 17, 7, 12],
        "Start_Position": [
            7574000,
            7574000,
            7574000,
            43045629,
            43045629,
            55249071,
            25398280,
        ],
        "End_Position": [
            7574001,
            7574001,
            7574001,
            43045630,
            43045630,
            55249072,
            25398282,
        ],
        "Reference_Allele": ["C", "C", "C", "A", "A", "G", "ACG"],
        "Tumor_Seq_Allele2": ["T", "T", "T", "T", "T", "A", "-"],
        "Tumor_Sample_Barcode": [
            "Sample1",
            "Sample2",
            "Sample3",
            "Sample1",
            "Sample2",
            "Sample1",
            "Sample4",
        ],
    }
)


def _write_tsv(path, text):
    path.write_text(text)
    return path


def test_load_hotspot_variants(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "# known hotspots\n"
        "Hugo_Symbol\tChromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "EGFR\t7\t55249071\tG\tA\n"
        "EGFR\t7\t55249071\tG\tA\n"  # duplicate
        "KRAS\t12\t25398280\tACG\t-\n",
    )

    hotspot_df = load_hotspot_variants(hotspot_file)

    # Extra columns (Hugo_Symbol) are dropped and duplicates removed
    assert list(hotspot_df.columns) == HOTSPOT_REQUIRED_COLUMNS
    assert len(hotspot_df) == 2
    assert hotspot_df["Start_Position"].dtype.kind == "i"
    assert hotspot_df["Chromosome"].tolist() == ["7", "12"]
    assert hotspot_df["Tumor_Seq_Allele2"].tolist() == ["A", "-"]


def test_load_hotspot_variants__keeps_end_position(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\t55249072\tG\tA\n",
    )

    hotspot_df = load_hotspot_variants(hotspot_file)

    assert "End_Position" in hotspot_df.columns
    assert hotspot_df["End_Position"].tolist() == [55249072]


def test_load_hotspot_variants__missing_column(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\n7\t55249071\tG\n",
    )

    with pytest.raises(ValueError, match="Tumor_Seq_Allele2"):
        load_hotspot_variants(hotspot_file)


def test_load_hotspot_variants__non_integer_position(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\tabc\tG\tA\n",
    )

    with pytest.raises(ValueError, match="must contain integers"):
        load_hotspot_variants(hotspot_file)


def test_load_hotspot_variants__empty_value(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\tG\t\n",
    )

    with pytest.raises(ValueError, match="empty values"):
        load_hotspot_variants(hotspot_file)


def test_load_hotspot_variants__no_variants(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n",
    )

    with pytest.raises(ValueError, match="contains no variants"):
        load_hotspot_variants(hotspot_file)


def test_extract_hotspot_mutations__hotspot_list_replaces_recurrence(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\tG\tA\n"  # EGFR: single sample, would fail recurrence
        "12\t25398280\tACG\t-\n",  # KRAS deletion: single sample
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=mock_maf_for_hotspot_list.copy()):
        output = extract_hotspot_mutations(
            "input_maf_file.maf",
            min_samples=2,
            save_to_file=False,
            hotspot_variants=hotspot_df,
        )

    # Only listed variants are returned; recurrent TP53/BRCA1 are not
    assert set(output["Hugo_Symbol"]) == {"EGFR", "KRAS"}
    assert len(output) == 2
    # Output columns are unchanged from the input MAF
    assert list(output.columns) == list(mock_maf_for_hotspot_list.columns)


def test_extract_hotspot_mutations__hotspot_list_returns_all_samples(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "17\t7574000\tC\tT\n",
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=mock_maf_for_hotspot_list.copy()):
        output = extract_hotspot_mutations(
            "input_maf_file.maf", save_to_file=False, hotspot_variants=hotspot_df
        )

    assert set(output["Hugo_Symbol"]) == {"TP53"}
    assert set(output["Tumor_Sample_Barcode"]) == {"Sample1", "Sample2", "Sample3"}


def test_extract_hotspot_mutations__hotspot_list_matches_alleles_exactly(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\tG\tC\n",  # EGFR position, but a different ALT allele
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=mock_maf_for_hotspot_list.copy()):
        output = extract_hotspot_mutations(
            "input_maf_file.maf", save_to_file=False, hotspot_variants=hotspot_df
        )

    assert output.empty


def test_extract_hotspot_mutations__hotspot_list_uses_end_position(tmp_path):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tEnd_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\t55249072\tG\tA\n"  # matches
        "12\t25398280\t25398299\tACG\t-\n",  # wrong End_Position
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=mock_maf_for_hotspot_list.copy()):
        output = extract_hotspot_mutations(
            "input_maf_file.maf", save_to_file=False, hotspot_variants=hotspot_df
        )

    assert set(output["Hugo_Symbol"]) == {"EGFR"}


def test_extract_hotspot_mutations__hotspot_list_matches_float_positions(tmp_path):
    # MAF positions can be read as floats (e.g. if a column has missing values)
    maf = mock_maf_for_hotspot_list.copy()
    maf["Start_Position"] = maf["Start_Position"].astype(float)
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\tG\tA\n",
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=maf):
        output = extract_hotspot_mutations(
            "input_maf_file.maf", save_to_file=False, hotspot_variants=hotspot_df
        )

    assert set(output["Hugo_Symbol"]) == {"EGFR"}


def test_extract_hotspot_mutations__hotspot_list_warns_missing(tmp_path, caplog):
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\tG\tA\n"
        "1\t1000\tC\tG\n",  # not in MAF
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=mock_maf_for_hotspot_list.copy()):
        with patch(
            "fur_hotspot_mutations.extract_hotspot_mutations.LOGGER.warning"
        ) as mock_warning:
            output = extract_hotspot_mutations(
                "input_maf_file.maf", save_to_file=False, hotspot_variants=hotspot_df
            )

    assert set(output["Hugo_Symbol"]) == {"EGFR"}
    mock_warning.assert_called_once()
    message = mock_warning.call_args[0][0]
    assert "1 of 2 hotspot variants were not found" in message
    assert "1:1000:C:G" in message


def test_main__hotspot_list(tmp_path):
    maf_file = tmp_path / "input.maf"
    mock_maf_for_hotspot_list.to_csv(maf_file, sep="\t", index=False)
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n"
        "7\t55249071\tG\tA\n",
    )
    output_maf = tmp_path / "output.maf"

    parser = get_argparser()
    args = parser.parse_args(
        [
            "-i",
            str(maf_file),
            "-m",
            "3",
            "-o",
            str(output_maf),
            "--hotspots",
            str(hotspot_file),
        ]
    )
    with patch(
        "fur_hotspot_mutations.extract_hotspot_mutations.is_maf_format",
        return_value=True,
    ):
        main(args)

    output = pd.read_csv(output_maf, sep="\t")
    # -m 3 is ignored: the single-sample EGFR variant is extracted, TP53 is not
    assert output["Hugo_Symbol"].tolist() == ["EGFR"]


def test_main__hotspot_file_not_found(tmp_path):
    parser = get_argparser()
    args = parser.parse_args(
        [
            "-i",
            str(tmp_path / "input.maf"),
            "-o",
            str(tmp_path / "output.maf"),
            "--hotspots",
            str(tmp_path / "missing.tsv"),
        ]
    )

    with pytest.raises(FileNotFoundError, match="Hotspot variant file not found"):
        main(args)


def test_main__default_min_samples(tmp_path):
    parser = get_argparser()
    args = parser.parse_args(["-i", "in.maf", "-o", "out.maf"])

    with patch(
        "fur_hotspot_mutations.extract_hotspot_mutations.is_maf_format",
        return_value=True,
    ), patch(
        "fur_hotspot_mutations.extract_hotspot_mutations.extract_hotspot_mutations"
    ) as mock_extract:
        main(args)

    assert mock_extract.call_args.kwargs["min_samples"] == DEFAULT_MIN_SAMPLES
    assert mock_extract.call_args.kwargs["hotspot_variants"] is None


def test_extract_hotspot_mutations__hotspot_list_warning_is_truncated(tmp_path):
    rows = "".join(f"1\t{1000 + i}\tC\tG\n" for i in range(25))  # none in MAF
    hotspot_file = _write_tsv(
        tmp_path / "hotspots.tsv",
        "Chromosome\tStart_Position\tReference_Allele\tTumor_Seq_Allele2\n" + rows,
    )
    hotspot_df = load_hotspot_variants(hotspot_file)

    with patch("pandas.read_csv", return_value=mock_maf_for_hotspot_list.copy()):
        with patch(
            "fur_hotspot_mutations.extract_hotspot_mutations.LOGGER"
        ) as mock_logger:
            output = extract_hotspot_mutations(
                "input_maf_file.maf", save_to_file=False, hotspot_variants=hotspot_df
            )

    assert output.empty
    warning = mock_logger.warning.call_args[0][0]
    assert "25 of 25 hotspot variants were not found" in warning
    assert "1:1009:C:G" in warning  # 10th variant is named
    assert "1:1010:C:G" not in warning  # 11th is not
    assert "--log-level DEBUG" in warning
    debug_messages = " ".join(c[0][0] for c in mock_logger.debug.call_args_list)
    assert "1:1024:C:G" in debug_messages  # full list at DEBUG
