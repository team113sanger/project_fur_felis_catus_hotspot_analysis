from fur_hotspot_mutations.check_mpileup_samples_from_maf import format_alt_percentage


def test_format_alt_percentage_keeps_sub_percent_precision():
    assert format_alt_percentage(0.994999) == "0.994999"
    assert format_alt_percentage(7.972665148063781) == "7.972665"


def test_format_alt_percentage_zero_and_trailing_zero_handling():
    assert format_alt_percentage(0) == "0"
    assert format_alt_percentage(2.5) == "2.5"
    assert format_alt_percentage(2.0) == "2"


# --- MNP summary and overlapping MAF calls (CAPN5 p.L113P, chr11:77093734) ---

import pytest

from fur_hotspot_mutations.check_mpileup_samples_from_maf import (
    ABSENT_FROM_MAF,
    OVERLAPS_MAF_CALL,
    PRESENT_IN_MAF,
    calculate_status,
    check_presence_in_maf,
    process_sample_variant,
    summarise_mnp_positions,
)

SNV_KEY = "chr11:77093734:77093734:T:C"
DNP_KEY = "chr11:77093734:77093735:TG:CT"


@pytest.fixture
def capn5_aggregated_variants():
    # PD69876a carries the SNV in the MAF, PD70610a carries the DNP.
    return {
        SNV_KEY: {"samples": ["PD69876a"], "variant_type": "SNP"},
        DNP_KEY: {"samples": ["PD70610a"], "variant_type": "DNP"},
        "chr22:23834151:23834151:C:T": {
            "samples": ["PD70606a"],
            "variant_type": "SNP",
        },
    }


def test_summarise_mnp_positions_uses_limiting_position():
    # SNV-only tumour (PD69879a): 50 ALT reads at base 1, none at base 2.
    # The mean gave 25; the limiting position gives 0.
    assert summarise_mnp_positions([115, 113], [50, 0], [43.48, 0.0]) == (0, 113, 0.0)

    # A single noise read at base 2 no longer turns 50 reads into an apparent
    # 25.5-read DNP.
    assert summarise_mnp_positions([115, 113], [50, 1], [43.48, 0.88]) == (
        1,
        113,
        0.88,
    )

    # True DNP (PD70610a): both bases supported, report the weaker one.
    assert summarise_mnp_positions([94, 93], [25, 26], [26.6, 27.96]) == (
        25,
        94,
        26.6,
    )


def test_summarise_mnp_positions_empty():
    assert summarise_mnp_positions([], [], []) == (0, 0, 0)


def test_check_presence_in_maf_flags_overlapping_call(capn5_aggregated_variants):
    # Exact call in the MAF.
    assert (
        check_presence_in_maf(SNV_KEY, "PD69876a", capn5_aggregated_variants)
        == PRESENT_IN_MAF
    )
    # PD70610a has the DNP, not the SNV: the SNV row overlaps a MAF call.
    assert (
        check_presence_in_maf(SNV_KEY, "PD70610a", capn5_aggregated_variants)
        == OVERLAPS_MAF_CALL
    )
    # And the other way round: an SNV call overlaps the DNP row.
    assert (
        check_presence_in_maf(DNP_KEY, "PD69876a", capn5_aggregated_variants)
        == OVERLAPS_MAF_CALL
    )
    # PD70606a's only call is on another chromosome.
    assert (
        check_presence_in_maf(SNV_KEY, "PD70606a", capn5_aggregated_variants)
        == ABSENT_FROM_MAF
    )


def test_check_presence_in_maf_adjacent_is_not_overlap():
    aggregated = {
        "chr1:100:100:A:G": {"samples": [], "variant_type": "SNP"},
        "chr1:101:102:CC:TT": {"samples": ["S1"], "variant_type": "DNP"},
    }
    assert check_presence_in_maf("chr1:100:100:A:G", "S1", aggregated) == (
        ABSENT_FROM_MAF
    )


@pytest.mark.parametrize(
    "presence, alt_perc, expected",
    [
        (OVERLAPS_MAF_CALL, 26.6, OVERLAPS_MAF_CALL),
        (OVERLAPS_MAF_CALL, 0, "TRUE_NEGATIVE"),
        (ABSENT_FROM_MAF, 26.6, "FALSE_NEGATIVE"),
        (ABSENT_FROM_MAF, 0, "TRUE_NEGATIVE"),
        (PRESENT_IN_MAF, 20.2, "TRUE_POSITIVE"),
        (PRESENT_IN_MAF, 0, "FALSE_POSITIVE"),
    ],
)
def test_calculate_status_without_mnp(presence, alt_perc, expected):
    assert calculate_status(presence, alt_perc, 1, []) == expected


def test_calculate_status_part_match_wins():
    assert calculate_status(ABSENT_FROM_MAF, 21.7, 1, ["C", "T"]) == "PART_MATCH"


def _mpileup_line(position, ref_base, sample_columns):
    """Builds a samtools mpileup line: chrom, pos, ref, then cov/bases/quals per sample."""
    fields = ["chr11", str(position), ref_base]
    for coverage, bases in sample_columns:
        fields.extend([str(coverage), bases, "I" * len(bases)])
    return "\t".join(fields)


def test_process_sample_variant_dnp_for_snv_only_tumour(capn5_aggregated_variants):
    # PD69879a: 50 C at 77093734, no T at 77093735 -> PART_MATCH with 0 reads,
    # not 25 reads as before.
    mpileup = [
        _mpileup_line(77093734, "T", [(115, "C" * 50 + "." * 65)]),
        _mpileup_line(77093735, "G", [(113, "." * 113)]),
    ]
    alt_count, coverage, alt_perc, presence, status = process_sample_variant(
        DNP_KEY,
        capn5_aggregated_variants,
        mpileup,
        "PD69879a",
        ["PD69879a"],
        ["C", "T"],
        "DNP",
    )
    assert (alt_count, coverage, alt_perc) == (0, 113, 0)
    assert presence == ABSENT_FROM_MAF
    assert status == "PART_MATCH"


def test_process_sample_variant_dnp_with_noise_read(capn5_aggregated_variants):
    # Same tumour with one noise T at base 2: no longer PART_MATCH, but the
    # count is 1 (too few to rescue), not 25.5.
    mpileup = [
        _mpileup_line(77093734, "T", [(115, "C" * 50 + "." * 65)]),
        _mpileup_line(77093735, "G", [(113, "T" + "." * 112)]),
    ]
    alt_count, coverage, _, _, status = process_sample_variant(
        DNP_KEY,
        capn5_aggregated_variants,
        mpileup,
        "PD69879a",
        ["PD69879a"],
        ["C", "T"],
        "DNP",
    )
    assert (alt_count, coverage) == (1, 113)
    assert status == "FALSE_NEGATIVE"


def test_process_sample_variant_snv_row_for_dnp_tumour(capn5_aggregated_variants):
    # PD70610a has the DNP in the MAF; its SNV row is OVERLAPS_MAF_CALL, not
    # FALSE_NEGATIVE.
    mpileup = [_mpileup_line(77093734, "T", [(94, "C" * 25 + "." * 69)])]
    alt_count, coverage, _, presence, status = process_sample_variant(
        SNV_KEY,
        capn5_aggregated_variants,
        mpileup,
        "PD70610a",
        ["PD70610a"],
        [],
        "SNP",
    )
    assert (alt_count, coverage) == (25, 94)
    assert presence == OVERLAPS_MAF_CALL
    assert status == OVERLAPS_MAF_CALL
