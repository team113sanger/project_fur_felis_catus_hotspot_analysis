from fur_hotspot_mutations.check_mpileup_samples_from_maf import format_alt_percentage


def test_format_alt_percentage_keeps_sub_percent_precision():
    assert format_alt_percentage(0.994999) == "0.994999"
    assert format_alt_percentage(7.972665148063781) == "7.972665"


def test_format_alt_percentage_zero_and_trailing_zero_handling():
    assert format_alt_percentage(0) == "0"
    assert format_alt_percentage(2.5) == "2.5"
    assert format_alt_percentage(2.0) == "2"
