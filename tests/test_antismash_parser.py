from safebac import constants as C
from safebac.safety.antismash_parser import parse_antismash, ANTISMASH_COLUMNS


def test_parses_region(examples_dir):
    df = parse_antismash(examples_dir / "example_antismash_summary.json")
    assert list(df.columns) == ANTISMASH_COLUMNS
    assert df.iloc[0]["num_bgc_regions"] == 1
    assert "nrps" in df.iloc[0]["cluster_types"]
    assert df.iloc[0]["bgc_warning_status"] == C.SAFETY_WARNING_MANUAL_REVIEW


def test_missing_is_not_evaluated():
    df = parse_antismash(None)
    assert df.iloc[0]["bgc_warning_status"] == C.SAFETY_NOT_EVALUATED
