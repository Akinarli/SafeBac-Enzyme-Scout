from safebac import constants as C
from safebac.merops_parser import parse_merops_hits, MEROPS_COLUMNS


def test_default_is_manual_review(examples_dir):
    df = parse_merops_hits(examples_dir / "example_merops_hits.tsv")
    assert list(df.columns) == MEROPS_COLUMNS
    row = df[df["protein_id"] == "P4"].iloc[0]
    assert row["merops_status"] == C.MEROPS_HIT_MANUAL_REVIEW
    assert row["merops_family"] == "S8"  # S08.034 normalised to S8


def test_thresholds_enabled_supports(examples_dir):
    df = parse_merops_hits(examples_dir / "example_merops_hits.tsv", thresholds_enabled=True)
    row = df[df["protein_id"] == "P4"].iloc[0]
    assert row["merops_status"] == C.FAMILY_SUPPORTED


def test_missing_file_returns_empty():
    df = parse_merops_hits(None)
    assert df.empty
    assert list(df.columns) == MEROPS_COLUMNS
