from safebac import constants as C
from safebac.dbcan_parser import parse_dbcan_overview, DBCAN_COLUMNS


def test_parses_overview(examples_dir):
    df = parse_dbcan_overview(examples_dir / "example_dbcan_overview.tsv")
    assert list(df.columns) == DBCAN_COLUMNS
    fams = dict(zip(df["protein_id"], df["cazyme_family"]))
    assert fams["P1"] == "GH13"
    assert fams["P2"] == "GH11"
    assert fams["P3"] == "GH28"
    # 3-tool consensus -> family_supported
    assert (df["threshold_status"] == C.FAMILY_SUPPORTED).all()


def test_missing_file_returns_empty():
    df = parse_dbcan_overview(None)
    assert df.empty
    assert list(df.columns) == DBCAN_COLUMNS


def test_captures_substrate_and_ec(tmp_path):
    p = tmp_path / "ov.tsv"
    p.write_text(
        "Gene ID\tEC#\tdbCAN_hmm\tdbCAN_sub\tDIAMOND\t#ofTools\tSubstrate\n"
        "X1\t3.2.1.1\tGH13\tGH13_e1\tGH13\t3\tstarch\n"
    )
    df = parse_dbcan_overview(p)
    row = df[df["protein_id"] == "X1"].iloc[0]
    assert row["predicted_substrate"] == "starch"
    assert row["ec_number"] == "3.2.1.1"


def test_low_consensus_is_manual_review(tmp_path):
    p = tmp_path / "ov.tsv"
    p.write_text("Gene ID\tEC#\tHMMER\tdbCAN_sub\tDIAMOND\t#ofTools\nX1\t-\tGH13\t-\t-\t1\n")
    df = parse_dbcan_overview(p, min_tool_consensus=2)
    assert df.iloc[0]["threshold_status"] == C.MANUAL_REVIEW
