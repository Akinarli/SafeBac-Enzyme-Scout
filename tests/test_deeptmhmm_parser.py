from safebac import constants as C
from safebac.deeptmhmm_parser import parse_deeptmhmm_topologies, DEEPTMHMM_COLUMNS


def test_parses_topologies(examples_dir):
    df = parse_deeptmhmm_topologies(examples_dir / "example_deeptmhmm_topologies.3line")
    assert list(df.columns) == DEEPTMHMM_COLUMNS
    status = dict(zip(df["protein_id"], df["tm_status"]))
    ntm = dict(zip(df["protein_id"], df["number_of_tm_regions"]))
    # P3 is multi-pass (2 membrane runs) -> warning
    assert status["P3"] == C.MEMBRANE_ASSOCIATED_WARNING
    assert ntm["P3"] >= C.MULTIPASS_TM_THRESHOLD
    # P1 / P2 have no TM regions -> exclusion passed
    assert status["P1"] == C.MEMBRANE_EXCLUSION_PASSED
    assert ntm["P1"] == 0
    # DeepTMHMM protein-type label captured from the header
    dtype = dict(zip(df["protein_id"], df["deeptmhmm_type"]))
    assert dtype["P1"] == "SP"
    assert dtype["P2"] == "GLOB"


def test_missing_file_returns_empty():
    df = parse_deeptmhmm_topologies(None)
    assert df.empty
    assert list(df.columns) == DEEPTMHMM_COLUMNS
