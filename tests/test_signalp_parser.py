from safebac import constants as C
from safebac.signalp_parser import parse_signalp_results, SIGNALP_COLUMNS


def test_parses_predictions(examples_dir):
    df = parse_signalp_results(examples_dir / "example_signalp_prediction_results.txt")
    assert list(df.columns) == SIGNALP_COLUMNS
    status = dict(zip(df["protein_id"], df["signalp_status"]))
    assert status["P1"] == C.SECRETION_SUPPORTED
    assert status["P2"] == C.SECRETION_NOT_SUPPORTED
    assert status["P4"] == C.SECRETION_SUPPORTED
    cs = dict(zip(df["protein_id"], df["cleavage_site"]))
    assert cs["P1"] == "27-28"


def test_pathway_specific():
    import tempfile, os
    content = "# h\nX\tLIPO\t0.1\t0.2\nY\tTAT\t0.1\t0.2\n"
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as fh:
        fh.write(content)
        path = fh.name
    try:
        df = parse_signalp_results(path)
        st = dict(zip(df["protein_id"], df["signalp_status"]))
        assert st["X"] == C.SIGNAL_PEPTIDE_PATHWAY_SPECIFIC
        assert st["Y"] == C.SIGNAL_PEPTIDE_PATHWAY_SPECIFIC
    finally:
        os.unlink(path)


def test_missing_file_returns_empty():
    df = parse_signalp_results(None)
    assert df.empty
