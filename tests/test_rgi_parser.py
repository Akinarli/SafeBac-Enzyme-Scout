from safebac import constants as C
from safebac.safety.rgi_parser import parse_rgi, RGI_COLUMNS


def test_example_has_one_reportable_hit(examples_dir):
    df = parse_rgi(examples_dir / "example_rgi.txt")
    assert list(df.columns) == RGI_COLUMNS
    # example has one Strict hit (reportable) + one Loose (excluded) -> 1 reportable
    assert df.iloc[0]["num_amr_hits"] == 1
    assert df.iloc[0]["amr_warning_status"] == C.SAFETY_WARNING_MANUAL_REVIEW


def test_loose_only_no_major_warning(tmp_path):
    p = tmp_path / "rgi.txt"
    p.write_text("ORF_ID\tCut_Off\tBest_Hit_ARO\nx\tLoose\tsomeLoose\n")
    df = parse_rgi(p)
    assert df.iloc[0]["num_amr_hits"] == 0
    assert df.iloc[0]["amr_warning_status"] == C.SAFETY_NO_MAJOR_WARNING


def test_strict_hit_manual_review(tmp_path):
    p = tmp_path / "rgi.txt"
    p.write_text("ORF_ID\tCut_Off\tBest_Hit_ARO\nx\tStrict\tblaABC\n")
    df = parse_rgi(p)
    assert df.iloc[0]["num_amr_hits"] == 1
    assert df.iloc[0]["amr_warning_status"] == C.SAFETY_WARNING_MANUAL_REVIEW


def test_missing_is_not_evaluated():
    df = parse_rgi(None)
    assert df.iloc[0]["amr_warning_status"] == C.SAFETY_NOT_EVALUATED
