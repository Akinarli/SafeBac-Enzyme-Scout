from safebac import constants as C
from safebac.safety.vfdb_parser import parse_vfdb, VFDB_COLUMNS


def test_example_has_hit(examples_dir):
    df = parse_vfdb(examples_dir / "example_vfdb_hits.tsv")
    assert list(df.columns) == VFDB_COLUMNS
    assert df.iloc[0]["num_vfdb_hits"] == 1
    assert df.iloc[0]["vfdb_warning_status"] == C.SAFETY_WARNING_MANUAL_REVIEW


def test_empty_hits_no_major_warning(tmp_path):
    p = tmp_path / "vfdb.tsv"
    p.write_text("qseqid\tsseqid\tpident\tlength\tevalue\tbitscore\tstitle\n")
    df = parse_vfdb(p)
    assert df.iloc[0]["num_vfdb_hits"] == 0
    assert df.iloc[0]["vfdb_warning_status"] == C.SAFETY_NO_MAJOR_WARNING


def test_hits_manual_review(tmp_path):
    p = tmp_path / "vfdb.tsv"
    p.write_text("qseqid\tsseqid\tpident\tlength\tevalue\tbitscore\tstitle\n"
                 "q1\tVFG001\t90.0\t200\t1e-50\t300\tsome toxin (VFDB)\n")
    df = parse_vfdb(p)
    assert df.iloc[0]["num_vfdb_hits"] == 1
    assert df.iloc[0]["vfdb_warning_status"] == C.SAFETY_WARNING_MANUAL_REVIEW


def test_missing_is_not_evaluated():
    df = parse_vfdb(None)
    assert df.iloc[0]["vfdb_warning_status"] == C.SAFETY_NOT_EVALUATED
