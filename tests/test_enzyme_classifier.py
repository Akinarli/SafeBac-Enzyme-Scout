from safebac import constants as C
from safebac.dbcan_parser import parse_dbcan_overview
from safebac.enzyme_classifier import classify_enzymes, load_enzyme_rules
from safebac.fasta_reader import read_fasta
from safebac.merops_parser import parse_merops_hits


def _classify(examples_dir, data_dir, merops_thresholds):
    proteins = read_fasta(examples_dir / "example_proteins.faa")
    dbcan = parse_dbcan_overview(examples_dir / "example_dbcan_overview.tsv")
    merops = parse_merops_hits(
        examples_dir / "example_merops_hits.tsv", thresholds_enabled=merops_thresholds
    )
    rules = load_enzyme_rules(data_dir / "enzyme_family_rules.csv")
    return classify_enzymes(proteins, dbcan, merops, rules)


def test_cazyme_classes(examples_dir, data_dir):
    df = _classify(examples_dir, data_dir, merops_thresholds=False)
    by_pid = {(r.protein_id, r.enzyme_class): r for r in df.itertuples()}
    assert by_pid[("P1", "amylase")].candidate_evidence_status == C.FAMILY_SUPPORTED
    assert by_pid[("P2", "xylanase")].candidate_evidence_status == C.FAMILY_SUPPORTED
    assert by_pid[("P3", "pectinase")].candidate_evidence_status == C.FAMILY_SUPPORTED


def test_no_evidence_is_not_supported(examples_dir, data_dir):
    df = _classify(examples_dir, data_dir, merops_thresholds=False)
    p5 = df[df["protein_id"] == "P5"].iloc[0]
    assert p5["candidate_evidence_status"] == C.NOT_SUPPORTED


def test_protease_supported_with_thresholds(examples_dir, data_dir):
    df = _classify(examples_dir, data_dir, merops_thresholds=True)
    p4 = df[(df["protein_id"] == "P4") & (df["enzyme_class"] == "protease")].iloc[0]
    assert p4["candidate_evidence_status"] == C.FAMILY_SUPPORTED


def test_protease_manual_review_without_thresholds(examples_dir, data_dir):
    df = _classify(examples_dir, data_dir, merops_thresholds=False)
    p4 = df[(df["protein_id"] == "P4") & (df["enzyme_class"] == "protease")].iloc[0]
    assert p4["candidate_evidence_status"] == C.MANUAL_REVIEW
