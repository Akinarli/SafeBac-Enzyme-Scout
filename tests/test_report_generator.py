"""End-to-end pipeline + report content tests."""

from run_pipeline import run_pipeline
from safebac import constants as C

# Phrases that must never appear in a report (overclaiming / arbitrary scores).
_FORBIDDEN = [
    "this enzyme is active",
    "this strain is safe",
    "suitability score",
    "industrial enzyme score",
    "strain safety score",
]


def _run(examples_dir, tmp_path, **kw):
    return run_pipeline(
        fasta=str(examples_dir / "example_proteins.faa"),
        dbcan=str(examples_dir / "example_dbcan_overview.tsv"),
        merops=str(examples_dir / "example_merops_hits.tsv"),
        signalp=str(examples_dir / "example_signalp_prediction_results.txt"),
        deeptmhmm=str(examples_dir / "example_deeptmhmm_topologies.3line"),
        organism="Bacillus subtilis 168",
        output=str(tmp_path / "outputs"),
        **kw,
    )


def test_end_to_end_categories(examples_dir, tmp_path):
    res = _run(examples_dir, tmp_path, merops_thresholds=True)
    table = res["candidate_table"].set_index("protein_id")
    assert table.loc["P1", "candidate_category"] == C.CAT_EXTRACELLULAR
    assert table.loc["P2", "candidate_category"] == C.CAT_SECRETION_UNCERTAIN
    assert table.loc["P3", "candidate_category"] == C.CAT_MEMBRANE_WARNING
    assert table.loc["P4", "candidate_category"] == C.CAT_EXTRACELLULAR
    assert table.loc["P5", "candidate_category"] == C.CAT_NOT_CANDIDATE


def test_protease_manual_review_without_thresholds(examples_dir, tmp_path):
    res = _run(examples_dir, tmp_path, merops_thresholds=False)
    table = res["candidate_table"].set_index("protein_id")
    # Raw MEROPS hit must not become an extracellular candidate.
    assert table.loc["P4", "candidate_category"] == C.CAT_MANUAL_REVIEW


def test_report_files_written_and_contain_limitation(examples_dir, tmp_path):
    res = _run(examples_dir, tmp_path, merops_thresholds=True)
    paths = res["paths"]
    for p in paths.values():
        assert p.exists()
    md = paths["markdown"].read_text(encoding="utf-8")
    assert C.LIMITATION_TEXT in md
    low = md.lower()
    for phrase in _FORBIDDEN:
        assert phrase not in low, f"forbidden phrase in report: {phrase}"


def test_safety_layer_optional(examples_dir, tmp_path):
    res = _run(
        examples_dir, tmp_path, merops_thresholds=True,
        fastani=str(examples_dir / "example_fastani.tsv"),
        rgi=str(examples_dir / "example_rgi.txt"),
        vfdb=str(examples_dir / "example_vfdb_hits.tsv"),
        antismash=str(examples_dir / "example_antismash_summary.json"),
    )
    summary = res["safety_summary"]
    assert summary is not None
    assert summary["overall_gate"] in {
        C.SAFETY_NO_MAJOR_WARNING, C.SAFETY_WARNING_MANUAL_REVIEW,
        C.SAFETY_HOLD_MAJOR_FLAG, C.SAFETY_NOT_EVALUATED,
    }


def test_full_v2_per_protein_linkage(examples_dir, tmp_path):
    """End-to-end: annotation enables RGI (AMR) + antiSMASH (BGC) per-protein mapping."""
    res = _run(
        examples_dir, tmp_path, merops_thresholds=True,
        fastani=str(examples_dir / "example_fastani.tsv"),
        rgi=str(examples_dir / "example_rgi.txt"),
        vfdb=str(examples_dir / "example_vfdb_hits.tsv"),
        antismash=str(examples_dir / "example_antismash_summary.json"),
        annotation=str(examples_dir / "example_genome.gff"),
    )
    t = res["candidate_table"].set_index("protein_id")
    for col in ["vfdb_flag", "amr_flag", "bgc_flag", "per_protein_safety_flag", "candidate_safety_review"]:
        assert col in res["candidate_table"].columns
    # P1 is a VFDB-like hit; P4 maps to the Strict AMR ORF; P3 sits inside the BGC region.
    assert t.loc["P1", "vfdb_flag"] == C.PROT_SAFETY_VFDB_FLAG
    assert t.loc["P4", "amr_flag"] == C.PROT_SAFETY_AMR_FLAG
    assert t.loc["P3", "bgc_flag"] == C.PROT_SAFETY_BGC_FLAG
    # flagged candidates get a warning verdict; non-flagged candidates are reviewed too
    assert t.loc["P4", "per_protein_safety_flag"] == C.PROT_SAFETY_FLAGGED
    assert t.loc["P4", "candidate_safety_review"] == C.SAFETY_WARNING_MANUAL_REVIEW
