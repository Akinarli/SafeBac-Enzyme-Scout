"""SignalP-optional + conservative DeepTMHMM secretion fallback.

Key invariant tested: when SignalP IS provided the result is unchanged; the fallback only
activates when SignalP is absent, and it never marks anything ``secretion_supported``.
"""

import pandas as pd

import pandas as pd

from run_pipeline import run_pipeline
from safebac import constants as C
from safebac.deeptmhmm_parser import parse_deeptmhmm_topologies
from safebac.signalp_parser import (
    derive_secretion_from_deeptmhmm,
    flag_lipoproteins,
    is_likely_lipoprotein,
)


def test_lipobox_detection():
    # lipobox [LVI][ASTVI][GAS]C with Cys ~pos 15 -> lipoprotein
    lipo = "MKKKKKKKKKK" + "LAGC" + "SSSSSSSSSS"
    assert is_likely_lipoprotein(lipo)
    # no early Cys / no lipobox -> not a lipoprotein
    assert not is_likely_lipoprotein("MSEFKKLAGEWQDTRGKDAGAILSDFNMSAQGHKLTPEE")


def test_flag_lipoproteins_demotes_only_deeptmhmm_sp():
    sp = pd.DataFrame([
        {"protein_id": "L1", "signalp_prediction": "DeepTMHMM:SP", "signalp_status": C.SECRETION_SUPPORTED,
         "signal_peptide_type": "", "cleavage_site": "", "raw_line": ""},
        {"protein_id": "S1", "signalp_prediction": "SP", "signalp_status": C.SECRETION_SUPPORTED,
         "signal_peptide_type": "", "cleavage_site": "", "raw_line": ""},
    ])
    proteins = pd.DataFrame([
        {"protein_id": "L1", "sequence": "MKKKKKKKKKKLAGCSSSSSSSSSS"},   # lipobox
        {"protein_id": "S1", "sequence": "MKKKKKKKKKKLAGCSSSSSSSSSS"},   # same seq, but real SignalP SP
    ])
    out = flag_lipoproteins(sp, proteins).set_index("protein_id")
    # DeepTMHMM:SP lipoprotein -> demoted to uncertain
    assert out.loc["L1", "signalp_status"] == C.SIGNAL_PEPTIDE_PATHWAY_SPECIFIC
    # a real SignalP 'SP' row is never touched (invariant)
    assert out.loc["S1", "signalp_status"] == C.SECRETION_SUPPORTED


def test_derive_secretion_from_deeptmhmm(examples_dir):
    tm = parse_deeptmhmm_topologies(examples_dir / "example_deeptmhmm_topologies.3line")
    sp = derive_secretion_from_deeptmhmm(tm)
    status = dict(zip(sp["protein_id"], sp["signalp_status"]))
    pred = dict(zip(sp["protein_id"], sp["signalp_prediction"]))
    # P1/P4 are SP in the example -> secretion_supported, flagged as DeepTMHMM-derived
    assert status["P1"] == C.SECRETION_SUPPORTED
    assert pred["P1"] == "DeepTMHMM:SP"
    # GLOB proteins -> not supported
    assert status["P2"] == C.SECRETION_NOT_SUPPORTED


def _run(examples_dir, tmp_path, signalp):
    return run_pipeline(
        fasta=str(examples_dir / "example_proteins.faa"),
        dbcan=str(examples_dir / "example_dbcan_overview.tsv"),
        merops=str(examples_dir / "example_merops_hits.tsv"),
        signalp=signalp,
        deeptmhmm=str(examples_dir / "example_deeptmhmm_topologies.3line"),
        organism="demo", output=str(tmp_path / "out"), merops_thresholds=True,
    )


def test_invariant_signalp_provided_unchanged(examples_dir, tmp_path):
    """With SignalP provided, the fallback must NOT trigger; categories are the V1 result."""
    res = _run(examples_dir, tmp_path / "a", str(examples_dir / "example_signalp_prediction_results.txt"))
    assert res["secretion_source"] == "signalp"
    t = res["candidate_table"].set_index("protein_id")
    assert t.loc["P1", "candidate_category"] == C.CAT_EXTRACELLULAR
    assert t.loc["P4", "candidate_category"] == C.CAT_EXTRACELLULAR


def test_fallback_when_signalp_absent_uses_deeptmhmm_sp(examples_dir, tmp_path):
    """Without SignalP, secretion comes from DeepTMHMM SP so real candidates still surface."""
    res = _run(examples_dir, tmp_path / "b", None)
    assert res["secretion_source"] == "deeptmhmm_fallback"
    t = res["candidate_table"].set_index("protein_id")
    # P1 (amylase) is SP in DeepTMHMM + exclusion + starch -> extracellular via fallback.
    assert t.loc["P1", "candidate_category"] == C.CAT_EXTRACELLULAR
    # The secretion signal is transparently flagged as DeepTMHMM-derived.
    assert t.loc["P1", "signalp_prediction"] == "DeepTMHMM:SP"
