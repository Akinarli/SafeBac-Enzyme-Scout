import pandas as pd

from safebac import constants as C
from safebac.protease_filter import (
    annotate_protease_relevance,
    load_protease_rules,
    PROTEASE_RELEVANCE_COLUMNS,
)


def _rules(data_dir):
    return load_protease_rules(data_dir / "protease_relevance_rules.csv")


def test_industrial_vs_housekeeping_by_clan(data_dir):
    merops = pd.DataFrame(
        [
            {"protein_id": "A", "merops_family": "S8", "subject_title": "subtilisin E"},
            {"protein_id": "B", "merops_family": "M4", "subject_title": "neutral protease"},
            {"protein_id": "C", "merops_family": "S11", "subject_title": "D-Ala-D-Ala carboxypeptidase"},
            {"protein_id": "D", "merops_family": "C40", "subject_title": "cell wall endopeptidase"},
        ]
    )
    out = annotate_protease_relevance(merops, _rules(data_dir))
    assert list(out.columns) == PROTEASE_RELEVANCE_COLUMNS
    rel = dict(zip(out["protein_id"], out["protease_relevance"]))
    assert rel["A"] == C.PROTEASE_INDUSTRIAL
    assert rel["B"] == C.PROTEASE_INDUSTRIAL
    assert rel["C"] == C.PROTEASE_HOUSEKEEPING
    assert rel["D"] == C.PROTEASE_HOUSEKEEPING


def test_keyword_fallback_for_unknown_clan(data_dir):
    merops = pd.DataFrame(
        [
            {"protein_id": "E", "merops_family": "X99", "subject_title": "penicillin-binding protein 5"},
            {"protein_id": "F", "merops_family": "X99", "subject_title": "extracellular serine protease"},
            {"protein_id": "G", "merops_family": "", "subject_title": "hypothetical peptidase"},
        ]
    )
    out = annotate_protease_relevance(merops, _rules(data_dir))
    rel = dict(zip(out["protein_id"], out["protease_relevance"]))
    assert rel["E"] == C.PROTEASE_HOUSEKEEPING       # keyword "penicillin-binding"
    assert rel["F"] == C.PROTEASE_INDUSTRIAL          # keyword "extracellular serine protease"
    assert rel["G"] == C.PROTEASE_OTHER               # no decisive signal


def test_empty_merops_returns_empty(data_dir):
    out = annotate_protease_relevance(pd.DataFrame(), _rules(data_dir))
    assert out.empty
    assert list(out.columns) == PROTEASE_RELEVANCE_COLUMNS
