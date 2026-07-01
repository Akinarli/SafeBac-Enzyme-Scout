"""Canonical V1 category cases (spec section 17) tested as a pure function."""

import pandas as pd

from safebac import constants as C
from safebac.evidence_model import assign_candidate_categories, EVIDENCE_MODEL_COLUMNS


def _frames(rows):
    """rows: list of dicts with keys pid, cls, ev, sec, tm, sub."""
    candidate = pd.DataFrame(
        [{"protein_id": r["pid"], "enzyme_class": r["cls"],
          "candidate_evidence_status": r["ev"]} for r in rows]
    )
    signalp = pd.DataFrame(
        [{"protein_id": r["pid"], "signalp_status": r["sec"]} for r in rows]
    )
    tm = pd.DataFrame([{"protein_id": r["pid"], "tm_status": r["tm"]} for r in rows])
    substrate = pd.DataFrame(
        [{"protein_id": r["pid"], "enzyme_class": r["cls"],
          "substrate_match_status": r["sub"]} for r in rows]
    )
    return candidate, signalp, tm, substrate


def _category(row):
    c, s, t, sub = _frames([row])
    out = assign_candidate_categories(c, s, t, sub)
    assert list(out.columns) == EVIDENCE_MODEL_COLUMNS
    return out.iloc[0]["candidate_category"]


def test_extracellular_industrial_candidate_cazyme():
    cat = _category({
        "pid": "P1", "cls": "amylase", "ev": C.FAMILY_SUPPORTED,
        "sec": C.SECRETION_SUPPORTED, "tm": C.MEMBRANE_EXCLUSION_PASSED,
        "sub": C.SUBSTRATE_SUPPORTED,
    })
    assert cat == C.CAT_EXTRACELLULAR


def test_secretion_uncertain():
    cat = _category({
        "pid": "P2", "cls": "xylanase", "ev": C.FAMILY_SUPPORTED,
        "sec": C.SECRETION_NOT_SUPPORTED, "tm": C.MEMBRANE_EXCLUSION_PASSED,
        "sub": C.SUBSTRATE_SUPPORTED,
    })
    assert cat == C.CAT_SECRETION_UNCERTAIN


def test_membrane_warning_overrides():
    cat = _category({
        "pid": "P3", "cls": "pectinase", "ev": C.FAMILY_SUPPORTED,
        "sec": C.SECRETION_SUPPORTED, "tm": C.MEMBRANE_ASSOCIATED_WARNING,
        "sub": C.SUBSTRATE_SUPPORTED,
    })
    assert cat == C.CAT_MEMBRANE_WARNING


def test_extracellular_protease():
    cat = _category({
        "pid": "P4", "cls": "protease", "ev": C.FAMILY_SUPPORTED,
        "sec": C.SECRETION_SUPPORTED, "tm": C.MEMBRANE_EXCLUSION_PASSED,
        "sub": C.SUBSTRATE_SUPPORTED,
    })
    assert cat == C.CAT_EXTRACELLULAR


def test_not_candidate():
    cat = _category({
        "pid": "P5", "cls": "", "ev": C.NOT_SUPPORTED,
        "sec": C.SECRETION_NOT_SUPPORTED, "tm": C.MEMBRANE_EXCLUSION_PASSED,
        "sub": C.SUBSTRATE_NOT_EVALUATED,
    })
    assert cat == C.CAT_NOT_CANDIDATE


def test_conflicting_classes_manual_review():
    """Two supported, distinct enzyme classes on one protein -> manual_review."""
    rows = [
        {"pid": "PX", "cls": "amylase", "ev": C.FAMILY_SUPPORTED,
         "sec": C.SECRETION_SUPPORTED, "tm": C.MEMBRANE_EXCLUSION_PASSED, "sub": C.SUBSTRATE_SUPPORTED},
        {"pid": "PX", "cls": "protease", "ev": C.FAMILY_SUPPORTED,
         "sec": C.SECRETION_SUPPORTED, "tm": C.MEMBRANE_EXCLUSION_PASSED, "sub": C.SUBSTRATE_SUPPORTED},
    ]
    c, s, t, sub = _frames(rows)
    out = assign_candidate_categories(c, s, t, sub)
    assert out.iloc[0]["candidate_category"] == C.CAT_MANUAL_REVIEW


def test_missing_membrane_is_manual_review_not_extracellular():
    """Missing DeepTMHMM (not_evaluated) must NOT yield extracellular (missing != negative)."""
    cat = _category({
        "pid": "PM", "cls": "amylase", "ev": C.FAMILY_SUPPORTED,
        "sec": C.SECRETION_SUPPORTED, "tm": C.MEMBRANE_NOT_EVALUATED,
        "sub": C.SUBSTRATE_SUPPORTED,
    })
    assert cat == C.CAT_MANUAL_REVIEW
