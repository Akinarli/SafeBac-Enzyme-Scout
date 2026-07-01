"""V1 candidate category assignment.

This is the heart of the pipeline: a *pure, deterministic* function mapping per-protein
evidence flags to one of the five V1 categories, applying the conservative priority

    membrane_associated_warning
    > manual_review
    > enzyme_candidate_but_secretion_uncertain
    > extracellular_industrial_candidate
    > not_candidate

There is no numeric score anywhere. "Missing critical data" (e.g. DeepTMHMM not run)
routes to ``manual_review`` rather than to an optimistic category, encoding the rule that
missing evidence is not negative — and certainly not positive — evidence.
"""

from __future__ import annotations

from typing import Optional

import pandas as pd

from . import constants as C

EVIDENCE_MODEL_COLUMNS = [
    "protein_id",
    "enzyme_class",
    "candidate_category",
    "category_reason",
    "manual_review_flags",
]

_SECRETION_UNCERTAIN_STATES = {
    C.SECRETION_NOT_SUPPORTED,
    C.SECRETION_NOT_EVALUATED,
    C.SIGNAL_PEPTIDE_PATHWAY_SPECIFIC,
}


def _best_category(applicable: dict[str, str]) -> str:
    """Pick the highest-priority (lowest number) applicable category."""
    return min(applicable, key=lambda c: C.CATEGORY_PRIORITY[c])


def assign_candidate_categories(
    candidate_df: pd.DataFrame,
    signalp_df: pd.DataFrame,
    tm_df: pd.DataFrame,
    substrate_df: pd.DataFrame,
) -> pd.DataFrame:
    """Assign a V1 candidate category to every protein.

    Each input is keyed on ``protein_id``. ``candidate_df`` may have multiple rows per
    protein (one per detected enzyme class); the others are looked up per protein.
    """
    signalp_status = dict(zip(signalp_df.get("protein_id", []), signalp_df.get("signalp_status", []))) if not signalp_df.empty else {}
    tm_status = dict(zip(tm_df.get("protein_id", []), tm_df.get("tm_status", []))) if not tm_df.empty else {}

    substrate_status: dict[tuple[str, str], str] = {}
    if substrate_df is not None and not substrate_df.empty:
        for _, r in substrate_df.iterrows():
            substrate_status[(str(r["protein_id"]), str(r["enzyme_class"]))] = str(
                r["substrate_match_status"]
            )

    rows: list[dict] = []
    for pid, grp in candidate_df.groupby("protein_id", sort=False):
        pid = str(pid)
        flags: list[str] = []

        supported_classes = sorted(
            {
                str(r["enzyme_class"])
                for _, r in grp.iterrows()
                if r["candidate_evidence_status"] == C.FAMILY_SUPPORTED and str(r["enzyme_class"])
            }
        )
        manual_classes = {
            str(r["enzyme_class"])
            for _, r in grp.iterrows()
            if r["candidate_evidence_status"] == C.MANUAL_REVIEW and str(r["enzyme_class"])
        }
        keyword_classes = {
            str(r["enzyme_class"])
            for _, r in grp.iterrows()
            if r["candidate_evidence_status"] == C.WEAK_KEYWORD_ONLY and str(r["enzyme_class"])
        }

        has_supported = len(supported_classes) > 0
        has_any_evidence = has_supported or bool(manual_classes) or bool(keyword_classes)

        # Primary class: the single supported class, else first manual/keyword class.
        if len(supported_classes) == 1:
            primary_class = supported_classes[0]
        elif supported_classes:
            primary_class = supported_classes[0]
        elif manual_classes:
            primary_class = sorted(manual_classes)[0]
        elif keyword_classes:
            primary_class = sorted(keyword_classes)[0]
        else:
            primary_class = ""

        sec = signalp_status.get(pid, C.SECRETION_NOT_EVALUATED)
        mem = tm_status.get(pid, C.MEMBRANE_NOT_EVALUATED)
        sub = substrate_status.get((pid, primary_class), C.SUBSTRATE_NOT_EVALUATED)

        applicable: dict[str, str] = {}

        # --- not_candidate ---------------------------------------------------
        if not has_any_evidence:
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": "",
                    "candidate_category": C.CAT_NOT_CANDIDATE,
                    "category_reason": "no supported enzyme-family evidence in analyzed layers",
                    "manual_review_flags": "",
                }
            )
            continue

        # --- membrane_associated_warning (priority 1) ------------------------
        if has_any_evidence and mem == C.MEMBRANE_ASSOCIATED_WARNING:
            applicable[C.CAT_MEMBRANE_WARNING] = "enzyme evidence present with multi-pass TM topology"
            flags.append("multi-pass transmembrane topology detected")

        # --- manual_review triggers (priority 2) -----------------------------
        if len(supported_classes) > 1:
            flags.append(f"multiple incompatible enzyme classes: {supported_classes}")
            applicable[C.CAT_MANUAL_REVIEW] = "conflicting enzyme-class assignments"
        if not has_supported and manual_classes:
            flags.append("only manual-review-level enzyme evidence")
            applicable[C.CAT_MANUAL_REVIEW] = "enzyme evidence at manual-review level"
        if not has_supported and keyword_classes:
            flags.append("header-keyword-only enzyme evidence")
            applicable[C.CAT_MANUAL_REVIEW] = "keyword-only enzyme evidence"
        if sec == C.MANUAL_REVIEW:
            flags.append("uncertain SignalP prediction")
            applicable[C.CAT_MANUAL_REVIEW] = "uncertain secretion prediction"
        if sub == C.SUBSTRATE_MANUAL_REVIEW:
            flags.append("substrate match requires manual review")
            applicable[C.CAT_MANUAL_REVIEW] = "substrate match manual review"
        if has_supported and sec == C.SECRETION_SUPPORTED and mem == C.MEMBRANE_NOT_EVALUATED:
            flags.append("membrane topology not evaluated; cannot confirm exclusion")
            applicable[C.CAT_MANUAL_REVIEW] = "missing membrane-exclusion evidence"

        # --- enzyme_candidate_but_secretion_uncertain (priority 3) -----------
        if has_supported and sec in _SECRETION_UNCERTAIN_STATES:
            applicable[C.CAT_SECRETION_UNCERTAIN] = (
                f"enzyme-family evidence supported but secretion {sec}"
            )

        # --- extracellular_industrial_candidate (priority 4) -----------------
        if (
            has_supported
            and sec == C.SECRETION_SUPPORTED
            and mem == C.MEMBRANE_EXCLUSION_PASSED
            and sub in {C.SUBSTRATE_SUPPORTED, C.SUBSTRATE_CONDITIONAL}
        ):
            applicable[C.CAT_EXTRACELLULAR] = (
                "enzyme-family + secretion + membrane-exclusion + substrate match supported"
            )

        if not applicable:
            applicable[C.CAT_MANUAL_REVIEW] = "evidence present but no category criteria met"
            flags.append("uncategorised evidence combination")

        category = _best_category(applicable)
        rows.append(
            {
                "protein_id": pid,
                "enzyme_class": primary_class,
                "candidate_category": category,
                "category_reason": applicable[category],
                "manual_review_flags": "; ".join(flags),
            }
        )

    return pd.DataFrame(rows, columns=EVIDENCE_MODEL_COLUMNS)
