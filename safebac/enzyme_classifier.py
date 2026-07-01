"""Enzyme classification.

Combines dbCAN (CAZyme) and MEROPS (protease) evidence with the curated family rule
table (``data/enzyme_family_rules.csv``) to assign an ``enzyme_class`` and a conservative
``candidate_evidence_status`` to each protein.

Family-level evidence is candidate-level evidence only; it does not prove substrate
specificity or activity. No numeric score is produced.
"""

from __future__ import annotations

import os
from typing import Optional

import pandas as pd

from . import constants as C
from .io_utils import expand

CLASSIFIER_COLUMNS = [
    "protein_id",
    "enzyme_class",
    "enzyme_family",
    "evidence_type",
    "evidence_level",
    "candidate_evidence_status",
    "predicted_substrate",
    "ec_number",
    "evidence_reason",
]

# Header description keywords used only for *weak* keyword fallback (never high-confidence).
_KEYWORD_CLASSES = {
    "amylase": "amylase",
    "protease": "protease",
    "peptidase": "protease",
    "subtilisin": "protease",
    "xylanase": "xylanase",
    "pectinase": "pectinase",
    "pectate": "pectinase",
    "polygalacturonase": "pectinase",
}


def load_enzyme_rules(filepath: str | os.PathLike) -> pd.DataFrame:
    """Load the enzyme family rule table (``family_id, family_type, enzyme_class, ...``)."""
    path = expand(filepath)
    if path is None or not path.exists():
        raise FileNotFoundError(f"enzyme rules file not found: {filepath}")
    df = pd.read_csv(path, dtype=str).fillna("")
    df["family_id"] = df["family_id"].str.strip()
    return df


def _rule_lookup(rules_df: pd.DataFrame) -> dict[str, dict]:
    out: dict[str, dict] = {}
    for _, r in rules_df.iterrows():
        out[r["family_id"].upper()] = {
            "enzyme_class": r["enzyme_class"].strip(),
            "base_evidence_level": (r.get("base_evidence_level") or C.MANUAL_REVIEW).strip(),
            "note": r.get("note", "").strip(),
            "family_type": r.get("family_type", "").strip(),
        }
    return out


def _resolve_cazyme(threshold_status: str, base_level: str) -> str:
    """Combine dbCAN threshold status with the rule's base evidence level (conservative)."""
    if base_level == C.MANUAL_REVIEW:
        return C.MANUAL_REVIEW
    if threshold_status == C.FAMILY_SUPPORTED:
        return C.FAMILY_SUPPORTED
    if threshold_status in {C.NOT_AVAILABLE, C.MANUAL_REVIEW}:
        return C.MANUAL_REVIEW
    return C.MANUAL_REVIEW


def classify_enzymes(
    protein_df: pd.DataFrame,
    dbcan_df: pd.DataFrame,
    merops_df: pd.DataFrame,
    rules_df: pd.DataFrame,
) -> pd.DataFrame:
    """Assign enzyme class + conservative evidence status per protein.

    Returns one row per (protein, detected enzyme class). Proteins with no supported
    family/MEROPS evidence still appear once with ``not_supported`` (so that downstream
    "not_candidate" is explicit, not an absence). A header-keyword-only match is recorded
    as ``weak_keyword_only`` and never as supported.
    """
    rules = _rule_lookup(rules_df)
    rows: list[dict] = []
    classified_ids: set[str] = set()

    # --- dbCAN / CAZyme evidence -------------------------------------------------
    if dbcan_df is not None and not dbcan_df.empty:
        for _, r in dbcan_df.iterrows():
            fam = str(r["cazyme_family"]).upper()
            rule = rules.get(fam)
            if rule is None or not rule["enzyme_class"]:
                continue  # family not in scope -> ignored (not negative evidence)
            status = _resolve_cazyme(str(r["threshold_status"]), rule["base_evidence_level"])
            pid = str(r["protein_id"]).strip()
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": rule["enzyme_class"],
                    "enzyme_family": fam,
                    "evidence_type": "cazyme",
                    "evidence_level": str(r["threshold_status"]),
                    "candidate_evidence_status": status,
                    "predicted_substrate": str(r.get("predicted_substrate", "") or ""),
                    "ec_number": str(r.get("ec_number", "") or ""),
                    "evidence_reason": f"dbCAN {fam} ({rule['note'] or 'CAZyme family evidence'})",
                }
            )
            classified_ids.add(pid)

    # --- MEROPS / protease evidence ----------------------------------------------
    if merops_df is not None and not merops_df.empty:
        for _, r in merops_df.iterrows():
            fam = str(r.get("merops_family", "")).upper()
            merops_status = str(r.get("merops_status", C.MEROPS_HIT_MANUAL_REVIEW))
            if merops_status == C.FAMILY_SUPPORTED:
                status = C.FAMILY_SUPPORTED
            else:
                status = C.MANUAL_REVIEW  # raw hit -> manual review (never auto-protease)
            pid = str(r["protein_id"]).strip()
            reason = f"MEROPS hit {r.get('merops_subject_id', '')}".strip()
            if fam:
                reason += f" (clan/family {fam})"
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": "protease",
                    "enzyme_family": fam or "MEROPS",
                    "evidence_type": "merops",
                    "evidence_level": merops_status,
                    "candidate_evidence_status": status,
                    "predicted_substrate": "",
                    "ec_number": "",
                    "evidence_reason": reason,
                }
            )
            classified_ids.add(pid)

    # --- Proteins with no family/MEROPS evidence ---------------------------------
    for _, r in protein_df.iterrows():
        pid = str(r["protein_id"]).strip()
        if pid in classified_ids:
            continue
        description = str(r.get("description", "")).lower()
        kw_class = next((cls for kw, cls in _KEYWORD_CLASSES.items() if kw in description), None)
        if kw_class:
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": kw_class,
                    "enzyme_family": "",
                    "evidence_type": "keyword",
                    "evidence_level": C.WEAK_KEYWORD_ONLY,
                    "candidate_evidence_status": C.WEAK_KEYWORD_ONLY,
                    "predicted_substrate": "",
                    "ec_number": "",
                    "evidence_reason": "header keyword only; no family/MEROPS evidence",
                }
            )
        else:
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": "",
                    "enzyme_family": "",
                    "evidence_type": "none",
                    "evidence_level": C.NOT_SUPPORTED,
                    "candidate_evidence_status": C.NOT_SUPPORTED,
                    "predicted_substrate": "",
                    "ec_number": "",
                    "evidence_reason": "no supported enzyme-family evidence in analyzed layers",
                }
            )

    return pd.DataFrame(rows, columns=CLASSIFIER_COLUMNS)
