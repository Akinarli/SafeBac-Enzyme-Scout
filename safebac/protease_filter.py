"""Protease relevance sub-classification (V2 refinement).

Many MEROPS hits in a Bacillus proteome are genuine peptidases but are cell-wall /
housekeeping enzymes (carboxypeptidases, penicillin-binding proteins, autolysins,
transpeptidases) rather than classical secreted *industrial* proteases. This module
labels each protease candidate as:

    industrial_protease_candidate      (e.g. S8 subtilisin, M4 neutral metalloprotease)
    housekeeping_peptidase_manual_review   (cell-wall / PBP / autolysin families)
    other_peptidase_manual_review      (peptidase evidence but ambiguous role)

Primary signal is the MEROPS clan (config table); the MEROPS subject title provides a
keyword fallback. This is candidate-level triage to help a human prioritise — it is NOT a
claim of industrial suitability or activity.
"""

from __future__ import annotations

import os

import pandas as pd

from . import constants as C
from .io_utils import expand

PROTEASE_RELEVANCE_COLUMNS = ["protein_id", "protease_relevance", "protease_relevance_reason"]

# Keyword fallback (used only when the MEROPS clan is not in the rule table).
_HOUSEKEEPING_KEYWORDS = (
    "carboxypeptidase",
    "penicillin-binding",
    "penicilin binding",
    "penicillin binding",
    "autolysin",
    "cell wall",
    "cell-wall",
    "transpeptidase",
    "muropeptidase",
    "murein",
    "peptidoglycan",
    "sporulation",
    "signal peptidase",
    "d-alanyl-d-alanine",
    "d-ala-d-ala",
)
_INDUSTRIAL_KEYWORDS = (
    "subtilisin",
    "neutral protease",
    "neutral metalloprotease",
    "alkaline protease",
    "bacillopeptidase",
    "metalloprotease",
    "metalloproteinase",
    "glutamyl-endopeptidase",
    "glutamyl endopeptidase",
    "extracellular serine protease",
    "serine alkaline protease",
)


def load_protease_rules(filepath: str | os.PathLike) -> pd.DataFrame:
    """Load the protease relevance rule table (``merops_clan, relevance, note``)."""
    path = expand(filepath)
    if path is None or not path.exists():
        raise FileNotFoundError(f"protease relevance rules not found: {filepath}")
    df = pd.read_csv(path, dtype=str).fillna("")
    df["merops_clan"] = df["merops_clan"].str.strip().str.upper()
    return df


def _keyword_relevance(title: str) -> tuple[str, str] | None:
    low = title.lower()
    for kw in _HOUSEKEEPING_KEYWORDS:
        if kw in low:
            return C.PROTEASE_HOUSEKEEPING, f"subject title keyword '{kw}'"
    for kw in _INDUSTRIAL_KEYWORDS:
        if kw in low:
            return C.PROTEASE_INDUSTRIAL, f"subject title keyword '{kw}'"
    return None


def annotate_protease_relevance(
    merops_df: pd.DataFrame,
    rules_df: pd.DataFrame,
) -> pd.DataFrame:
    """Return per-protein protease relevance labels derived from MEROPS evidence.

    Only proteins present in ``merops_df`` (i.e. with a MEROPS hit) are returned. Clan
    lookup wins; otherwise a subject-title keyword fallback is used; otherwise the protein
    is ``other_peptidase_manual_review``.
    """
    if merops_df is None or merops_df.empty:
        return pd.DataFrame(columns=PROTEASE_RELEVANCE_COLUMNS)

    clan_to_relevance = {
        r["merops_clan"]: (r["relevance"], r.get("note", ""))
        for _, r in rules_df.iterrows()
    }

    rows: list[dict] = []
    for _, r in merops_df.iterrows():
        pid = str(r["protein_id"]).strip()
        clan = str(r.get("merops_family", "")).strip().upper()
        title = str(r.get("subject_title", ""))

        if clan in clan_to_relevance:
            relevance, note = clan_to_relevance[clan]
            reason = f"MEROPS clan {clan}: {note}" if note else f"MEROPS clan {clan}"
        else:
            kw = _keyword_relevance(title)
            if kw is not None:
                relevance, reason = kw
                reason = f"clan {clan or 'NA'} not in rules; {reason}"
            else:
                relevance = C.PROTEASE_OTHER
                reason = f"clan {clan or 'NA'} not in rules and no decisive keyword"

        rows.append(
            {
                "protein_id": pid,
                "protease_relevance": relevance,
                "protease_relevance_reason": reason,
            }
        )

    return pd.DataFrame(rows, columns=PROTEASE_RELEVANCE_COLUMNS)
