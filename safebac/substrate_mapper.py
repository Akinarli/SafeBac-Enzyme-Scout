"""Substrate / agro-food side-stream mapping.

A rule-based set relation between enzyme class and side-stream (no compatibility score).
Statuses follow :data:`safebac.constants` substrate constants.
"""

from __future__ import annotations

import os

import pandas as pd

from . import constants as C
from .io_utils import expand

SUBSTRATE_COLUMNS = [
    "protein_id",
    "enzyme_class",
    "matched_side_stream",
    "substrate_match_status",
    "substrate_match_reason",
]


def load_substrate_rules(filepath: str | os.PathLike) -> pd.DataFrame:
    """Load the substrate rule table (``enzyme_class, matched_side_stream, status, ...``)."""
    path = expand(filepath)
    if path is None or not path.exists():
        raise FileNotFoundError(f"substrate rules file not found: {filepath}")
    return pd.read_csv(path, dtype=str).fillna("")


def map_substrates(candidate_df: pd.DataFrame, substrate_rules_df: pd.DataFrame) -> pd.DataFrame:
    """Map each classified protein's enzyme class to its agro-food side-stream."""
    lut = {
        str(r["enzyme_class"]).strip(): {
            "side_stream": str(r["matched_side_stream"]).strip(),
            "status": str(r.get("substrate_match_status", C.SUBSTRATE_SUPPORTED)).strip(),
            "note": str(r.get("note", "")).strip(),
        }
        for _, r in substrate_rules_df.iterrows()
    }

    rows: list[dict] = []
    for _, r in candidate_df.iterrows():
        enzyme_class = str(r.get("enzyme_class", "")).strip()
        pid = str(r["protein_id"]).strip()
        rule = lut.get(enzyme_class)
        if not enzyme_class:
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": "",
                    "matched_side_stream": "",
                    "substrate_match_status": C.SUBSTRATE_NOT_EVALUATED,
                    "substrate_match_reason": "no enzyme class assigned",
                }
            )
        elif rule is None:
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": enzyme_class,
                    "matched_side_stream": "",
                    "substrate_match_status": C.SUBSTRATE_MANUAL_REVIEW,
                    "substrate_match_reason": f"no side-stream rule for class '{enzyme_class}'",
                }
            )
        else:
            rows.append(
                {
                    "protein_id": pid,
                    "enzyme_class": enzyme_class,
                    "matched_side_stream": rule["side_stream"],
                    "substrate_match_status": rule["status"] or C.SUBSTRATE_SUPPORTED,
                    "substrate_match_reason": rule["note"]
                    or f"{enzyme_class} maps to {rule['side_stream']}",
                }
            )

    return pd.DataFrame(rows, columns=SUBSTRATE_COLUMNS)
