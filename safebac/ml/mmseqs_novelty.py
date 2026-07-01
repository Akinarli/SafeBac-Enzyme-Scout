"""MMseqs2 sequence-similarity / novelty layer (V3).

Classifies candidate proteins by how close they are to *known characterized enzymes*
(reference nodes — e.g. the curated benchmark positives) using an MMseqs2 clustering of
candidates + references together (spec section 11.5):

    known_like                      -> shares a cluster with a reference characterized enzyme
    divergent_but_family_supported  -> not clustered with a reference, but has family evidence
    unknown_manual_review           -> neither

No novelty *score* is produced (spec rule: no novelty score unless calibrated). This is a
discrete, explainable category. The clustering itself is run by
``scripts/run_mmseqs_novelty.py`` (MMseqs2 lives in the ``dbcan`` conda env); this module
consumes the resulting ``cluster.tsv`` (``representative<TAB>member``).
"""

from __future__ import annotations

import os
from typing import Iterable, Optional

import pandas as pd

from .. import constants as C
from ..io_utils import expand

NOVELTY_COLUMNS = ["protein_id", "novelty_category", "novelty_reason"]


def load_cluster_tsv(filepath: str | os.PathLike) -> dict[str, str]:
    """Parse an MMseqs ``cluster.tsv`` (representative<TAB>member) -> {member: representative}."""
    path = expand(filepath)
    if path is None or not path.exists():
        raise FileNotFoundError(f"cluster TSV not found: {filepath}")
    member_to_rep: dict[str, str] = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            rep, member = parts[0].strip().split()[0], parts[1].strip().split()[0]
            member_to_rep[member] = rep
    return member_to_rep


def classify_novelty(
    cluster_tsv: str | os.PathLike,
    reference_ids: Iterable[str],
    candidate_ids: Iterable[str],
    family_supported_ids: Optional[Iterable[str]] = None,
) -> pd.DataFrame:
    """Assign a novelty category to each candidate from an MMseqs clustering.

    Parameters
    ----------
    cluster_tsv: MMseqs ``cluster.tsv`` covering candidates + reference enzymes.
    reference_ids: protein ids of known characterized enzymes (reference nodes).
    candidate_ids: protein ids to classify.
    family_supported_ids: candidates with supported enzyme-family evidence (used to
        distinguish ``divergent_but_family_supported`` from ``unknown_manual_review``).
    """
    member_to_rep = load_cluster_tsv(cluster_tsv)
    refs = {str(r) for r in reference_ids}
    fam = {str(f) for f in (family_supported_ids or [])}

    # Cluster representatives that contain at least one reference protein.
    ref_reps = {member_to_rep[r] for r in refs if r in member_to_rep}

    rows: list[dict] = []
    for pid in (str(c) for c in candidate_ids):
        rep = member_to_rep.get(pid)
        if rep is not None and rep in ref_reps and pid not in refs:
            cat = C.NOVELTY_KNOWN_LIKE
            reason = f"clusters with a reference characterized enzyme (cluster {rep})"
        elif pid in refs:
            cat = C.NOVELTY_KNOWN_LIKE
            reason = "is itself a reference characterized enzyme"
        elif pid in fam:
            cat = C.NOVELTY_DIVERGENT_FAMILY_SUPPORTED
            reason = "no reference in cluster; family-level evidence present"
        else:
            cat = C.NOVELTY_UNKNOWN_MANUAL_REVIEW
            reason = "no reference in cluster and no family evidence"
        rows.append({"protein_id": pid, "novelty_category": cat, "novelty_reason": reason})

    return pd.DataFrame(rows, columns=NOVELTY_COLUMNS)
