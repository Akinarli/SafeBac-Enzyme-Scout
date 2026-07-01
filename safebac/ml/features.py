"""V3 feature engineering + data-sufficiency gate.

Builds a binary evidence feature matrix from the V1/V2 candidate table joined to the
curated wet-lab benchmark labels (spec section 11.3 features):

    family_supported, signalp_supported, tm_excluded, substrate_supported

These are pipeline-derived (non-circular) evidence flags; the label comes from the
experimentally-determined benchmark (1 / 0; ``unknown`` rows are dropped, never coerced).

The sufficiency gate is the guardrail that keeps V3 honest: below
``V3_MIN_TOTAL_LABELS`` / ``V3_MIN_PER_CLASS`` we refuse to train or calibrate, so no
fabricated model or probability is ever produced from too little data.
"""

from __future__ import annotations

from typing import Optional

import numpy as np
import pandas as pd

from .. import constants as C

FEATURE_NAMES = ["family_supported", "signalp_supported", "tm_excluded", "substrate_supported"]


def build_feature_matrix(
    candidate_table: pd.DataFrame,
    benchmark_df: pd.DataFrame,
):
    """Join candidate evidence to benchmark labels and return (X, y, protein_ids).

    Only benchmark rows with label 1/0 that are present in ``candidate_table`` are kept.
    Returns ``X`` (np.ndarray, shape [n, 4]), ``y`` (np.ndarray of int), ``protein_ids``
    (list). ``unknown`` labels and proteins absent from the candidate table are dropped.
    """
    by_pid = candidate_table.set_index("protein_id")
    X_rows, y_rows, pids = [], [], []
    for _, r in benchmark_df.iterrows():
        label = r["label"]
        if label not in (1, 0):
            continue
        pid = str(r["protein_id"])
        if pid not in by_pid.index:
            continue
        row = by_pid.loc[pid]
        if isinstance(row, pd.DataFrame):  # duplicate id safety
            row = row.iloc[0]
        X_rows.append(
            [
                1 if row.get("candidate_evidence_status") == C.FAMILY_SUPPORTED else 0,
                1 if row.get("signalp_status") == C.SECRETION_SUPPORTED else 0,
                1 if row.get("tm_status") == C.MEMBRANE_EXCLUSION_PASSED else 0,
                1 if row.get("substrate_match_status") == C.SUBSTRATE_SUPPORTED else 0,
            ]
        )
        y_rows.append(int(label))
        pids.append(pid)

    X = np.array(X_rows, dtype=float).reshape(-1, len(FEATURE_NAMES))
    y = np.array(y_rows, dtype=int)
    return X, y, pids


def assess_sufficiency(
    y,
    min_total: int = C.V3_MIN_TOTAL_LABELS,
    min_per_class: int = C.V3_MIN_PER_CLASS,
) -> dict:
    """Decide whether a labelled set is large/balanced enough to train + calibrate.

    Returns a dict with ``sufficient`` (bool), counts and human-readable ``reasons``.
    """
    y = np.asarray(y, dtype=int)
    n = int(y.size)
    n_pos = int((y == 1).sum())
    n_neg = int((y == 0).sum())

    reasons: list[str] = []
    if n < min_total:
        reasons.append(f"total labelled = {n} < required minimum {min_total}")
    if n_pos < min_per_class:
        reasons.append(f"positives = {n_pos} < required minimum {min_per_class}")
    if n_neg < min_per_class:
        reasons.append(f"negatives = {n_neg} < required minimum {min_per_class}")

    return {
        "sufficient": len(reasons) == 0,
        "n_total": n,
        "n_positive": n_pos,
        "n_negative": n_neg,
        "min_total": min_total,
        "min_per_class": min_per_class,
        "reasons": reasons,
    }
