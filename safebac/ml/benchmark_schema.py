"""Curated wet-lab benchmark dataset schema (V3).

The benchmark is the ONLY legitimate source of model coefficients. Labels are 1
(experimentally tested positive), 0 (experimentally tested negative) or ``unknown``
(not tested / unclear / not reported). ``unknown`` is NEVER converted to 0.
"""

from __future__ import annotations

import pandas as pd

BENCHMARK_FIELDS = [
    "organism",
    "strain",
    "genome_accession",
    "protein_id",
    "enzyme_class",
    "enzyme_family",
    "signalp_prediction",
    "tm_status",
    "substrate",
    "side_stream",
    "literature_reference",
    "activity_tested",
    "activity_result",
    "extracellular_or_intracellular",
    "pH",
    "temperature",
    "assay_method",
    "evidence_category",
]

VALID_LABELS = {1, 0, "unknown"}


def empty_benchmark() -> pd.DataFrame:
    """Return an empty benchmark DataFrame with the canonical columns."""
    return pd.DataFrame(columns=BENCHMARK_FIELDS)


def coerce_label(value):
    """Normalise a label cell to one of {1, 0, 'unknown'} without coercing unknown->0."""
    s = str(value).strip().lower()
    if s in {"1", "1.0", "pos", "positive", "true"}:
        return 1
    if s in {"0", "0.0", "neg", "negative", "false"}:
        return 0
    if s in {"", "unknown", "nan", "na", "none", "?"}:
        return "unknown"
    return value  # leave invalid values intact so validate_labels can flag them


def validate_labels(labels) -> None:
    """Raise ValueError if any label is outside {1, 0, 'unknown'} (no unknown->0 coercion)."""
    bad = sorted({str(x) for x in labels if x not in VALID_LABELS}, key=str)
    if bad:
        raise ValueError(f"invalid benchmark labels (unknown must stay 'unknown'): {bad}")


def load_benchmark(filepath) -> pd.DataFrame:
    """Load a curated wet-lab benchmark CSV, normalising and validating the ``label`` column.

    The file must contain at least ``protein_id`` and ``label``. Labels are coerced to
    {1, 0, 'unknown'} (``unknown`` is never turned into 0) and then validated.
    """
    import os

    path = os.path.expanduser(str(filepath))
    if not os.path.exists(path):
        raise FileNotFoundError(f"benchmark file not found: {filepath}")
    df = pd.read_csv(path, dtype=str).fillna("")
    if "label" not in df.columns:
        raise ValueError("benchmark CSV must have a 'label' column")
    df["label"] = df["label"].map(coerce_label)
    validate_labels(df["label"].tolist())
    return df
