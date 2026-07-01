"""Benchmark validation metrics (V3).

These metrics evaluate the *pipeline* against curated labels. They are NOT final
candidate scores. Rows with ``unknown`` labels are excluded from metric computation
(never coerced to 0).
"""

from __future__ import annotations

from typing import Iterable


def _confusion(y_true: Iterable, y_pred: Iterable) -> tuple[int, int, int, int]:
    tp = fp = tn = fn = 0
    for t, p in zip(y_true, y_pred):
        if t == "unknown":
            continue
        t, p = int(t), int(p)
        if t == 1 and p == 1:
            tp += 1
        elif t == 0 and p == 1:
            fp += 1
        elif t == 0 and p == 0:
            tn += 1
        elif t == 1 and p == 0:
            fn += 1
    return tp, fp, tn, fn


def compute_metrics(y_true: Iterable, y_pred: Iterable) -> dict[str, float | None]:
    """Return sensitivity/recall, precision, F1 and specificity (None when undefined)."""
    tp, fp, tn, fn = _confusion(y_true, y_pred)

    def _safe(num: int, den: int):
        return num / den if den else None

    recall = _safe(tp, tp + fn)
    precision = _safe(tp, tp + fp)
    specificity = _safe(tn, tn + fp)
    if precision and recall:
        f1 = 2 * precision * recall / (precision + recall)
    else:
        f1 = None

    return {
        "tp": tp,
        "fp": fp,
        "tn": tn,
        "fn": fn,
        "sensitivity": recall,
        "recall": recall,
        "precision": precision,
        "specificity": specificity,
        "f1": f1,
    }


def evaluate_pipeline_against_benchmark(
    benchmark_df,
    candidate_table,
    positive_category: str = "extracellular_industrial_candidate",
) -> dict:
    """Validate the V1 pipeline against a curated benchmark (joins on ``protein_id``).

    Prediction = 1 if the protein's ``candidate_category`` equals ``positive_category``,
    else 0. Benchmark rows labelled ``unknown`` are excluded (never coerced to 0). Rows
    whose ``protein_id`` is absent from ``candidate_table`` are skipped and counted under
    ``not_in_candidate_table``.

    Returns a dict with the metrics from :func:`compute_metrics` plus bookkeeping counts.
    These metrics evaluate the pipeline; they are NOT candidate scores.
    """
    cat = dict(zip(candidate_table["protein_id"].astype(str),
                   candidate_table["candidate_category"].astype(str)))

    y_true: list = []
    y_pred: list = []
    skipped = 0
    excluded_unknown = 0
    for _, r in benchmark_df.iterrows():
        label = r["label"]
        if label == "unknown":
            excluded_unknown += 1
            continue
        pid = str(r["protein_id"])
        if pid not in cat:
            skipped += 1
            continue
        y_true.append(int(label))
        y_pred.append(1 if cat[pid] == positive_category else 0)

    metrics = compute_metrics(y_true, y_pred)
    metrics["n_evaluated"] = len(y_true)
    metrics["excluded_unknown"] = excluded_unknown
    metrics["not_in_candidate_table"] = skipped
    metrics["positive_category"] = positive_category
    return metrics
