import pandas as pd
import pytest

from safebac.ml.benchmark_schema import coerce_label, load_benchmark, validate_labels
from safebac.ml.validation_metrics import (
    compute_metrics,
    evaluate_pipeline_against_benchmark,
)


def test_coerce_label_keeps_unknown():
    assert coerce_label("1") == 1
    assert coerce_label("0") == 0
    assert coerce_label("") == "unknown"
    assert coerce_label("unknown") == "unknown"


def test_validate_labels_rejects_bad():
    with pytest.raises(ValueError):
        validate_labels([1, 0, "maybe"])


def test_load_curated_benchmark(data_dir):
    df = load_benchmark(data_dir / "wetlab_benchmark.csv")
    assert "label" in df.columns
    assert set(df["label"]) <= {1, 0, "unknown"}
    assert (df["label"] == 1).sum() >= 5  # several characterized secreted enzymes


def test_metrics_basic():
    m = compute_metrics([1, 1, 0, 0], [1, 0, 0, 0])
    assert m["tp"] == 1 and m["fn"] == 1 and m["tn"] == 2 and m["fp"] == 0
    assert m["recall"] == 0.5


def test_evaluate_against_candidates_excludes_unknown():
    bench = pd.DataFrame(
        [
            {"protein_id": "P1", "label": 1},
            {"protein_id": "P2", "label": 0},
            {"protein_id": "P3", "label": "unknown"},
            {"protein_id": "PX", "label": 1},  # not in candidate table
        ]
    )
    candidates = pd.DataFrame(
        [
            {"protein_id": "P1", "candidate_category": "extracellular_industrial_candidate"},
            {"protein_id": "P2", "candidate_category": "not_candidate"},
            {"protein_id": "P3", "candidate_category": "not_candidate"},
        ]
    )
    m = evaluate_pipeline_against_benchmark(bench, candidates)
    assert m["n_evaluated"] == 2          # P1, P2 (P3 unknown excluded, PX missing)
    assert m["excluded_unknown"] == 1
    assert m["not_in_candidate_table"] == 1
    assert m["tp"] == 1 and m["tn"] == 1
