"""V3 feature matrix + sufficiency gate (pure pandas/numpy — runs in any env with numpy)."""

import numpy as np
import pandas as pd

from safebac import constants as C
from safebac.ml.features import FEATURE_NAMES, assess_sufficiency, build_feature_matrix


def test_build_feature_matrix_drops_unknown_and_missing():
    table = pd.DataFrame(
        [
            {"protein_id": "P1", "candidate_evidence_status": C.FAMILY_SUPPORTED,
             "signalp_status": C.SECRETION_SUPPORTED, "tm_status": C.MEMBRANE_EXCLUSION_PASSED,
             "substrate_match_status": C.SUBSTRATE_SUPPORTED},
            {"protein_id": "P2", "candidate_evidence_status": C.NOT_SUPPORTED,
             "signalp_status": C.SECRETION_NOT_SUPPORTED, "tm_status": C.MEMBRANE_EXCLUSION_PASSED,
             "substrate_match_status": C.SUBSTRATE_NOT_EVALUATED},
        ]
    )
    bench = pd.DataFrame(
        [
            {"protein_id": "P1", "label": 1},
            {"protein_id": "P2", "label": 0},
            {"protein_id": "P3", "label": "unknown"},   # dropped
            {"protein_id": "PX", "label": 1},           # not in table -> dropped
        ]
    )
    X, y, pids = build_feature_matrix(table, bench)
    assert pids == ["P1", "P2"]
    assert X.shape == (2, len(FEATURE_NAMES))
    assert list(y) == [1, 0]
    assert list(X[0]) == [1, 1, 1, 1]   # P1 all evidence supported
    assert list(X[1]) == [0, 0, 1, 0]


def test_sufficiency_gate_rejects_small():
    s = assess_sufficiency([1] * 8 + [0] * 3)   # the real curated benchmark size
    assert s["sufficient"] is False
    assert s["n_positive"] == 8 and s["n_negative"] == 3


def test_sufficiency_gate_accepts_large_balanced():
    s = assess_sufficiency([1] * 30 + [0] * 30)
    assert s["sufficient"] is True
