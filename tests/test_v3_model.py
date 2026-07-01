"""V3 calibrated model + conformal + active learning. Requires scikit-learn / MAPIE / skopt.

These tests skip automatically in the base `safebac` env (no sklearn) and run in
`safebac-ml`. They (1) prove the guardrail refuses tiny data and (2) prove the mechanics
work on a synthetic *sufficient* dataset — never presenting fabricated probabilities for
real candidates.
"""

import numpy as np
import pytest

from safebac import constants as C

pytest.importorskip("sklearn")


def _synthetic(n=240, seed=0):
    """A learnable, sufficient dataset: activity correlates with the 4 evidence flags."""
    rng = np.random.default_rng(seed)
    X = rng.integers(0, 2, size=(n, 4)).astype(float)
    logit = -2.0 + 1.5 * X[:, 0] + 1.2 * X[:, 1] + 0.8 * X[:, 2] + 0.5 * X[:, 3]
    p = 1 / (1 + np.exp(-logit))
    y = (rng.random(n) < p).astype(int)
    # guarantee both classes are well represented
    if y.sum() < 30 or (len(y) - y.sum()) < 30:
        y[:30] = 1
        y[30:60] = 0
    return X, y


def test_calibration_refuses_insufficient_data():
    from safebac.ml.calibration import fit_calibrated_model, predict_calibrated_probability

    X = np.array([[1, 1, 1, 1], [0, 0, 0, 0]] * 5, dtype=float)  # 10 rows
    y = np.array([1, 0] * 5)
    res = fit_calibrated_model(X, y)
    assert res.status == C.V3_INSUFFICIENT_DATA
    assert res.model is None
    with pytest.raises(RuntimeError):
        predict_calibrated_probability(res, X)


def test_calibration_works_on_sufficient_data():
    from safebac.ml.calibration import fit_calibrated_model, predict_calibrated_probability

    X, y = _synthetic()
    res = fit_calibrated_model(X, y)
    assert res.is_calibrated
    assert 0.0 <= res.brier_score <= 1.0
    assert set(res.base_coefficients) >= {"intercept", "family_supported"}
    proba = predict_calibrated_probability(res, X[:5])
    assert proba.shape == (5,)
    assert ((proba >= 0) & (proba <= 1)).all()
    assert res.calibration_curve is not None


def test_active_learning_uncertainty_ranking():
    from safebac.ml.active_learning import select_next_candidates
    from safebac.ml.calibration import fit_calibrated_model

    X, y = _synthetic()
    res = fit_calibrated_model(X, y)
    picks = select_next_candidates(res, X[:20], [f"P{i}" for i in range(20)], n=5)
    assert len(picks) == 5
    # most uncertain first => uncertainty non-increasing
    unc = [u for _, _, u in picks]
    assert unc == sorted(unc, reverse=True)


def test_bayesopt_requires_real_observations():
    from safebac.ml.active_learning import suggest_assay_conditions

    with pytest.raises(RuntimeError):
        suggest_assay_conditions(None, None)


def test_conformal_gated_and_runs():
    mapie = pytest.importorskip("mapie")  # noqa: F841
    from safebac.ml.conformal import conformal_prediction_sets, fit_conformal

    # insufficient -> refuses
    bad = fit_conformal(np.array([[1, 1, 1, 1], [0, 0, 0, 0]] * 4, dtype=float), np.array([1, 0] * 4))
    assert bad.status == C.V3_INSUFFICIENT_DATA

    # sufficient -> produces set labels from the allowed vocabulary
    X, y = _synthetic()
    res = fit_conformal(X, y, confidence_level=0.9)
    assert res.is_available
    labels = conformal_prediction_sets(res, X[:10])
    allowed = {"active_candidate", "active_candidate_or_manual_review", "not_active", "uncertain"}
    assert set(labels) <= allowed
