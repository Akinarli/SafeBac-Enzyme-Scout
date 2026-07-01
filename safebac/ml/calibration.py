"""Calibrated interpretable model (V3).

Implements an interpretable logistic-regression model whose coefficients are LEARNED from
the curated wet-lab benchmark (never invented), with probability calibration and the
diagnostics the spec requires (calibration curve, Brier score, cross-validation).

GUARDRAIL: :func:`fit_calibrated_model` first runs the data-sufficiency gate
(:func:`safebac.ml.features.assess_sufficiency`). If the benchmark is too small or
unbalanced it returns a result with ``status = insufficient_data_model_not_calibrated``
and ``model = None`` — and :func:`predict_calibrated_probability` then raises. No
probability is ever produced from insufficient or uncalibrated models.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Optional

import numpy as np

from .. import constants as C
from .features import FEATURE_NAMES, assess_sufficiency


@dataclass
class CalibratedModelResult:
    status: str
    sufficiency: dict
    model: Optional[object] = None          # fitted CalibratedClassifierCV (or None)
    base_coefficients: dict = field(default_factory=dict)
    brier_score: Optional[float] = None
    calibration_curve: Optional[dict] = None  # {"prob_true": [...], "prob_pred": [...]}
    cv_roc_auc_mean: Optional[float] = None
    cv_roc_auc_std: Optional[float] = None
    feature_names: list = field(default_factory=lambda: list(FEATURE_NAMES))
    n_samples: int = 0

    @property
    def is_calibrated(self) -> bool:
        return self.status == C.V3_CALIBRATED and self.model is not None


def fit_calibrated_model(
    X,
    y,
    feature_names: Optional[list] = None,
    cv_folds: int = 5,
    random_state: int = 0,
) -> CalibratedModelResult:
    """Fit a calibrated logistic model IF the benchmark is sufficient; else refuse.

    On sufficient data: fits ``CalibratedClassifierCV(LogisticRegression, method=sigmoid)``,
    reports cross-validated ROC-AUC, a calibration curve and the Brier score (both from
    out-of-fold predictions), and the learned base-model coefficients (for interpretability).
    """
    import numpy as np
    from sklearn.calibration import CalibratedClassifierCV, calibration_curve
    from sklearn.linear_model import LogisticRegression
    from sklearn.metrics import brier_score_loss, roc_auc_score
    from sklearn.model_selection import StratifiedKFold, cross_val_predict, cross_val_score

    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)
    names = feature_names or list(FEATURE_NAMES)

    suff = assess_sufficiency(y)
    if not suff["sufficient"]:
        return CalibratedModelResult(
            status=C.V3_INSUFFICIENT_DATA, sufficiency=suff, n_samples=int(y.size)
        )

    n_splits = max(2, min(cv_folds, suff["n_positive"], suff["n_negative"]))
    skf = StratifiedKFold(n_splits=n_splits, shuffle=True, random_state=random_state)

    base = LogisticRegression(max_iter=1000)
    clf = CalibratedClassifierCV(base, method="sigmoid", cv=n_splits)

    # Out-of-fold calibrated probabilities for honest calibration/Brier.
    oof_prob = cross_val_predict(clf, X, y, cv=skf, method="predict_proba")[:, 1]
    brier = float(brier_score_loss(y, oof_prob))
    frac_pos, mean_pred = calibration_curve(y, oof_prob, n_bins=min(5, n_splits), strategy="uniform")
    auc_scores = cross_val_score(clf, X, y, cv=skf, scoring="roc_auc")

    # Fit on full data for deployment + expose interpretable base coefficients.
    clf.fit(X, y)
    base.fit(X, y)
    coeffs = {n: float(c) for n, c in zip(names, base.coef_[0])}
    coeffs["intercept"] = float(base.intercept_[0])

    return CalibratedModelResult(
        status=C.V3_CALIBRATED,
        sufficiency=suff,
        model=clf,
        base_coefficients=coeffs,
        brier_score=brier,
        calibration_curve={"prob_true": frac_pos.tolist(), "prob_pred": mean_pred.tolist()},
        cv_roc_auc_mean=float(np.mean(auc_scores)),
        cv_roc_auc_std=float(np.std(auc_scores)),
        feature_names=names,
        n_samples=int(y.size),
    )


def predict_calibrated_probability(result: CalibratedModelResult, X):
    """Return calibrated P(active=1) for rows of X — ONLY if the model is calibrated.

    Raises ``RuntimeError`` otherwise, enforcing 'no probability unless calibrated'.
    """
    if not result.is_calibrated:
        raise RuntimeError(
            "No calibrated model: "
            + ("; ".join(result.sufficiency.get("reasons", [])) or result.status)
            + ". No probability can be shown (spec V3 rule)."
        )
    import numpy as np

    return result.model.predict_proba(np.asarray(X, dtype=float))[:, 1]
