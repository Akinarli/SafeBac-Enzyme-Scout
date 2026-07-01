"""Conformal prediction (V3) via MAPIE.

Produces prediction *sets* with a coverage guarantee rather than fake point certainty
(spec section 11.4). Set labels over classes {0: not_active, 1: active}:

    {1}      -> active_candidate
    {0,1}    -> active_candidate_or_manual_review   (ambiguous; review)
    {0}      -> not_active
    {}       -> uncertain

GUARDRAIL: gated on the same data-sufficiency check as the calibrated model. With an
insufficient benchmark it returns ``status = insufficient_data_model_not_calibrated`` and
produces no sets.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from .. import constants as C
from .features import assess_sufficiency

_SET_LABELS = {
    (1,): "active_candidate",
    (0, 1): "active_candidate_or_manual_review",
    (0,): "not_active",
    (): "uncertain",
}


@dataclass
class ConformalResult:
    status: str
    sufficiency: dict
    predictor: Optional[object] = None
    classes: Optional[list] = None
    confidence_level: float = 0.9

    @property
    def is_available(self) -> bool:
        return self.status == C.V3_CALIBRATED and self.predictor is not None


def fit_conformal(X, y, confidence_level: float = 0.9, random_state: int = 0) -> ConformalResult:
    """Fit a split-conformal classifier on the benchmark IF sufficient; else refuse."""
    import numpy as np
    from sklearn.linear_model import LogisticRegression
    from sklearn.model_selection import train_test_split
    from mapie.classification import SplitConformalClassifier

    X = np.asarray(X, dtype=float)
    y = np.asarray(y, dtype=int)

    suff = assess_sufficiency(y)
    if not suff["sufficient"]:
        return ConformalResult(status=C.V3_INSUFFICIENT_DATA, sufficiency=suff,
                               confidence_level=confidence_level)

    X_tr, X_cal, y_tr, y_cal = train_test_split(
        X, y, test_size=0.4, stratify=y, random_state=random_state
    )
    scc = SplitConformalClassifier(
        estimator=LogisticRegression(max_iter=1000),
        confidence_level=confidence_level,
        prefit=False,
        random_state=random_state,
    )
    scc.fit(X_tr, y_tr)
    scc.conformalize(X_cal, y_cal)
    return ConformalResult(
        status=C.V3_CALIBRATED, sufficiency=suff, predictor=scc,
        classes=[0, 1], confidence_level=confidence_level,
    )


def conformal_prediction_sets(result: ConformalResult, X) -> list[str]:
    """Return a prediction-set label per row of X — ONLY if the conformal model is available."""
    if not result.is_available:
        raise RuntimeError(
            "No conformal model: "
            + ("; ".join(result.sufficiency.get("reasons", [])) or result.status)
            + ". No prediction sets can be shown (spec V3 rule)."
        )
    import numpy as np

    X = np.asarray(X, dtype=float)
    _, y_set = result.predictor.predict_set(X)
    # y_set shape: [n_samples, n_classes, n_confidence_levels]; take first confidence level.
    membership = np.asarray(y_set)[:, :, 0]
    classes = result.classes
    labels: list[str] = []
    for row in membership:
        present = tuple(int(classes[i]) for i, flag in enumerate(row) if flag)
        labels.append(_SET_LABELS.get(present, "uncertain"))
    return labels
