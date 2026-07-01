"""Active learning + Bayesian optimization (V3).

Two uncertainty-aware tools for the wet-lab feedback loop:

* :func:`select_next_candidates` — given a *calibrated* model, rank unlabelled candidates
  by prediction uncertainty (closeness of P to 0.5) to choose the most informative ones to
  test next. Gated: requires a calibrated model (no model -> RuntimeError).

* :func:`suggest_assay_conditions` — Bayesian optimization (Expected Improvement via
  scikit-optimize) over assay conditions (pH, temperature, substrate concentration,
  incubation time). Gated: requires REAL measured observations; with none it raises rather
  than inventing data.

Neither tool fabricates probabilities or measurements.
"""

from __future__ import annotations

from typing import Optional, Sequence

from .. import constants as C


def select_next_candidates(
    calibrated_result,
    X,
    protein_ids: Sequence[str],
    n: int = 10,
):
    """Rank candidates by uncertainty (|P-0.5| ascending) using a calibrated model.

    Returns a list of (protein_id, probability, uncertainty) for the top-``n`` most
    uncertain candidates. Raises if the model is not calibrated (spec V3 rule).
    """
    import numpy as np

    from .calibration import predict_calibrated_probability

    proba = predict_calibrated_probability(calibrated_result, X)  # raises if not calibrated
    proba = np.asarray(proba, dtype=float)
    uncertainty = 0.5 - np.abs(proba - 0.5)  # higher => more uncertain
    order = np.argsort(-uncertainty)
    out = [(str(protein_ids[i]), float(proba[i]), float(uncertainty[i])) for i in order[:n]]
    return out


def suggest_assay_conditions(
    observed_conditions: Optional[Sequence[Sequence[float]]],
    observed_activities: Optional[Sequence[float]],
    space: Optional[Sequence] = None,
    n_calls: int = 20,
    random_state: int = 0,
):
    """Bayesian optimization (Expected Improvement) over assay conditions.

    Requires REAL measured ``observed_conditions`` -> ``observed_activities`` pairs. With
    no observations it raises (never invents measurements). ``space`` defaults to typical
    enzyme-assay ranges: pH [4,10], temperature [20,80] C, substrate conc [0.1,5] %,
    incubation time [10,180] min.
    """
    if not observed_conditions or not observed_activities:
        raise RuntimeError(
            "Bayesian optimization requires real measured wet-lab observations "
            "(condition -> activity). None provided; refusing to invent data (spec V3 rule)."
        )

    from skopt import Optimizer
    from skopt.space import Real

    if space is None:
        space = [
            Real(4.0, 10.0, name="pH"),
            Real(20.0, 80.0, name="temperature_C"),
            Real(0.1, 5.0, name="substrate_pct"),
            Real(10.0, 180.0, name="incubation_min"),
        ]

    x0 = [list(map(float, c)) for c in observed_conditions]
    # Maximize activity == minimize negative activity.
    y0 = [-float(a) for a in observed_activities]

    # Ask-tell: seed with the real observations, then ask for the next conditions to try.
    opt = Optimizer(dimensions=space, base_estimator="GP", acq_func="EI", random_state=random_state)
    opt.tell(x0, y0)
    next_point = opt.ask()
    return {
        "suggested_conditions": dict(zip([d.name for d in space], [float(v) for v in next_point])),
        "best_observed_activity": float(-min(y0)),
        "n_observations": len(x0),
    }
