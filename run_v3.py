#!/usr/bin/env python3
"""SafeBac-EnzymeScout V3 modeling runner (calibrated model + conformal + novelty).

Run in the ``safebac-ml`` conda env (scikit-learn / MAPIE / scikit-optimize)::

    conda run -n safebac-ml python run_v3.py \
        --candidate-table outputs/bsubtilis_real/candidate_table.csv \
        --benchmark data/wetlab_benchmark.csv \
        --output outputs/bsubtilis_real/v3

V3 is GATED: with an insufficient curated benchmark it reports
``insufficient_data_model_not_calibrated`` and produces NO probabilities — by design.
No probability or novelty score is shown unless the model is calibrated on enough data.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd

from safebac import constants as C
from safebac.ml.benchmark_schema import load_benchmark
from safebac.ml.features import FEATURE_NAMES, assess_sufficiency, build_feature_matrix


def _fmt(x):
    return "n/a" if x is None else (f"{x:.4f}" if isinstance(x, float) else str(x))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidate-table", required=True, help="candidate_table.csv from the V1/V2 pipeline")
    ap.add_argument("--benchmark", required=True, help="curated wet-lab benchmark CSV")
    ap.add_argument("--output", default="outputs/v3", help="output directory")
    ap.add_argument("--cluster-tsv", default=None, help="MMseqs cluster.tsv for the novelty layer")
    ap.add_argument("--confidence-level", type=float, default=0.9)
    args = ap.parse_args()

    out = Path(args.output)
    out.mkdir(parents=True, exist_ok=True)

    table = pd.read_csv(args.candidate_table)
    bench = load_benchmark(args.benchmark)
    X, y, pids = build_feature_matrix(table, bench)
    suff = assess_sufficiency(y)

    lines: list[str] = [f"# {C.PROJECT_NAME} — V3 modeling report", ""]
    lines.append(f"- **Features:** {', '.join(FEATURE_NAMES)}")
    lines.append(f"- **Benchmark proteins matched to candidates:** {len(pids)} "
                 f"(positives={suff['n_positive']}, negatives={suff['n_negative']})")
    lines.append("")

    # --- Data-sufficiency gate ---------------------------------------------------
    lines.append("## Data-sufficiency gate")
    lines.append("")
    lines.append(f"- required minimum: total ≥ {suff['min_total']}, per class ≥ {suff['min_per_class']}")
    lines.append(f"- **sufficient:** {suff['sufficient']}")
    if suff["reasons"]:
        for r in suff["reasons"]:
            lines.append(f"  - {r}")
    lines.append("")

    # --- Calibrated model --------------------------------------------------------
    from safebac.ml.calibration import fit_calibrated_model

    cal = fit_calibrated_model(X, y)
    lines.append("## Calibrated logistic model")
    lines.append("")
    lines.append(f"- **status:** `{cal.status}`")
    if cal.is_calibrated:
        lines.append(f"- learned coefficients: {cal.base_coefficients}")
        lines.append(f"- Brier score (out-of-fold): {_fmt(cal.brier_score)}")
        lines.append(f"- CV ROC-AUC: {_fmt(cal.cv_roc_auc_mean)} ± {_fmt(cal.cv_roc_auc_std)}")
        lines.append(f"- calibration curve: {cal.calibration_curve}")
    else:
        lines.append("- No probability is shown: the benchmark did not pass the sufficiency gate.")
    lines.append("")

    # --- Conformal prediction ----------------------------------------------------
    lines.append("## Conformal prediction sets")
    lines.append("")
    if cal.is_calibrated:
        try:
            from safebac.ml.conformal import conformal_prediction_sets, fit_conformal

            conf = fit_conformal(X, y, confidence_level=args.confidence_level)
            lines.append(f"- **status:** `{conf.status}` (confidence {args.confidence_level})")
        except Exception as e:  # pragma: no cover - defensive
            lines.append(f"- conformal step error: {e}")
    else:
        lines.append(f"- **status:** `{C.V3_INSUFFICIENT_DATA}` — no prediction sets without a calibrated model.")
    lines.append("")

    # --- MMseqs novelty (optional) -----------------------------------------------
    lines.append("## Sequence novelty (MMseqs2)")
    lines.append("")
    if args.cluster_tsv:
        from safebac.ml.mmseqs_novelty import classify_novelty

        ref_ids = bench.loc[bench["label"] == 1, "protein_id"].astype(str).tolist()
        cand_ids = table.loc[table["candidate_category"] != C.CAT_NOT_CANDIDATE, "protein_id"].astype(str).tolist()
        fam_ids = table.loc[table["candidate_evidence_status"] == C.FAMILY_SUPPORTED, "protein_id"].astype(str).tolist()
        nov = classify_novelty(args.cluster_tsv, ref_ids, cand_ids, fam_ids)
        nov.to_csv(out / "novelty.csv", index=False)
        for cat, n in nov["novelty_category"].value_counts().items():
            lines.append(f"- **{cat}**: {n}")
        lines.append(f"- (written to `{out / 'novelty.csv'}`)")
    else:
        lines.append(f"- `{C.NOVELTY_NOT_EVALUATED}` (no --cluster-tsv provided)")
    lines.append("")

    lines.append("## Limitations")
    lines.append("")
    lines.append(C.LIMITATION_TEXT)
    lines.append("")

    report = "\n".join(lines)
    (out / "v3_report.md").write_text(report, encoding="utf-8")

    print(f"V3 status: calibrated={cal.is_calibrated} ({cal.status})")
    if not suff["sufficient"]:
        print("Reasons:", "; ".join(suff["reasons"]))
    print(f"Report: {out / 'v3_report.md'}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
