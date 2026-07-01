"""Report generation: merged candidate table + Markdown + HTML.

Builds one wide per-protein candidate table from the parser/model outputs, then renders a
Markdown report (with the mandatory limitation text and per-class validation
suggestions) and an HTML version via Jinja2. No numeric scores are emitted.
"""

from __future__ import annotations

import datetime as _dt
import html as _html
from pathlib import Path
from typing import Optional

import pandas as pd

from . import constants as C
from .io_utils import ensure_dir

CANDIDATE_TABLE_COLUMNS = [
    "protein_id",
    "enzyme_class",
    "enzyme_family",
    "predicted_substrate",
    "ec_number",
    "novelty_category",
    "candidate_evidence_status",
    "evidence_reason",
    "signalp_prediction",
    "signalp_status",
    "tm_status",
    "number_of_tm_regions",
    "matched_side_stream",
    "substrate_match_status",
    "candidate_category",
    "category_reason",
    "evidence_support",
    "confidence_tier",
    "manual_review_flags",
]


def confidence_tier(row) -> str:
    """Transparent High/Medium/Low tier from the counted evidence (no fabricated score).

    high   = >=5 of 6 evidence lines (optionally reinforced by a known-like sequence);
    medium = 3-4; low = 1-2; empty for not_candidate. This is a readable label backed by
    the documented ``evidence_support`` count — not a probability.
    """
    if row.get("candidate_category") == C.CAT_NOT_CANDIDATE:
        return ""
    n = int(row.get("evidence_support", 0) or 0)
    known = row.get("novelty_category") == C.NOVELTY_KNOWN_LIKE
    if n >= 5 or (n >= 4 and known):
        return "high"
    if n >= 3:
        return "medium"
    return "low"

# Boolean evidence lines counted for the transparent ranking (no fabricated score).
def compute_evidence_support(row) -> int:
    """Count independent supporting evidence lines for a candidate (0-6, transparent)."""
    n = 0
    if row.get("candidate_evidence_status") == C.FAMILY_SUPPORTED:
        n += 1
    if row.get("signalp_status") == C.SECRETION_SUPPORTED:
        n += 1
    if row.get("tm_status") == C.MEMBRANE_EXCLUSION_PASSED:
        n += 1
    if row.get("substrate_match_status") in {C.SUBSTRATE_SUPPORTED, C.SUBSTRATE_CONDITIONAL}:
        n += 1
    # An in-scope non-protease enzyme, or a protease from an industrial clan, counts.
    cls = row.get("enzyme_class")
    rel = row.get("protease_relevance", "")
    if cls in {"amylase", "xylanase", "pectinase"} or rel == C.PROTEASE_INDUSTRIAL:
        n += 1
    # No per-protein safety flag raised (clear across provided layers).
    if row.get("per_protein_safety_flag") in {C.PROT_SAFETY_NO_FLAG, "", None} or (
        row.get("per_protein_safety_flag") == C.PROT_SAFETY_NOT_EVALUATED
    ):
        n += 1
    return n


def build_candidate_table(
    classifier_df: pd.DataFrame,
    signalp_df: pd.DataFrame,
    tm_df: pd.DataFrame,
    substrate_df: pd.DataFrame,
    categories_df: pd.DataFrame,
) -> pd.DataFrame:
    """Merge all evidence layers into one per-protein candidate table.

    The category table is the spine (exactly one row per protein); evidence for the
    chosen primary enzyme class is joined on ``(protein_id, enzyme_class)``.
    """
    table = categories_df.copy()

    # Evidence detail for the primary class.
    cls_cols = ["protein_id", "enzyme_class", "enzyme_family", "candidate_evidence_status",
                "predicted_substrate", "ec_number", "evidence_reason"]
    cls_cols = [c for c in cls_cols if c in classifier_df.columns]
    cls = classifier_df[cls_cols].drop_duplicates(["protein_id", "enzyme_class"])
    table = table.merge(cls, on=["protein_id", "enzyme_class"], how="left")

    # Substrate for the primary class.
    sub_cols = ["protein_id", "enzyme_class", "matched_side_stream", "substrate_match_status"]
    if not substrate_df.empty:
        sub = substrate_df[sub_cols].drop_duplicates(["protein_id", "enzyme_class"])
        table = table.merge(sub, on=["protein_id", "enzyme_class"], how="left")
    else:
        table["matched_side_stream"] = ""
        table["substrate_match_status"] = C.SUBSTRATE_NOT_EVALUATED

    # SignalP (per protein).
    if not signalp_df.empty:
        sp = signalp_df[["protein_id", "signalp_prediction", "signalp_status"]].drop_duplicates("protein_id")
        table = table.merge(sp, on="protein_id", how="left")
    else:
        table["signalp_prediction"] = ""
        table["signalp_status"] = C.SECRETION_NOT_EVALUATED

    # DeepTMHMM (per protein).
    if not tm_df.empty:
        tm = tm_df[["protein_id", "tm_status", "number_of_tm_regions"]].drop_duplicates("protein_id")
        table = table.merge(tm, on="protein_id", how="left")
    else:
        table["tm_status"] = C.MEMBRANE_NOT_EVALUATED
        table["number_of_tm_regions"] = pd.NA

    # Fill not-evaluated defaults for proteins lacking a layer.
    table["signalp_status"] = table["signalp_status"].fillna(C.SECRETION_NOT_EVALUATED)
    table["signalp_prediction"] = table["signalp_prediction"].fillna("")
    table["tm_status"] = table["tm_status"].fillna(C.MEMBRANE_NOT_EVALUATED)
    table["substrate_match_status"] = table["substrate_match_status"].fillna(C.SUBSTRATE_NOT_EVALUATED)
    table["matched_side_stream"] = table["matched_side_stream"].fillna("")
    table["candidate_evidence_status"] = table["candidate_evidence_status"].fillna(C.NOT_SUPPORTED)
    table["enzyme_family"] = table["enzyme_family"].fillna("")
    table["evidence_reason"] = table["evidence_reason"].fillna("")
    for c in ("predicted_substrate", "ec_number"):
        if c in table.columns:
            table[c] = table[c].fillna("")

    for col in CANDIDATE_TABLE_COLUMNS:
        if col not in table.columns:
            table[col] = ""

    return table[CANDIDATE_TABLE_COLUMNS]


def _df_to_md(df: pd.DataFrame) -> str:
    if df.empty:
        return "_(none)_\n"
    headers = list(df.columns)
    out = ["| " + " | ".join(headers) + " |", "| " + " | ".join("---" for _ in headers) + " |"]
    for _, r in df.iterrows():
        cells = ["" if pd.isna(v) else str(v).replace("|", "\\|") for v in r.tolist()]
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out) + "\n"


def _validation_suggestions(classes: set[str]) -> list[str]:
    return [f"- {cls} → {C.VALIDATION_SUGGESTIONS[cls]}" for cls in sorted(classes) if cls in C.VALIDATION_SUGGESTIONS]


_CLASS_PLAIN = {
    "amylase": "amylase (starch)",
    "xylanase": "xylanase (plant xylan)",
    "pectinase": "pectinase (pectin)",
    "protease": "protease (protein)",
    "cellulase": "cellulase (cellulose)",
}


def plain_language_summary(candidate_table: pd.DataFrame) -> list[str]:
    """A short, jargon-light 'what this means' summary for the top of the report."""
    ext = candidate_table[candidate_table["candidate_category"] == C.CAT_EXTRACELLULAR]
    n = len(ext)
    by_class = ext["enzyme_class"].value_counts().to_dict()
    breakdown = ", ".join(f"{v} {_CLASS_PLAIN.get(k, k)}" for k, v in by_class.items()) or "none"

    n_high = int((ext.get("confidence_tier") == "high").sum()) if "confidence_tier" in ext else 0
    lines = ["## In plain terms", ""]
    lines.append(
        f"Out of {len(candidate_table)} proteins in this genome, **{n}** look like "
        f"**secreted enzymes that could be industrially useful** (best candidates to test "
        f"in the lab){f', **{n_high}** of them high-confidence' if n_high else ''}. "
        f"By type: {breakdown}."
    )
    lines.append("")
    if n:
        # Top picks: highest evidence support (already sorted), prefer non-protease + industrial protease.
        top = ext.head(5)
        lines.append("**Suggested to test first (strongest evidence):**")
        lines.append("")
        for _, r in top.iterrows():
            subs = f" — predicted substrate: {r['predicted_substrate']}" if str(r.get("predicted_substrate", "")) else ""
            supp = f" [{r.get('evidence_support', '')}/6 evidence]" if r.get("evidence_support", "") != "" else ""
            lines.append(f"- `{r['protein_id']}` — {_CLASS_PLAIN.get(r['enzyme_class'], r['enzyme_class'])}"
                         f" ({r['enzyme_family']}){subs}{supp}")
        lines.append("")
    lines.append(
        "_These are computational **candidates for wet-lab validation**, not proof of "
        "activity. See the tables below for the full evidence and the limitations note._"
    )
    lines.append("")
    return lines


def generate_markdown_report(
    candidate_table: pd.DataFrame,
    organism: str,
    inputs_used: dict[str, Optional[str]],
    safety_summary: Optional[dict] = None,
    benchmark_metrics: Optional[dict] = None,
    provenance: Optional[dict] = None,
) -> str:
    """Render the full Markdown report (spec section 16)."""
    ts = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")
    present = {k: v for k, v in inputs_used.items() if v}
    missing = [k for k, v in inputs_used.items() if not v]

    category_counts = candidate_table["candidate_category"].value_counts().to_dict()

    # The per-layer tables focus on candidates (anything other than not_candidate); the
    # full per-protein data including not_candidate rows stays in candidate_table.csv.
    candidates = candidate_table[candidate_table["candidate_category"] != C.CAT_NOT_CANDIDATE]
    n_not_candidate = int((candidate_table["candidate_category"] == C.CAT_NOT_CANDIDATE).sum())

    enz_cols = ["protein_id", "enzyme_class", "enzyme_family"]
    for c in ("predicted_substrate", "ec_number", "novelty_category"):
        if c in candidates.columns:
            enz_cols.append(c)
    enz_cols += ["candidate_evidence_status", "evidence_reason"]
    enzyme_tbl = candidates[enz_cols]
    secretion_tbl = candidates[["protein_id", "signalp_prediction", "signalp_status"]]
    membrane_tbl = candidates[["protein_id", "tm_status", "number_of_tm_regions"]]
    sidestream_tbl = candidates[
        ["protein_id", "enzyme_class", "matched_side_stream", "substrate_match_status"]
    ]
    cat_cols = ["protein_id", "enzyme_class", "candidate_category", "category_reason", "manual_review_flags"]
    if "evidence_support" in candidates.columns:
        cat_cols.insert(3, "evidence_support")
    if "confidence_tier" in candidates.columns:
        cat_cols.insert(3, "confidence_tier")
    if "candidate_safety_review" in candidates.columns:
        cat_cols.insert(3, "candidate_safety_review")
    category_tbl = candidates[cat_cols]

    review_tbl = category_tbl[category_tbl["manual_review_flags"].astype(str).str.len() > 0]
    candidate_classes = set(candidates.loc[candidates["enzyme_class"] != "", "enzyme_class"])

    lines: list[str] = []
    lines.append(f"# {C.PROJECT_NAME} — Candidate Report")
    lines.append("")
    lines.append(f"- **Project version:** {C.PROJECT_VERSION}")
    lines.append(f"- **Organism:** {organism}")
    lines.append(f"- **Generated:** {ts}")
    lines.append(f"- **Proteins analysed:** {len(candidate_table)}")
    lines.append("")

    lines.extend(plain_language_summary(candidate_table))

    lines.append("## Input summary")
    lines.append("")
    lines.append("**Tool outputs used:**")
    lines.append("")
    if present:
        for k, v in present.items():
            lines.append(f"- `{k}`: {v}")
    else:
        lines.append("- _(none)_")
    lines.append("")
    lines.append("**Missing / not provided outputs (not evaluated — not negative):**")
    lines.append("")
    lines.append("- " + (", ".join(missing) if missing else "_(none)_"))
    lines.append("")

    lines.append("## Candidate category summary")
    lines.append("")
    for cat in sorted(category_counts, key=lambda c: C.CATEGORY_PRIORITY.get(c, 99)):
        lines.append(f"- **{cat}**: {category_counts[cat]}")
    lines.append("")
    lines.append(
        f"> The detail tables below list the **{len(candidates)} candidate proteins** only. "
        f"{n_not_candidate} proteins classified `not_candidate` are omitted here; the full "
        "per-protein table (all proteins, all columns) is in `candidate_table.csv`."
    )
    lines.append("")

    lines.append("## Enzyme candidate table")
    lines.append("")
    lines.append(_df_to_md(enzyme_tbl))
    lines.append("## Secretion evidence table")
    lines.append("")
    lines.append(_df_to_md(secretion_tbl))
    lines.append("## Membrane topology table")
    lines.append("")
    lines.append(_df_to_md(membrane_tbl))
    lines.append("## Side-stream matching table")
    lines.append("")
    lines.append(_df_to_md(sidestream_tbl))
    lines.append("## Candidate categories")
    lines.append("")
    lines.append(_df_to_md(category_tbl))

    lines.append("## Manual review warnings")
    lines.append("")
    lines.append(_df_to_md(review_tbl[["protein_id", "candidate_category", "manual_review_flags"]]))

    # --- V2 refinement: protease relevance triage --------------------------------
    if "protease_relevance" in candidate_table.columns:
        prot = candidate_table[candidate_table["protease_relevance"].astype(str) != ""]
        if not prot.empty:
            lines.append("## Protease relevance triage (V2)")
            lines.append("")
            lines.append(
                "Conservative sub-classification of protease candidates by MEROPS clan. "
                "This is triage to help prioritise — not a claim of industrial suitability."
            )
            lines.append("")
            for rel, n in prot["protease_relevance"].value_counts().items():
                lines.append(f"- **{rel}**: {n}")
            lines.append("")
            ind = prot[prot["protease_relevance"] == C.PROTEASE_INDUSTRIAL]
            lines.append("**Industrial protease candidates:**")
            lines.append("")
            lines.append(_df_to_md(ind[["protein_id", "enzyme_family", "candidate_category"]]))

    # --- V2 refinement: per-protein safety flags (VFDB / AMR / BGC) --------------
    if "per_protein_safety_flag" in candidate_table.columns:
        flagged = candidate_table[
            candidate_table["per_protein_safety_flag"] == C.PROT_SAFETY_FLAGGED
        ]
        if not flagged.empty:
            n_vfdb = int((flagged.get("vfdb_flag") == C.PROT_SAFETY_VFDB_FLAG).sum()) if "vfdb_flag" in flagged else 0
            n_amr = int((flagged.get("amr_flag") == C.PROT_SAFETY_AMR_FLAG).sum()) if "amr_flag" in flagged else 0
            n_bgc = int((flagged.get("bgc_flag") == C.PROT_SAFETY_BGC_FLAG).sum()) if "bgc_flag" in flagged else 0
            lines.append("## Per-protein safety flags (V2)")
            lines.append("")
            lines.append(
                "Candidate proteins linked to a per-protein safety signal — manual review "
                "required. A flag is NOT a virulence / resistance / toxicity claim (virulence "
                "factors and industrial enzymes share families; cluster membership is common). "
                "Absence of a flag is not an approval."
            )
            lines.append("")
            lines.append(f"- **VFDB-like hits**: {n_vfdb}")
            lines.append(f"- **AMR-marker (coordinate-mapped)**: {n_amr}")
            lines.append(f"- **Within BGC region (coordinate-mapped)**: {n_bgc}")
            lines.append("")
            lines.append(
                _df_to_md(flagged[["protein_id", "enzyme_class", "candidate_category", "per_protein_safety_detail"]])
            )

    # --- V2: per-candidate safety review verdict ---------------------------------
    if "candidate_safety_review" in candidates.columns:
        rev = candidates["candidate_safety_review"].value_counts().to_dict()
        if rev:
            lines.append("## Per-candidate safety review (V2)")
            lines.append("")
            lines.append(
                "Reviewer-facing verdict per candidate, combining the genome-level safety "
                "gate with per-protein flags. Orthogonal to `candidate_category` — it does "
                "not change enzyme classification."
            )
            lines.append("")
            for status, n in sorted(rev.items()):
                lines.append(f"- **{status}**: {n}")
            lines.append("")

    if safety_summary:
        lines.append("## V2 safety summary (optional layer)")
        lines.append("")
        for k, v in safety_summary.items():
            lines.append(f"- **{k}**: {v}")
        lines.append("")

    if benchmark_metrics:
        lines.append("## V2 benchmark validation (pipeline vs curated wet-lab data)")
        lines.append("")
        lines.append(
            "These metrics evaluate the *pipeline* against a small curated benchmark "
            "(positive category: "
            f"`{benchmark_metrics.get('positive_category')}`). They are NOT candidate scores. "
            "`unknown`-labelled entries are excluded."
        )
        lines.append("")
        for k in ["n_evaluated", "tp", "fp", "tn", "fn", "sensitivity", "precision", "specificity", "f1", "excluded_unknown", "not_in_candidate_table"]:
            if k in benchmark_metrics:
                lines.append(f"- **{k}**: {benchmark_metrics[k]}")
        lines.append("")

    lines.append("## Experimental validation suggestions")
    lines.append("")
    suggestions = _validation_suggestions(candidate_classes)
    lines.extend(suggestions if suggestions else ["- _(no in-scope enzyme classes detected)_"])
    lines.append("")

    lines.append("## Limitations")
    lines.append("")
    lines.append(C.LIMITATION_TEXT)
    lines.append("")

    if provenance:
        lines.append("## Methods & reproducibility")
        lines.append("")
        for k, v in provenance.items():
            lines.append(f"- **{k}**: {v}")
        lines.append("")

    return "\n".join(lines)


_HTML_TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{title}</title>
<style>
body{{font-family:system-ui,Arial,sans-serif;margin:2rem;color:#1a1a1a;}}
h1{{border-bottom:2px solid #444;}} h2{{margin-top:1.6rem;color:#222;}}
table{{border-collapse:collapse;margin:0.5rem 0;font-size:0.9rem;}}
th,td{{border:1px solid #ccc;padding:4px 8px;text-align:left;}}
th{{background:#f0f0f0;}}
.limitation{{background:#fff6e5;border-left:4px solid #e0a800;padding:0.8rem;}}
code{{background:#f4f4f4;padding:1px 4px;}}
</style></head><body>
{body}
</body></html>
"""


def generate_html_report(markdown_body_html: str, title: str) -> str:
    return _HTML_TEMPLATE.format(title=_html.escape(title), body=markdown_body_html)


def _markdown_to_basic_html(md: str) -> str:
    """Minimal Markdown -> HTML conversion (no external dependency required).

    Uses the ``markdown`` package when available; otherwise falls back to a <pre> block so
    the report is still viewable. Table rendering is best handled by the installed lib.
    """
    try:
        import markdown as _md  # type: ignore

        return _md.markdown(md, extensions=["tables"])
    except Exception:
        return "<pre>" + _html.escape(md) + "</pre>"


def write_reports(
    output_dir: str,
    candidate_table: pd.DataFrame,
    organism: str,
    inputs_used: dict[str, Optional[str]],
    safety_summary: Optional[dict] = None,
    benchmark_metrics: Optional[dict] = None,
    provenance: Optional[dict] = None,
) -> dict[str, Path]:
    """Write ``candidate_table.csv``, ``candidate_report.md`` and ``candidate_report.html``.

    Returns a dict of the written paths.
    """
    out = ensure_dir(output_dir)
    csv_path = out / "candidate_table.csv"
    md_path = out / "candidate_report.md"
    html_path = out / "candidate_report.html"

    candidate_table.to_csv(csv_path, index=False)

    md = generate_markdown_report(
        candidate_table, organism, inputs_used, safety_summary, benchmark_metrics, provenance
    )
    md_path.write_text(md, encoding="utf-8")

    html_body = _markdown_to_basic_html(md)
    html = generate_html_report(html_body, f"{C.PROJECT_NAME} — {organism}")
    html_path.write_text(html, encoding="utf-8")

    return {"csv": csv_path, "markdown": md_path, "html": html_path}
