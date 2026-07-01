#!/usr/bin/env python3
"""Render a SafeBac candidate_table.csv into a clean PDF report.

Reusable for any genome result::

    python scripts/make_report_pdf.py \
        --candidate-table ~/safebac_test/multi/bamylo/safebac_out/candidate_table.csv \
        --organism "Bacillus amyloliquefaciens" --mode "license-free" \
        --proteins ~/safebac_test/multi/bamylo/ncbi/.../protein.faa \
        --gecco ~/safebac_test/multi/bamylo/gecco/*.clusters.tsv \
        --output ~/safebac_test/multi/bamylo/bamylo_report.pdf
"""

from __future__ import annotations

import argparse
import datetime as dt
import glob
import os
import sys

import pandas as pd
from reportlab.lib import colors
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import getSampleStyleSheet, ParagraphStyle
from reportlab.lib.units import cm
from reportlab.platypus import (
    SimpleDocTemplate, Paragraph, Spacer, Table, TableStyle, HRFlowable, Image,
)


def _make_funnel(t, png_path):
    """Draw the evidence-gating funnel (proteome -> extracellular candidates) as a PNG."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    fam = t["candidate_evidence_status"] == "family_supported"
    sec = t["signalp_status"] == "secretion_supported"
    mem = t["tm_status"] == "membrane_exclusion_passed"
    ext = t["candidate_category"] == "extracellular_industrial_candidate"
    stages = [
        ("Proteome (all proteins)", len(t)),
        ("Enzyme-family evidence", int(fam.sum())),
        ("+ Secretion signal", int((fam & sec).sum())),
        ("+ Membrane-excluded", int((fam & sec & mem).sum())),
        ("Extracellular industrial candidates", int(ext.sum())),
    ]
    labels = [f"{name}\n{n}" for name, n in stages]
    vals = [n for _, n in stages]
    maxv = max(vals) or 1
    colors_ = ["#95a5a6", "#5dade2", "#48c9b0", "#f5b041", "#27ae60"]

    fig, ax = plt.subplots(figsize=(7.2, 3.4))
    for i, (v, lab, col) in enumerate(zip(vals, labels, colors_)):
        w = v / maxv
        ax.barh(len(vals) - 1 - i, w, left=(1 - w) / 2, height=0.72, color=col, edgecolor="white")
        ax.text(0.5, len(vals) - 1 - i, lab, ha="center", va="center", fontsize=8.5,
                color="white" if i != 0 else "#2c3e50", fontweight="bold")
    ax.set_xlim(0, 1); ax.set_ylim(-0.5, len(vals) - 0.5)
    ax.axis("off")
    ax.set_title("Evidence-gating funnel", fontsize=10, fontweight="bold", color="#2c3e50")
    fig.tight_layout()
    fig.savefig(png_path, dpi=130, bbox_inches="tight")
    plt.close(fig)
    return png_path

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from safebac import constants as C  # noqa: E402

PRIORITY = ["extracellular_industrial_candidate", "membrane_associated_warning",
            "manual_review", "enzyme_candidate_but_secretion_uncertain", "not_candidate"]


def _load_products(proteins_path):
    if not proteins_path:
        return {}
    from safebac.fasta_reader import read_fasta
    df = read_fasta(proteins_path, allow_duplicates=True)
    return {p: str(d).split("[")[0].strip() for p, d in zip(df["protein_id"], df["description"])}


def _tbl(data, styles, col_widths=None):
    t = Table(data, colWidths=col_widths, repeatRows=1)
    t.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#2c3e50")),
        ("TEXTCOLOR", (0, 0), (-1, 0), colors.white),
        ("FONTNAME", (0, 0), (-1, 0), "Helvetica-Bold"),
        ("FONTSIZE", (0, 0), (-1, -1), 7.5),
        ("ROWBACKGROUNDS", (0, 1), (-1, -1), [colors.white, colors.HexColor("#f2f4f6")]),
        ("GRID", (0, 0), (-1, -1), 0.4, colors.HexColor("#c8cdd2")),
        ("VALIGN", (0, 0), (-1, -1), "TOP"),
        ("TOPPADDING", (0, 0), (-1, -1), 2.5),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 2.5),
    ]))
    return t


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidate-table", required=True)
    ap.add_argument("--organism", required=True)
    ap.add_argument("--mode", default="")
    ap.add_argument("--proteins", default=None)
    ap.add_argument("--gecco", default=None)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    t = pd.read_csv(args.candidate_table).fillna("")
    products = _load_products(args.proteins)
    styles = getSampleStyleSheet()
    small = ParagraphStyle("small", parent=styles["Normal"], fontSize=8, leading=10)
    cell = ParagraphStyle("cell", parent=styles["Normal"], fontSize=7.5, leading=9)

    story = []
    story.append(Paragraph(f"{C.PROJECT_NAME} — Candidate Report", styles["Title"]))
    story.append(Paragraph(f"<b>Organism:</b> <i>{args.organism}</i>", styles["Normal"]))
    meta = f"Version {C.PROJECT_VERSION}"
    if args.mode:
        meta += f" &nbsp;|&nbsp; mode: {args.mode}"
    meta += f" &nbsp;|&nbsp; generated {dt.datetime.now():%Y-%m-%d %H:%M} &nbsp;|&nbsp; {len(t)} proteins analysed"
    story.append(Paragraph(meta, small))
    story.append(HRFlowable(width="100%", color=colors.HexColor("#2c3e50"), thickness=1.2, spaceAfter=8))

    # Plain-language summary
    ext_all = t[t["candidate_category"] == "extracellular_industrial_candidate"]
    plain_map = {"amylase": "amylase (starch)", "xylanase": "xylanase (xylan)",
                 "pectinase": "pectinase (pectin)", "protease": "protease (protein)",
                 "cellulase": "cellulase (cellulose)"}
    by_cls = ext_all["enzyme_class"].value_counts().to_dict()
    breakdown = ", ".join(f"{v} {plain_map.get(k, k)}" for k, v in by_cls.items()) or "none"
    story.append(Paragraph("In plain terms", styles["Heading2"]))
    story.append(Paragraph(
        f"Out of {len(t)} proteins, <b>{len(ext_all)}</b> look like secreted enzymes that "
        f"could be industrially useful (best candidates to test in the lab). By type: "
        f"{breakdown}. These are computational candidates for validation, not proof of activity.",
        small))
    story.append(Spacer(1, 8))

    # Funnel figure
    try:
        funnel_png = os.path.join(os.path.dirname(os.path.abspath(args.output)) or ".", "funnel.png")
        _make_funnel(t, funnel_png)
        story.append(Image(funnel_png, width=15 * cm, height=7.1 * cm))
        story.append(Spacer(1, 8))
    except Exception as e:  # pragma: no cover
        story.append(Paragraph(f"(funnel figure skipped: {e})", small))

    # Category summary
    counts = t["candidate_category"].value_counts().to_dict()
    story.append(Paragraph("Candidate category summary", styles["Heading2"]))
    rows = [["Category", "Count"]]
    for cat in PRIORITY:
        if cat in counts:
            rows.append([cat, str(counts[cat])])
    story.append(_tbl(rows, styles, col_widths=[11 * cm, 3 * cm]))
    if t.get("candidate_safety_review") is not None:
        gate = ", ".join(f"{k}={v}" for k, v in t[t["candidate_category"] != "not_candidate"]["candidate_safety_review"].value_counts().items())
        story.append(Spacer(1, 4))
        story.append(Paragraph(f"<b>Per-candidate safety review:</b> {gate or 'n/a'}", small))
    story.append(Spacer(1, 10))

    # Extracellular industrial candidates
    ext = t[t["candidate_category"] == "extracellular_industrial_candidate"].copy()
    story.append(Paragraph(f"Extracellular industrial enzyme candidates ({len(ext)})", styles["Heading2"]))
    n_known = int((ext.get("novelty_category") == "known_like").sum()) if "novelty_category" in ext else 0
    story.append(Paragraph(
        "Enzyme-family + secretion + membrane-exclusion + substrate match supported. "
        f"<b>Ev.</b> = independent evidence lines (of 6); <b>Nov</b> = sequence novelty "
        f"(&lsquo;known&rsquo; = clusters with a characterized reference enzyme, highest confidence — "
        f"{n_known} here). Candidates for experimental validation, not proof of activity.", small))
    story.append(Spacer(1, 4))
    _nov_short = {"known_like": "known", "divergent_but_family_supported": "divergent",
                  "unknown_manual_review": "unknown", "novelty_not_evaluated": "—"}
    header = ["Conf", "Ev.", "Nov", "Protein", "Class", "Family", "Substrate", "Product"]
    rows = [header]
    for _, r in ext.iterrows():
        prod = products.get(str(r["protein_id"]), "")[:36]
        rows.append([
            Paragraph(str(r.get("confidence_tier", "")).upper()[:4], cell),
            Paragraph(str(r.get("evidence_support", "")), cell),
            Paragraph(_nov_short.get(str(r.get("novelty_category", "")), ""), cell),
            Paragraph(str(r["protein_id"]), cell),
            Paragraph(str(r["enzyme_class"]), cell),
            Paragraph(str(r["enzyme_family"]), cell),
            Paragraph(str(r.get("predicted_substrate", "")), cell),
            Paragraph(prod, cell),
        ])
    story.append(_tbl(rows, styles, col_widths=[1.1*cm, 0.8*cm, 1.4*cm, 2.4*cm, 1.5*cm, 1.1*cm, 1.9*cm, 4.8*cm]))
    story.append(Spacer(1, 10))

    # Protease relevance triage
    if "protease_relevance" in t.columns:
        prot = t[t["protease_relevance"].astype(str) != ""]
        if not prot.empty:
            story.append(Paragraph("Protease relevance triage", styles["Heading2"]))
            rows = [["Relevance", "Count"]]
            for rel, n in prot["protease_relevance"].value_counts().items():
                rows.append([rel, str(n)])
            story.append(_tbl(rows, styles, col_widths=[11 * cm, 3 * cm]))
            story.append(Spacer(1, 10))

    # BGC (GECCO)
    gecco_path = args.gecco
    if gecco_path and "*" in gecco_path:
        hits = glob.glob(gecco_path)
        gecco_path = hits[0] if hits else None
    if gecco_path and os.path.exists(gecco_path):
        g = pd.read_csv(gecco_path, sep="\t").fillna("")
        story.append(Paragraph(f"Biosynthetic gene clusters — GECCO ({len(g)})", styles["Heading2"]))
        story.append(Paragraph("BGC = manual-review context signal, not a danger claim.", small))
        story.append(Spacer(1, 4))
        rows = [["Cluster", "Contig", "Start", "End", "Type"]]
        for _, r in g.iterrows():
            cid = str(r.get("cluster_id", r.get("bgc_id", "")))
            rows.append([cid[-24:], str(r.get("sequence_id", "")), str(r.get("start", "")),
                         str(r.get("end", "")), str(r.get("type", ""))])
        story.append(_tbl(rows, styles, col_widths=[5*cm, 4*cm, 2*cm, 2*cm, 3*cm]))
        story.append(Spacer(1, 10))

    # Limitations
    story.append(HRFlowable(width="100%", color=colors.HexColor("#c8cdd2"), thickness=0.6, spaceAfter=6))
    story.append(Paragraph("Limitations", styles["Heading3"]))
    story.append(Paragraph(C.LIMITATION_TEXT, small))

    doc = SimpleDocTemplate(args.output, pagesize=A4, title=f"{C.PROJECT_NAME} — {args.organism}",
                            leftMargin=1.6*cm, rightMargin=1.6*cm, topMargin=1.6*cm, bottomMargin=1.6*cm)
    doc.build(story)
    print(f"PDF written: {args.output}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
