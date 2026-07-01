#!/usr/bin/env python3
"""Minimal Streamlit front-end for SafeBac-EnzymeScout V1 (+ optional V2 safety).

Run with::

    streamlit run app.py

Uploaded files are written to a temporary directory and passed to the same
``run_pipeline`` function used by the CLI, so the logic is identical.
"""

from __future__ import annotations

import tempfile
from pathlib import Path

import pandas as pd
import streamlit as st

from run_pipeline import run_pipeline
from safebac import constants as C

st.set_page_config(page_title="SafeBac-EnzymeScout", layout="wide")
st.title("SafeBac-EnzymeScout")
st.caption(
    "Evidence-gated screening of secreted industrial enzyme candidates from Bacillus "
    "proteomes. No scores, no activity/safety claims — manual review over overclaiming."
)


def _save(upload, tmp: Path, name: str):
    if upload is None:
        return None
    p = tmp / name
    p.write_bytes(upload.getbuffer())
    return str(p)


with st.sidebar:
    st.header("Inputs")
    organism = st.text_input("Organism name", "Bacillus subtilis 168")
    fasta_u = st.file_uploader("Protein FASTA (required)", type=["faa", "fasta", "fa", "txt"])
    dbcan_u = st.file_uploader("dbCAN overview.tsv", type=["tsv", "txt"])
    merops_u = st.file_uploader("MEROPS hits TSV", type=["tsv", "txt"])
    signalp_u = st.file_uploader("SignalP prediction_results.txt", type=["txt", "tsv"])
    tm_u = st.file_uploader("DeepTMHMM .3line", type=["3line", "txt"])
    merops_thr = st.checkbox("Apply MEROPS thresholds (else manual review)", value=False)

    st.subheader("Optional V2 safety")
    target_sidestream = st.selectbox(
        "Target side-stream (filter)",
        ["(all)", "starch-rich waste", "protein-rich waste", "xylan-rich plant residue", "pectin-rich fruit waste"],
    )
    fastani_u = st.file_uploader("FastANI TSV", type=["tsv", "txt"])
    rgi_u = st.file_uploader("RGI TXT", type=["txt", "tsv"])
    vfdb_u = st.file_uploader("VFDB hits TSV", type=["tsv", "txt"])
    antismash_u = st.file_uploader("antiSMASH JSON", type=["json"])
    annotation_u = st.file_uploader("Genome annotation (GFF3/GenBank)", type=["gff", "gff3", "gbk", "gbff", "gb"])
    st.caption("Annotation enables RGI & antiSMASH per-protein (coordinate) linkage.")
    run = st.button("Run pipeline", type="primary")

if run:
    if fasta_u is None:
        st.error("A protein FASTA file is required.")
        st.stop()

    with tempfile.TemporaryDirectory() as td:
        tmp = Path(td)
        out_dir = tmp / "outputs"
        result = run_pipeline(
            fasta=_save(fasta_u, tmp, "proteins.faa"),
            dbcan=_save(dbcan_u, tmp, "overview.tsv"),
            merops=_save(merops_u, tmp, "merops_hits.tsv"),
            signalp=_save(signalp_u, tmp, "prediction_results.txt"),
            deeptmhmm=_save(tm_u, tmp, "topologies.3line"),
            organism=organism,
            output=str(out_dir),
            merops_thresholds=merops_thr,
            fastani=_save(fastani_u, tmp, "fastani.tsv"),
            rgi=_save(rgi_u, tmp, "rgi.txt"),
            vfdb=_save(vfdb_u, tmp, "vfdb_hits.tsv"),
            antismash=_save(antismash_u, tmp, "antismash.json"),
            annotation=_save(annotation_u, tmp, "genome.gff" if (annotation_u and annotation_u.name.lower().endswith(("gff", "gff3"))) else "genome.gbk"),
        )

        table: pd.DataFrame = result["candidate_table"]
        if target_sidestream != "(all)":
            table_view = table[table["matched_side_stream"] == target_sidestream]
        else:
            table_view = table

        st.subheader("Input summary")
        st.write({"proteins_analysed": len(table), "organism": organism})

        counts = table["candidate_category"].value_counts().to_dict()
        st.subheader("Candidate categories")
        st.bar_chart(pd.Series(counts))

        # Focus detail views on candidates (exclude not_candidate).
        cand_view = table_view[table_view["candidate_category"] != C.CAT_NOT_CANDIDATE]

        tabs = st.tabs(
            ["Enzyme candidates", "Secretion", "Membrane", "Side-stream",
             "Categories", "Protease triage", "Per-protein safety", "Safety gate"]
        )
        with tabs[0]:
            st.dataframe(cand_view[["protein_id", "enzyme_class", "enzyme_family", "candidate_evidence_status", "evidence_reason"]])
        with tabs[1]:
            st.dataframe(cand_view[["protein_id", "signalp_prediction", "signalp_status"]])
        with tabs[2]:
            st.dataframe(cand_view[["protein_id", "tm_status", "number_of_tm_regions"]])
        with tabs[3]:
            st.dataframe(cand_view[["protein_id", "enzyme_class", "matched_side_stream", "substrate_match_status"]])
        with tabs[4]:
            cols = ["protein_id", "enzyme_class", "candidate_category", "category_reason", "manual_review_flags"]
            if "candidate_safety_review" in cand_view.columns:
                cols.insert(3, "candidate_safety_review")
            st.dataframe(cand_view[cols])
        with tabs[5]:
            if "protease_relevance" in table.columns:
                prot = cand_view[cand_view["protease_relevance"].astype(str) != ""]
                st.caption("Protease candidates by MEROPS-clan relevance (triage, not a suitability claim).")
                st.dataframe(prot[["protein_id", "enzyme_family", "protease_relevance", "candidate_category"]])
            else:
                st.info("No protease evidence.")
        with tabs[6]:
            if "per_protein_safety_flag" in table.columns:
                st.caption("Per-protein VFDB / AMR / BGC flags = manual review, never a virulence/resistance claim.")
                st.dataframe(cand_view[["protein_id", "enzyme_class", "vfdb_flag", "amr_flag", "bgc_flag", "per_protein_safety_detail"]])
            else:
                st.info("No per-protein safety layer provided.")
        with tabs[7]:
            if result["safety_summary"]:
                st.json(result["safety_summary"])
            else:
                st.info("No V2 safety inputs provided — safety layer not evaluated.")
            if result.get("benchmark_metrics"):
                st.subheader("Benchmark validation")
                st.json(result["benchmark_metrics"])

        md = (out_dir / "candidate_report.md").read_text(encoding="utf-8")
        st.download_button("Download CSV", table.to_csv(index=False), "candidate_table.csv", "text/csv")
        st.download_button("Download Markdown report", md, "candidate_report.md", "text/markdown")

        st.warning(C.LIMITATION_TEXT)
else:
    st.info("Upload at least a protein FASTA in the sidebar, then click **Run pipeline**.")
