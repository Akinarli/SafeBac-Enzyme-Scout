#!/usr/bin/env python3
"""SafeBac-EnzymeScout V1 (+ optional V2 safety) command-line runner.

Example (V1)::

    python run_pipeline.py \
      --fasta ~/safebac_test/bsubtilis/proteins_clean.faa \
      --dbcan ~/safebac_test/bsubtilis/dbcan_out/overview.tsv \
      --merops ~/safebac_test/bsubtilis/merops_hits.tsv \
      --signalp ~/safebac_test/bsubtilis/signalp6_out_full_clean/prediction_results.txt \
      --deeptmhmm ~/safebac_test/bsubtilis/biolib_results/predicted_topologies.3line \
      --organism "Bacillus subtilis 168" \
      --output outputs/

Optional V2 safety flags: --fastani --rgi --vfdb --antismash
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

import pandas as pd
import typer
from rich.console import Console

from safebac import constants as C
from safebac.deeptmhmm_parser import parse_deeptmhmm_topologies
from safebac.dbcan_parser import parse_dbcan_overview
from safebac.enzyme_classifier import classify_enzymes, load_enzyme_rules
from safebac.evidence_model import assign_candidate_categories
from safebac.fasta_reader import read_fasta
from safebac.merops_parser import parse_merops_hits
from safebac.protease_filter import annotate_protease_relevance, load_protease_rules
from safebac.report_generator import build_candidate_table, write_reports
from safebac.safety.antismash_parser import parse_antismash, parse_antismash_regions, map_proteins_to_bgc
from safebac.safety.fastani_parser import parse_fastani
from safebac.safety.gecco_parser import gecco_regions_summary, parse_gecco_clusters
from safebac.safety.genome_coords import load_protein_coords
from safebac.safety.per_protein_safety import annotate_protein_safety
from safebac.safety.rgi_parser import parse_rgi, parse_rgi_per_protein
from safebac.safety.safety_gate import combine_safety
from safebac.safety.vfdb_parser import parse_vfdb, parse_vfdb_per_protein
from safebac.signalp_parser import derive_secretion_from_deeptmhmm, flag_lipoproteins, parse_signalp_results
from safebac.substrate_mapper import load_substrate_rules, map_substrates

app = typer.Typer(add_completion=False, help="SafeBac-EnzymeScout evidence-gated pipeline.")
console = Console()

_REPO_ROOT = Path(__file__).resolve().parent
_DEFAULT_ENZYME_RULES = _REPO_ROOT / "data" / "enzyme_family_rules.csv"
_DEFAULT_SUBSTRATE_RULES = _REPO_ROOT / "data" / "substrate_rules.csv"
_DEFAULT_PROTEASE_RULES = _REPO_ROOT / "data" / "protease_relevance_rules.csv"


def run_pipeline(
    fasta: str,
    dbcan: Optional[str] = None,
    merops: Optional[str] = None,
    signalp: Optional[str] = None,
    deeptmhmm: Optional[str] = None,
    organism: str = "unspecified organism",
    output: str = "outputs/",
    enzyme_rules: str | Path = _DEFAULT_ENZYME_RULES,
    substrate_rules: str | Path = _DEFAULT_SUBSTRATE_RULES,
    protease_rules: str | Path = _DEFAULT_PROTEASE_RULES,
    merops_thresholds: bool = False,
    fastani: Optional[str] = None,
    rgi: Optional[str] = None,
    vfdb: Optional[str] = None,
    antismash: Optional[str] = None,
    gecco: Optional[str] = None,
    annotation: Optional[str] = None,
    benchmark: Optional[str] = None,
    novelty: Optional[str] = None,
) -> dict:
    """Run the full V1 (+ optional V2) pipeline. Returns a result dict.

    This function is import-friendly so the Streamlit app and tests can reuse it.
    """
    protein_df = read_fasta(fasta)
    dbcan_df = parse_dbcan_overview(dbcan)
    merops_df = parse_merops_hits(merops, thresholds_enabled=merops_thresholds)
    signalp_df = parse_signalp_results(signalp)
    tm_df = parse_deeptmhmm_topologies(deeptmhmm)

    # Secretion fallback: ONLY when SignalP is not provided. When SignalP output exists it
    # is used verbatim, so results are unchanged. Without it, derive a conservative
    # secretion signal from DeepTMHMM's SP class (never auto-promotes to secretion_supported).
    secretion_source = "signalp"
    if signalp_df.empty and not tm_df.empty:
        signalp_df = derive_secretion_from_deeptmhmm(tm_df)
        if not signalp_df.empty:
            secretion_source = "deeptmhmm_fallback"
            # Demote DeepTMHMM 'SP' calls that carry a lipobox (membrane-anchored lipoproteins).
            signalp_df = flag_lipoproteins(signalp_df, protein_df)

    rules_df = load_enzyme_rules(enzyme_rules)
    substrate_rules_df = load_substrate_rules(substrate_rules)

    classified = classify_enzymes(protein_df, dbcan_df, merops_df, rules_df)
    substrate_df = map_substrates(classified, substrate_rules_df)
    categories_df = assign_candidate_categories(classified, signalp_df, tm_df, substrate_df)

    candidate_table = build_candidate_table(
        classified, signalp_df, tm_df, substrate_df, categories_df
    )

    # --- V2 refinement: protease relevance (industrial vs housekeeping) ----------
    protease_rel = annotate_protease_relevance(merops_df, load_protease_rules(protease_rules))
    if not protease_rel.empty:
        candidate_table = candidate_table.merge(protease_rel, on="protein_id", how="left")
    else:
        candidate_table["protease_relevance"] = ""
        candidate_table["protease_relevance_reason"] = ""
    candidate_table["protease_relevance"] = candidate_table["protease_relevance"].fillna("")
    candidate_table["protease_relevance_reason"] = candidate_table["protease_relevance_reason"].fillna("")

    # --- V2 refinement: per-protein safety linkage (VFDB direct; AMR/BGC by coords) --
    coords_df = load_protein_coords(annotation) if annotation else None
    vfdb_per_protein = parse_vfdb_per_protein(vfdb)
    amr_per_protein = parse_rgi_per_protein(rgi, coords_df) if (rgi and coords_df is not None) else None

    # BGC region source: GECCO (fast) takes precedence over antiSMASH (standard) if both given.
    if gecco:
        bgc_regions = parse_gecco_clusters(gecco)
    elif antismash:
        bgc_regions = parse_antismash_regions(antismash)
    else:
        bgc_regions = None
    bgc_per_protein = (
        map_proteins_to_bgc(coords_df, bgc_regions)
        if (bgc_regions is not None and not bgc_regions.empty and coords_df is not None)
        else None
    )
    per_protein_safety = annotate_protein_safety(
        candidate_table["protein_id"], vfdb_per_protein, amr_per_protein, bgc_per_protein
    )
    candidate_table = candidate_table.merge(per_protein_safety, on="protein_id", how="left")

    # --- V3 refinement: MMseqs sequence-novelty (known-like vs divergent), if provided ---
    if novelty:
        nov = pd.read_csv(novelty)[["protein_id", "novelty_category"]]
        # Drop any placeholder column first to avoid a _x/_y merge collision.
        candidate_table = candidate_table.drop(columns=["novelty_category"], errors="ignore")
        candidate_table = candidate_table.merge(nov, on="protein_id", how="left")
    candidate_table["novelty_category"] = (
        candidate_table.get("novelty_category", pd.Series(index=candidate_table.index, dtype=object))
        .fillna(C.NOVELTY_NOT_EVALUATED)
    )

    # Optional V2 safety layer (genome-level gate).
    safety_summary: Optional[dict] = None
    if any([fastani, rgi, vfdb, antismash, gecco]):
        bgc_summary_df = (
            gecco_regions_summary(bgc_regions) if gecco else parse_antismash(antismash)
        )
        safety_summary = combine_safety(
            fastani_df=parse_fastani(fastani),
            rgi_df=parse_rgi(rgi),
            vfdb_df=parse_vfdb(vfdb),
            antismash_df=bgc_summary_df,
        )

    # Per-candidate safety review: combine the genome gate with per-protein flags.
    from safebac.safety.safety_gate import per_candidate_safety_review

    genome_gate = safety_summary.get("overall_gate") if safety_summary else None
    candidate_table["candidate_safety_review"] = per_candidate_safety_review(
        candidate_table, genome_gate
    )

    # Transparent evidence-based ranking (no fabricated score): count supporting lines,
    # then sort candidates by category priority and evidence support so a wet-lab sees the
    # strongest candidates first. not_candidate rows keep evidence_support = 0.
    from safebac.report_generator import compute_evidence_support, confidence_tier

    candidate_table["evidence_support"] = candidate_table.apply(compute_evidence_support, axis=1)
    candidate_table["confidence_tier"] = candidate_table.apply(confidence_tier, axis=1)
    candidate_table["_prio"] = candidate_table["candidate_category"].map(
        lambda c: C.CATEGORY_PRIORITY.get(c, 99)
    )
    # extracellular first among candidates, then most evidence; not_candidate sinks to the end.
    candidate_table["_is_cand"] = candidate_table["candidate_category"] != C.CAT_NOT_CANDIDATE
    candidate_table = candidate_table.sort_values(
        ["_is_cand", "evidence_support", "_prio", "protein_id"],
        ascending=[False, False, True, True],
    ).drop(columns=["_prio", "_is_cand"]).reset_index(drop=True)

    # Optional benchmark validation (V2): evaluate the pipeline against curated wet-lab data.
    benchmark_metrics: Optional[dict] = None
    if benchmark:
        from safebac.ml.benchmark_schema import load_benchmark
        from safebac.ml.validation_metrics import evaluate_pipeline_against_benchmark

        bench_df = load_benchmark(benchmark)
        benchmark_metrics = evaluate_pipeline_against_benchmark(bench_df, candidate_table)

    inputs_used = {
        "fasta": fasta,
        "dbcan": dbcan,
        "merops": merops,
        "signalp": signalp,
        "deeptmhmm": deeptmhmm,
        "fastani": fastani,
        "rgi": rgi,
        "vfdb": vfdb,
        "antismash": antismash,
        "gecco": gecco,
        "annotation": annotation,
        "benchmark": benchmark,
        "novelty": novelty,
    }

    # Provenance for reproducibility (recorded in the report's Methods section).
    import datetime as _dt
    import platform as _plat
    from safebac import __version__ as _ver

    provenance = {
        "safebac_version": _ver,
        "generated": _dt.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        "python": _plat.python_version(),
        "secretion_source": secretion_source,
        "bgc_source": "gecco" if gecco else ("antismash" if antismash else "none"),
        "merops_thresholds": merops_thresholds,
        "params": f"dbcan_min_tool_consensus=2; multipass_tm_threshold={C.MULTIPASS_TM_THRESHOLD}",
        "inputs_provided": ", ".join(k for k, v in inputs_used.items() if v) or "fasta only",
    }

    paths = write_reports(
        output, candidate_table, organism, inputs_used, safety_summary, benchmark_metrics, provenance
    )

    return {
        "protein_df": protein_df,
        "candidate_table": candidate_table,
        "categories_df": categories_df,
        "safety_summary": safety_summary,
        "benchmark_metrics": benchmark_metrics,
        "secretion_source": secretion_source,
        "paths": paths,
    }


@app.command()
def main(
    fasta: str = typer.Option(..., "--fasta", help="Protein FASTA (required)."),
    dbcan: Optional[str] = typer.Option(None, "--dbcan", help="dbCAN overview.tsv."),
    merops: Optional[str] = typer.Option(None, "--merops", help="MEROPS DIAMOND hits TSV."),
    signalp: Optional[str] = typer.Option(None, "--signalp", help="SignalP6 prediction_results.txt."),
    deeptmhmm: Optional[str] = typer.Option(None, "--deeptmhmm", help="DeepTMHMM .3line."),
    organism: str = typer.Option("unspecified organism", "--organism"),
    output: str = typer.Option("outputs/", "--output"),
    merops_thresholds: bool = typer.Option(
        False, "--merops-thresholds/--no-merops-thresholds",
        help="Treat MEROPS hits passing config thresholds as family_supported (default off: manual review).",
    ),
    fastani: Optional[str] = typer.Option(None, "--fastani", help="(V2) FastANI TSV."),
    rgi: Optional[str] = typer.Option(None, "--rgi", help="(V2) RGI/CARD TXT."),
    vfdb: Optional[str] = typer.Option(None, "--vfdb", help="(V2) VFDB DIAMOND hits TSV."),
    antismash: Optional[str] = typer.Option(None, "--antismash", help="(V2) antiSMASH dir/JSON."),
    gecco: Optional[str] = typer.Option(None, "--gecco", help="(V2) GECCO clusters.tsv (fast BGC alternative to antiSMASH)."),
    annotation: Optional[str] = typer.Option(None, "--annotation", help="(V2) genome GFF3/GenBank for RGI & antiSMASH/GECCO per-protein coordinate mapping."),
    benchmark: Optional[str] = typer.Option(None, "--benchmark", help="(V2) curated wet-lab benchmark CSV for pipeline validation."),
) -> None:
    """Run the V1 (+ optional V2) candidate screening pipeline."""
    console.rule(f"[bold]{C.PROJECT_NAME} {C.PROJECT_VERSION}")
    result = run_pipeline(
        fasta=fasta,
        dbcan=dbcan,
        merops=merops,
        signalp=signalp,
        deeptmhmm=deeptmhmm,
        organism=organism,
        output=output,
        merops_thresholds=merops_thresholds,
        fastani=fastani,
        rgi=rgi,
        vfdb=vfdb,
        antismash=antismash,
        gecco=gecco,
        annotation=annotation,
        benchmark=benchmark,
    )

    table = result["candidate_table"]
    counts = table["candidate_category"].value_counts().to_dict()
    console.print(f"[green]Analysed {len(table)} proteins for organism:[/] {organism}")
    for cat in sorted(counts, key=lambda c: C.CATEGORY_PRIORITY.get(c, 99)):
        console.print(f"  • {cat}: {counts[cat]}")
    if "protease_relevance" in table.columns:
        prot = table[table["protease_relevance"] != ""]["protease_relevance"].value_counts().to_dict()
        if prot:
            console.print("[blue]Protease relevance:[/] " + ", ".join(f"{k}={v}" for k, v in prot.items()))
    if "per_protein_safety_flag" in table.columns:
        flagged = int((table["per_protein_safety_flag"] == C.PROT_SAFETY_FLAGGED).sum())
        if flagged:
            console.print(f"[red]Per-protein safety flags (manual review):[/] {flagged}")
    if result["safety_summary"]:
        console.print(f"[yellow]V2 safety gate (genome):[/] {result['safety_summary'].get('overall_gate')}")
    if "candidate_safety_review" in table.columns:
        cand = table[table["candidate_category"] != C.CAT_NOT_CANDIDATE]
        rev = cand["candidate_safety_review"].value_counts().to_dict()
        if rev:
            console.print("[yellow]Per-candidate safety review:[/] " + ", ".join(f"{k}={v}" for k, v in rev.items()))
    if result.get("benchmark_metrics"):
        m = result["benchmark_metrics"]
        console.print(
            f"[magenta]Benchmark (n={m['n_evaluated']}):[/] "
            f"sensitivity={m['sensitivity']} precision={m['precision']} f1={m['f1']}"
        )
    for kind, p in result["paths"].items():
        console.print(f"[cyan]{kind}:[/] {p}")
    console.print(f"[dim]{C.LIMITATION_TEXT}[/]")


if __name__ == "__main__":
    app()
