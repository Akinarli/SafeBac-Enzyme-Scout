# SafeBac-EnzymeScout

**An evidence-gated bioinformatics pipeline for identifying secreted industrial enzyme
candidates from *Bacillus* proteomes.**

SafeBac-EnzymeScout takes a *Bacillus* protein FASTA and the outputs of standard
bioinformatics tools, then organises the evidence and assigns conservative,
deterministic candidate categories. It is a **pre-wet-lab evidence-organisation and
decision-support pipeline**.

> It does **not** prove enzyme activity, industrial performance, or strain safety.
> It uses **no arbitrary scores** and prefers *manual review* over overclaiming.

---

## What it does (V1)

Given the outputs of external tools, SafeBac integrates five evidence layers:

| Layer | Tool | Module |
|-------|------|--------|
| Enzyme family (CAZyme) | dbCAN (`overview.tsv`) | `safebac/dbcan_parser.py` |
| Protease family | MEROPS / DIAMOND (`merops_hits.tsv`) | `safebac/merops_parser.py` |
| Secretion signal | SignalP 6.0 (`prediction_results.txt`) — **optional** | `safebac/signalp_parser.py` |
| Membrane topology | DeepTMHMM (`predicted_topologies.3line`) | `safebac/deeptmhmm_parser.py` |
| Side-stream match | rule table | `safebac/substrate_mapper.py` |

…and assigns each protein one **candidate category** with this conservative priority
(warnings override optimistic categories):

```
membrane_associated_warning
  > manual_review
  > enzyme_candidate_but_secretion_uncertain
  > extracellular_industrial_candidate
  > not_candidate
```

Target enzyme classes (V1): **amylase (GH13), xylanase (GH10/GH11), pectinase
(GH28/PL1/CE8), protease (MEROPS clans)** → mapped to starch / xylan / pectin /
protein-rich agro-food side-streams.

---

## Install

```bash
# inside the `safebac` conda environment
pip install -r requirements.txt
# or, as an editable package (provides the `safebac` console script)
pip install -e .
```

## Turnkey: analyse any Bacillus by name or accession

One command runs the whole toolchain end-to-end and produces a candidate report — no
manual intermediate steps:

```bash
python scripts/analyze_genome.py --taxon "Bacillus amyloliquefaciens" --name bamylo
# or by accession:
python scripts/analyze_genome.py --accession GCF_000196735.1 --name bamylo
```

It downloads the genome from NCBI (`datasets`), then runs, across the project's conda
envs: **dbCAN** (CAZymes) → **MEROPS** (proteases) → identifies candidates → **DeepTMHMM**
(membrane + secretion, on candidates only, BioLib cloud) → **FastANI / RGI / VFDB / GECCO**
(V2 safety) → SafeBac categorisation → `safebac_out/candidate_report.md` + `.csv` + `.html`.

**License-free by default** (see the SignalP note below): SignalP6 is **off** unless
`--with-signalp` is passed. **GECCO** is the default BGC tool (~seconds); pass
`--with-antismash` for the slower antiSMASH standard. Every step is **resumable** — a
completed step is skipped on re-run. Typical wall-time ≈ **15 min** per ~4000-protein
genome (dbCAN + DeepTMHMM dominate).

Render any result as a PDF:

```bash
python scripts/make_report_pdf.py \
  --candidate-table ~/safebac_test/multi/bamylo/safebac_out/candidate_table.csv \
  --organism "Bacillus amyloliquefaciens" --mode "license-free" \
  --output bamylo_report.pdf
```

## Run the V1 CLI

```bash
python run_pipeline.py \
  --fasta examples/example_proteins.faa \
  --dbcan examples/example_dbcan_overview.tsv \
  --merops examples/example_merops_hits.tsv \
  --signalp examples/example_signalp_prediction_results.txt \
  --deeptmhmm examples/example_deeptmhmm_topologies.3line \
  --organism "Bacillus subtilis 168" \
  --merops-thresholds \
  --output outputs/
```

On a real proteome, point the flags at your own paths, e.g.
`--fasta ~/safebac_test/bsubtilis/proteins_clean.faa` etc.

> **SignalP is optional (licensed software).** If `--signalp` output is supplied it is
> used verbatim (most accurate; distinguishes Sec/SPI from LIPO/TAT/etc). If it is omitted,
> secretion is derived from **DeepTMHMM's `SP` class** (free, no license): a signal peptide
> is recorded as `secretion_supported` with the prediction string `DeepTMHMM:SP` to flag
> that the pathway type is **unresolved** (DeepTMHMM detects a signal at SignalP-comparable
> recall but can't separate Sec/SPI from lipoprotein/Tat — a few membrane-anchored
> lipoproteins may be included; all are validation candidates). **Invariant:** when SignalP
> is provided the result is unchanged — the DeepTMHMM fallback only runs when SignalP is
> absent (verified: B. subtilis 168 = 29 extracellular candidates with SignalP;
> B. amyloliquefaciens = 34 via the DeepTMHMM fallback, correctly recovering its secreted
> α-amylase, xylanase XynA, PL1 pectate lyases and S8/M4 proteases).

> **MEROPS note:** by default a raw DIAMOND hit is reported as
> `merops_hit_detected_manual_review` and routed to *manual review*. Pass
> `--merops-thresholds` to treat hits passing the configured cut-offs
> (`configs/enzyme_rules.yaml`) as `family_supported`.

Outputs land in `outputs/`:
- `candidate_table.csv` — the full per-protein evidence + category table
- `candidate_report.md` — human-readable Markdown report
- `candidate_report.html` — HTML version

### Optional V2 safety flags

```bash
  --fastani  examples/example_fastani.tsv \
  --rgi      examples/example_rgi.txt \
  --vfdb     examples/example_vfdb_hits.tsv \
  --gecco    examples/example_gecco_clusters.tsv \   # fast BGC (default); or --antismash for the standard
  --antismash examples/example_antismash_summary.json \
  --annotation path/to/genomic.gff \   # GFF3/GenBank: enables RGI & antiSMASH/GECCO per-protein mapping
  --benchmark data/wetlab_benchmark.csv  # pipeline validation metrics
```

The BGC layer accepts either **`--gecco`** (GECCO `clusters.tsv`, fast, default in the
turnkey script) or **`--antismash`** (dir/JSON, the slower standard); if both are given
GECCO wins.

The V2 layer emits only conservative warnings
(`no_major_warning_detected` / `warning_manual_review` / `hold_due_to_major_flag` /
`not_evaluated`) — **never** a safety score and never a "safe"/"pathogenic" claim.

## Run the Streamlit app

```bash
streamlit run app.py
```

Upload the example files in the sidebar and click **Run pipeline**.

## Tests

```bash
pytest
```

---

## Scientific guardrails

This project deliberately encodes the rules in `safebac/constants.py`:

- **No arbitrary numeric scores or weights.** V1 uses evidence statuses and categories.
- **Missing evidence ≠ negative evidence.** A missing tool output becomes
  `*_not_evaluated`, never a negative or positive result.
- **Conservative language only.** "supported", "warning", "manual review",
  "candidate for experimental validation", "no major warning detected in analyzed layers".
- **No activity / safety / regulatory claims.** Every report carries the mandatory
  limitation statement.

### Mandatory limitation

> SafeBac-EnzymeScout is a genome/proteome-level candidate screening tool. It does not
> validate enzyme activity, expression level, secretion efficiency, industrial yield,
> strain safety, or regulatory suitability. Experimental validation is required.

### Experimental validation suggestions

| Enzyme class | Suggested assay |
|--------------|-----------------|
| amylase | culture supernatant starch assay |
| protease | casein or skim milk assay |
| xylanase | xylan-based reducing sugar assay |
| pectinase | pectin / polygalacturonic acid assay |

---

## Repository layout

```
safebac/            core package (parsers, classifier, evidence model, report)
  safety/           V2 safety parsers + gate (conservative warnings only)
  ml/               V3 modeling (implemented, data-gated; features/calibration/conformal/novelty)
configs/            YAML configuration (paths, enzyme/substrate/safety rules)
data/               curated rule CSVs
  safety/genome_coords.py   RGI/antiSMASH/GECCO coordinate → protein mapping
  safety/gecco_parser.py    fast BGC (GECCO) adapter
examples/           synthetic example inputs + expected report
tests/              pytest suite
scripts/            turnkey orchestrator (analyze_genome.py), DeepTMHMM batch runner,
                    MMseqs novelty runner, PDF report generator (make_report_pdf.py)
run_pipeline.py     CLI runner (single genome, pre-computed tool outputs)
run_v3.py           V3 modeling runner (gated; safebac-ml env)
app.py              Streamlit app
```

## Roadmap

- **V1 (this release):** evidence-gated MVP — parsers, classification, side-stream
  mapping, deterministic categories, reports, CLI, app, tests.
- **V2 (in progress):** genome-level safety pre-screening (FastANI taxonomy, RGI/CARD AMR,
  VFDB virulence, **GECCO** (default) or **antiSMASH** BGC) as hard-gates/warnings.
  Implemented refinements:
  - **Protease relevance triage** (`safebac/protease_filter.py`, `data/protease_relevance_rules.csv`):
    labels each protease candidate `industrial_protease_candidate` /
    `housekeeping_peptidase_manual_review` / `other_peptidase_manual_review` from its
    MEROPS clan, separating secreted industrial proteases (S8/M4/S1) from cell-wall /
    PBP / autolysin housekeeping peptidases. Adds `protease_relevance` to the table.
  - **Per-protein safety linkage** (`safebac/safety/per_protein_safety.py`,
    `safebac/safety/genome_coords.py`): three layers are attached to individual candidates:
    - **VFDB** virulence-factor homology (DIAMOND `qseqid` = protein id, direct join);
    - **RGI/CARD AMR** markers, mapped by genome coordinates (RGI ORF interval → RefSeq
      protein) since RGI ORF ids are gene-caller coordinates, not accessions;
    - **antiSMASH BGC** membership (candidate proteins falling inside a cluster region,
      also coordinate-mapped).

    These need a genome annotation (`--annotation`, GFF3 or GenBank) to build the
    `protein_id → (contig,start,end)` map. Columns added: `vfdb_flag`, `amr_flag`,
    `bgc_flag`, and an overall `per_protein_safety_flag` (`flagged_manual_review`). A flag
    means *manual review*, never a virulence/resistance/toxicity claim — virulence factors
    and industrial enzymes share families and clusters, so hits are expected and must be
    triaged by a human. Absence of a flag is not an approval.
  - **Per-candidate safety review** (`safebac/safety/safety_gate.py::per_candidate_safety_review`):
    a reviewer-facing `candidate_safety_review` verdict per candidate that combines the
    genome gate with per-protein flags — a genome-level *HOLD* (Bacillus cereus group)
    propagates to all candidates, a per-protein flag yields `warning_manual_review`, and a
    clean candidate yields `no_major_warning_detected`. It is orthogonal to
    `candidate_category` (does not change enzyme classification). The Markdown report's
    detail tables focus on the candidate proteins; the full per-protein table (all
    proteins, all columns) is always written to `candidate_table.csv`.
  - **Curated wet-lab benchmark** (`data/wetlab_benchmark.csv`, `--benchmark` flag):
    pipeline validation metrics (sensitivity/precision/F1) computed against curated,
    referenced entries. `unknown` labels are excluded, never coerced to 0. Metrics
    evaluate the pipeline, not candidates.
- **V3 (implemented, data-gated):** interpretable **calibrated** model + uncertainty +
  novelty, in the `safebac-ml` env (scikit-learn / MAPIE / scikit-optimize). Run with
  `conda run -n safebac-ml python run_v3.py --candidate-table outputs/.../candidate_table.csv --benchmark data/wetlab_benchmark.csv --output outputs/.../v3`.
  - `safebac/ml/features.py` — binary evidence features + a **data-sufficiency gate**
    (`V3_MIN_TOTAL_LABELS`, `V3_MIN_PER_CLASS`). Below the floor, V3 refuses to train.
  - `safebac/ml/calibration.py` — logistic regression + `CalibratedClassifierCV`,
    calibration curve, Brier score, cross-validated ROC-AUC, learned (not invented)
    coefficients. **No probability is ever returned unless the benchmark passes the gate
    and the model is calibrated** (`predict_calibrated_probability` raises otherwise).
  - `safebac/ml/conformal.py` — MAPIE split-conformal prediction *sets*
    (`{active_candidate}`, `{active_candidate, manual_review}`, `{uncertain}`), gated.
  - `safebac/ml/mmseqs_novelty.py` (+ `scripts/run_mmseqs_novelty.py`) — MMseqs2
    similarity/novelty: `known_like` / `divergent_but_family_supported` /
    `unknown_manual_review` vs reference characterized enzymes. No novelty score. This
    layer runs on real data without any calibrated probability.
  - `safebac/ml/active_learning.py` — uncertainty sampling (needs a calibrated model) and
    Bayesian optimization (scikit-optimize EI) over assay conditions (needs **real
    measured** observations; refuses to invent data).

  > With the current 11-entry curated benchmark the sufficiency gate **correctly refuses**
  > to calibrate (`insufficient_data_model_not_calibrated`) — the model/probability path
  > stays closed until enough real wet-lab data is curated. Only the MMseqs2 novelty layer
  > produces output today.

See `START_PROMPT.md` for the full design specification.

## License

MIT.
