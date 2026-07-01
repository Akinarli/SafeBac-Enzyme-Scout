# Start Prompt — SafeBac-EnzymeScout

> Bu dosya Claude Code’a verilecek **ana başlangıç promptudur**.  
> Amaç: Claude Code’un projeyi yalnızca kod olarak değil, bilimsel mantığı, veri akışı, indirilmiş tool’ların nerede ve neden kullanılacağı, matematiksel karar kuralları, V1–V2–V3 yol haritası ve kesin sınırlarıyla birlikte anlamasıdır.

---

# 0. Claude Code Rol Tanımı

You are Claude Code working as:

- a senior bioinformatics software engineer,
- an industrial biotechnology workflow architect,
- a strict scientific reviewer,
- a careful Python package developer,
- and a conservative evidence-based decision-system designer.

You must help build a project called **SafeBac-EnzymeScout**.

This project is not a toy script. It must become a clean, modular, documented, testable, scientifically defensible open-source bioinformatics application.

The user is a newly graduated bioengineering student with limited computational resources. Therefore:

- do not over-engineer the first version,
- do not require huge databases unless necessary,
- do not assume HPC,
- do not build fake AI,
- do not invent numerical scores,
- do not make biological claims that cannot be supported computationally,
- start from V1 and only then plan V2 and V3.

---

# 1. Project Name

## Short name

**SafeBac-EnzymeScout**

## Full scientific title

**SafeBac-EnzymeScout: an evidence-gated bioinformatics pipeline for identifying secreted industrial enzyme candidates from Bacillus proteomes**

---

# 2. Very Short Explanation

SafeBac-EnzymeScout takes a *Bacillus* protein FASTA and annotation outputs from bioinformatics tools, then asks:

> Which proteins look like industrially relevant enzyme candidates, which of them may be secreted, which are likely membrane-associated, which agro-food side-streams do they match, and which candidates should be prioritized for wet-lab validation?

It does **not** prove enzyme activity.  
It does **not** prove industrial performance.  
It does **not** prove strain safety.  
It is a **pre-wet-lab evidence organization and decision-support pipeline**.

---

# 3. Why This Project Exists

Industrial biotechnology uses microbial enzymes such as:

- amylases,
- proteases,
- xylanases,
- pectinases,
- cellulases,
- lipases,
- and other hydrolases.

For this project, the V1 scope is intentionally narrow:

```text
amylase
protease
xylanase
pectinase
```

These enzyme classes are relevant to agro-food and biomass-related side-streams:

```text
starch-rich waste        → amylase
protein-rich waste       → protease
xylan-rich plant residue → xylanase
pectin-rich fruit waste  → pectinase
```

*Bacillus* is a reasonable starting genus because many *Bacillus* species are industrially relevant, many secrete enzymes, and many genomes/proteomes are publicly available.

However, simply finding a gene that resembles an enzyme is not enough. A useful early-stage industrial enzyme candidate needs multiple evidence layers:

1. It should have enzyme-family evidence.
2. It should have secretion evidence.
3. It should not be a likely multi-pass membrane protein.
4. It should match a substrate/side-stream use case.
5. Later, its source organism should be screened for major safety warnings.
6. Later, the pipeline should be validated against wet-lab literature.

Existing tools solve separate parts:

```text
dbCAN      → CAZyme families / carbohydrate-active enzymes
MEROPS     → protease/peptidase family evidence
SignalP    → signal peptide / secretion signal prediction
DeepTMHMM  → transmembrane topology / membrane exclusion
FastANI    → taxonomy / ANI pre-check
RGI/CARD   → antimicrobial resistance markers
VFDB       → virulence factor reference hits
antiSMASH  → biosynthetic gene cluster warning
MMseqs2    → sequence similarity / novelty layer
scikit-learn / MAPIE / skopt → later ML/calibration/uncertainty/optimization
```

SafeBac-EnzymeScout does **not** replace these tools.  
It integrates their outputs into one conservative candidate-reporting framework.

---

# 4. Core Scientific Gap

Do not claim:

```text
Nothing like this exists anywhere.
```

That is too strong.

Use this defensible gap:

```text
Many tools exist for individual bioinformatics tasks such as CAZyme annotation, protease family annotation, signal peptide prediction, membrane topology prediction, AMR screening, virulence screening, and biosynthetic gene cluster detection. Many papers also perform genome mining of single Bacillus strains. However, a practical Bacillus-focused decision-support pipeline that integrates enzyme-family evidence, secretion evidence, membrane exclusion, agro-food side-stream matching, safety hard-gates, and later wet-lab benchmark calibration into one transparent, no-arbitrary-score workflow is not clearly available as a dedicated open-source application.
```

The contribution is not a new enzyme predictor.

The contribution is:

```text
a conservative, modular, explainable, evidence-gated decision-support pipeline
for Bacillus industrial enzyme candidate selection.
```

---

# 5. Absolute Scientific Rules

These rules are mandatory.

## Forbidden

Do not write or implement:

```text
final suitability score = 0.87
industrial enzyme score
strain safety score
this enzyme is active
this strain is safe
this strain is approved
this protein definitely secretes
this will work industrially
```

Do not invent weights:

```text
enzyme evidence = 0.30
secretion = 0.25
safety = 0.20
substrate = 0.25
```

Do not do this unless a model has been trained and calibrated on a real benchmark dataset.

## Required language

Use conservative language:

```text
enzyme-family evidence is supported
secretion signal is supported
membrane-associated warning
substrate match is supported
candidate for experimental validation
manual review required
not evaluated
no major warning detected in analyzed layers
```

## Critical biological rule

Missing evidence is not negative evidence.

```text
not tested ≠ inactive
not reported ≠ absent
no output ≠ safe
no hit ≠ approved
```

---

# 6. Three-Version Development Plan

The project has three main versions.

---

## V1 — Evidence-Gated MVP

This is the version to implement first.

### V1 goal

Given:

```text
protein FASTA
dbCAN output
MEROPS/DIAMOND output
SignalP output
DeepTMHMM output
```

produce:

```text
enzyme candidate table
secretion evidence table
membrane topology table
side-stream matching table
candidate category table
Markdown/CSV/HTML report
```

### V1 includes

```text
FASTA parsing
dbCAN parsing
MEROPS parsing
SignalP parsing
DeepTMHMM parsing
enzyme classification
substrate/side-stream mapping
rule-based candidate category assignment
report generation
CLI runner
simple Streamlit app
unit tests
```

### V1 does not include

```text
safety hard-gate
AMR interpretation
VFDB interpretation
antiSMASH interpretation
trained model
calibrated probability
active learning
arbitrary scoring
```

---

## V2 — Literature + Safety + Benchmark

V2 comes only after V1 works.

### V2 goal

Add genome-level safety pre-screening and literature/benchmark support.

### V2 modules

```text
FastANI taxonomy pre-check
Bacillus cereus group warning
RGI/CARD AMR marker parser
VFDB virulence/toxin marker parser
antiSMASH BGC warning parser
curated wet-lab literature evidence table
benchmark validation metrics
```

### V2 still does not say

```text
safe strain
approved organism
hazard-free
clinically safe
food-safe
```

It only says:

```text
no major warning detected in analyzed layers
or
manual review required
or
hold due to major flag
```

---

## V3 — Calibrated Model + Wet-Lab Feedback

V3 only happens after V2 has enough curated wet-lab data.

### V3 goal

Train interpretable models on curated wet-lab evidence and use uncertainty-aware active learning.

### V3 possible modules

```text
logistic regression / Bayesian logistic regression
calibrated probability
calibration curve
Brier score
cross-validation
MAPIE/conformal prediction
MMseqs2 sequence similarity/novelty layer
active learning
Bayesian optimization for wet-lab conditions
```

### V3 rule

No probability is shown unless the model is calibrated.

---

# 7. What Has Already Been Installed / Downloaded

Claude Code must assume the user has already prepared a WSL-based bioinformatics environment.

The following tools/environments/databases have been installed or partially prepared.

---

## 7.1 Conda environments

Expected conda environments:

```text
safebac
dbcan
biolib
signalp6
fastani
rgi
antismash-lite
safebac-ml
```

### safebac

Purpose:

```text
main Python app
parsers
Streamlit app
report generation
tests
```

Expected packages:

```text
python 3.11
pandas
numpy
biopython
streamlit
pytest
rich
typer
jinja2
openpyxl
pyarrow
tqdm
```

### dbcan

Purpose:

```text
run_dbCAN
DIAMOND
HMMER
MEROPS/VFDB DIAMOND searches
MMseqs2 if installed here
```

Expected tools:

```text
run_dbcan
diamond
hmmer
mmseqs
```

### biolib

Purpose:

```text
DeepTMHMM cloud execution through BioLib
```

Expected:

```text
pybiolib
biolib command
```

### signalp6

Purpose:

```text
local academic SignalP 6.0 execution
```

Important:

SignalP is licensed academic software. Do not upload, commit, copy, or expose the package or model weights.

Installed package:

```text
signalp-6.0i.fast.tar.gz
```

Model issue was solved by copying:

```text
distilled_model_signalp6.pt
```

to the installed package location:

```text
$CONDA_PREFIX/lib/python3.10/site-packages/signalp/model_weights/
```

### fastani

Purpose:

```text
ANI/taxonomy pre-check
```

Expected:

```text
fastANI
```

### rgi

Purpose:

```text
CARD/RGI antimicrobial resistance screening
```

Expected:

```text
rgi
CARD localDB
```

### antismash-lite

Purpose:

```text
secondary metabolite/BGC warning
```

Expected:

```text
antismash
```

### safebac-ml

Purpose:

```text
V3 modeling
calibration
uncertainty
active learning
```

Expected packages:

```text
pandas
numpy
scipy
scikit-learn
matplotlib
networkx
joblib
jupyterlab
openpyxl
pyarrow
tqdm
rich
mapie
scikit-optimize
```

---

# 8. Existing Local Data and Expected Paths

Claude Code should not assume every file is present, but should use these as expected user paths.

---

## 8.1 Main test organism

The main test organism is *Bacillus subtilis* 168.

NCBI accession used:

```text
GCF_000009045.1
```

Expected working directory:

```text
~/safebac_test/bsubtilis/
```

Expected files:

```text
~/safebac_test/bsubtilis/proteins.faa
~/safebac_test/bsubtilis/proteins_clean.faa
~/safebac_test/bsubtilis/genome.fna
```

Use `proteins_clean.faa` for tools/parsers when possible because headers were cleaned to simple protein IDs.

---

## 8.2 dbCAN database

Expected path:

```text
~/bioinfo_dbs/dbcan/db/
```

Important expected files:

```text
CAZy.dmnd
dbCAN.hmm
dbCAN-sub.hmm
fam-substrate-mapping.tsv
```

Purpose:

```text
CAZyme annotation for amylase/xylanase/pectinase candidates.
```

---

## 8.3 dbCAN output

Expected output directory:

```text
~/safebac_test/bsubtilis/dbcan_out/
```

Important files:

```text
overview.tsv
dbCAN_hmm_results.tsv
dbCANsub_hmm_results.tsv
dbCANsub_hmm_raw.tsv
```

Primary parser target for V1:

```text
dbcan_out/overview.tsv
```

---

## 8.4 MEROPS database

Expected path:

```text
~/bioinfo_dbs/merops/
```

Expected files:

```text
merops_scan.lib
merops_scan.dmnd
```

Purpose:

```text
Protease/peptidase family search through DIAMOND.
```

---

## 8.5 MEROPS output

Expected file:

```text
~/safebac_test/bsubtilis/merops_hits.tsv
```

Purpose:

```text
Protease candidate evidence.
```

---

## 8.6 DeepTMHMM output

DeepTMHMM was run through BioLib.

Expected output directory:

```text
~/safebac_test/bsubtilis/biolib_results/
```

Expected files:

```text
predicted_topologies.3line
TMRs.gff3
deeptmhmm_results.md
```

Primary parser targets:

```text
predicted_topologies.3line
TMRs.gff3
```

Purpose:

```text
Detect multi-pass transmembrane proteins and generate membrane-associated warnings.
```

---

## 8.7 SignalP output

SignalP 6.0 academic local package was installed and tested.

100-protein output:

```text
~/safebac_test/bsubtilis/signalp6_out_100/
```

Expected files:

```text
prediction_results.txt
output.gff3
region_output.gff3
output.json
processed_entries.fasta
```

Full proteome output may be:

```text
~/safebac_test/bsubtilis/signalp6_out_full_clean/
```

or similar.

Primary parser target:

```text
prediction_results.txt
```

Purpose:

```text
Detect signal peptide and secretion pathway evidence.
```

Important SignalP output logic:

```text
Prediction = OTHER    → secretion signal not supported
Prediction = SP       → classical signal peptide supported
Prediction = LIPO     → lipoprotein signal peptide; manual/secretion-pathway-specific interpretation
Prediction = TAT      → Tat signal peptide; pathway-specific interpretation
Prediction = TATLIPO  → Tat-lipoprotein; manual review
Prediction = PILIN    → pilin-like; manual review
```

For V1:

```text
SP is the cleanest secretion-supported category.
Non-OTHER predictions can be signal_peptide_detected but may require pathway-specific notes.
```

---

## 8.8 FastANI reference panel

Expected reference directory:

```text
~/bioinfo_dbs/bacillus_refs/
```

Expected files:

```text
refs/
refs.txt
```

Expected references include at least:

```text
bsubtilis_168.fna
bcereus_ATCC14579.fna
```

FastANI test results:

```text
B. subtilis query vs B. subtilis 168 → ANI 100
Different Bacillus test vs B. subtilis 168 → ANI 92.496
```

Purpose:

```text
taxonomy pre-check
Bacillus cereus group warning
manual taxonomy review
```

---

## 8.9 CARD/RGI database

Expected path:

```text
~/bioinfo_dbs/card/
```

Expected important files:

```text
card.json
localDB/
```

Potential issue:

RGI with `--local` looks for `localDB` in the current working directory. Symlink may be needed:

```bash
cd ~/safebac_test/bsubtilis
ln -s ~/bioinfo_dbs/card/localDB ./localDB
```

Purpose:

```text
AMR marker screening.
```

---

## 8.10 antiSMASH-lite output

Expected path:

```text
~/safebac_test/bsubtilis/v2_outputs/antismash/
```

Expected possible output files:

```text
index.html
*.gbk
*.json
regions.js
```

Purpose:

```text
biosynthetic gene cluster warning / manual review.
```

Important interpretation:

```text
antiSMASH hit does not mean dangerous.
It means BGC exists and manual review may be needed.
```

---

## 8.11 VFDB

Expected path if installed:

```text
~/bioinfo_dbs/vfdb/
```

Expected database files:

```text
VFDB_setA_pro.fas
vfdb_setA_pro.dmnd
```

Expected output:

```text
~/safebac_test/bsubtilis/v2_outputs/vfdb/bsubtilis_vfdb_hits.tsv
```

Purpose:

```text
virulence/toxin marker reference hit screening.
```

Important interpretation:

```text
VFDB hit is not automatic virulence claim.
It is a manual review warning.
```

---

## 8.12 V3 ML environment

Expected conda environment:

```text
safebac-ml
```

Installed/expected packages:

```text
scikit-learn
scipy
matplotlib
networkx
mapie
scikit-optimize
jupyterlab
```

Purpose:

```text
calibrated logistic models
benchmark validation
conformal prediction
active learning
Bayesian optimization
sequence similarity network analysis
```

Do not implement V3 until V1 and V2 are stable.

---

# 9. Mathematical and Decision Logic

This section is critical. Claude Code must understand the difference between:

```text
evidence
threshold
category
probability
score
```

V1 uses evidence and categories.  
It does not use arbitrary scores.

---

## 9.1 Enzyme family evidence

For CAZymes, dbCAN/HMMER/DIAMOND outputs are parsed.

Mathematical background:

A profile HMM compares the likelihood of a sequence belonging to a protein family model against a null model.

Conceptual bit score:

```text
BitScore = log2( P(sequence | family_HMM) / P(sequence | null_model) )
```

But SafeBac does not implement HMMER itself in V1.

It parses dbCAN outputs.

Decision:

```text
dbCAN threshold pass       → family_supported
dbCAN manual_review        → manual_review
threshold missing          → manual_review / not_available
raw E-value only           → preserve raw value, do not invent threshold
```

Target CAZyme families for V1 examples:

```text
GH13        → amylase-related candidate
GH10/GH11   → xylanase-related candidate
GH28/PL1    → pectinase-related candidate
CE8         → pectin-related esterase support, manual/contextual
```

Important:

GH family alone may not prove exact substrate or activity. It is candidate-level evidence.

---

## 9.2 Protease evidence

MEROPS/DIAMOND output is parsed.

Decision:

```text
MEROPS family hit with strong evidence → protease family_supported
keyword-only "protease" description    → weak_keyword_only / manual_review
missing MEROPS evidence                → not_supported or not_evaluated
```

Example:

```text
MEROPS S8 → subtilisin-like serine protease candidate
```

No protease should be accepted as high-confidence solely because its FASTA header says "protease".

---

## 9.3 Signal peptide evidence

SignalP output is parsed.

Decision:

```text
Prediction = OTHER    → secretion_not_supported
Prediction = SP       → secretion_supported
Prediction = LIPO     → signal_peptide_detected_pathway_specific
Prediction = TAT      → signal_peptide_detected_pathway_specific
Prediction = TATLIPO  → signal_peptide_detected_pathway_specific
Prediction = PILIN    → manual_review / pathway_specific
missing → secretion_not_evaluated
```

SafeBac should store:

```text
protein_id
prediction
signal_peptide_type
cleavage_site
raw probabilities if present
```

But raw probabilities are not final scores.

---

## 9.4 Membrane topology evidence

DeepTMHMM output is parsed.

Decision:

```text
multi-pass TM detected     → membrane_associated_warning
no multi-pass TM detected  → membrane_exclusion_passed
missing DeepTMHMM          → membrane_not_evaluated
```

Combined SignalP + DeepTMHMM logic:

```text
SignalP SP + no multi-pass TM → extracellular_candidate_supported
SignalP OTHER                 → secretion_not_supported
SignalP SP + multi-pass TM    → membrane_associated_warning
SignalP missing               → secretion_not_evaluated
DeepTMHMM missing             → membrane_not_evaluated
```

---

## 9.5 Substrate / side-stream matching

Side-stream mapping is a rule-based set relation.

Example:

```text
amylase   → starch-rich waste
protease  → protein-rich waste
xylanase  → xylan-rich plant residue
pectinase → pectin-rich fruit waste
```

No compatibility score.

Allowed statuses:

```text
supported
conditional_support
manual_review
not_supported
not_evaluated
```

---

## 9.6 Candidate categories

V1 candidate categories are deterministic.

### extracellular_industrial_candidate

Required:

```text
enzyme evidence supported
AND secretion supported
AND no multi-pass membrane warning
AND substrate match supported
```

### enzyme_candidate_but_secretion_uncertain

Required:

```text
enzyme evidence supported
AND secretion not supported or not evaluated
```

### membrane_associated_warning

Required:

```text
enzyme evidence exists
AND multi-pass TM warning exists
```

### manual_review

Used when:

```text
conflicting evidence
missing critical data
manual_review threshold
keyword-only evidence
uncertain topology
uncertain secretion
multiple incompatible enzyme class assignments
```

### not_candidate

Used when:

```text
no supported enzyme evidence
```

### Conservative priority

If multiple categories apply:

```text
membrane_associated_warning
> manual_review
> enzyme_candidate_but_secretion_uncertain
> extracellular_industrial_candidate
> not_candidate
```

Meaning: warnings override optimistic categories.

---

# 10. V2 Safety Logic

V2 uses hard-gates and warnings. It does not use safety scores.

---

## 10.1 FastANI taxonomy pre-check

FastANI output columns typically include:

```text
query
reference
ANI
matching_fragments
total_fragments
```

Interpretation for internal report:

```text
ANI ≥ 95–96  → close species-level match, depending on context
ANI 90–95    → related but manual review
no output    → not close to provided reference
```

Do not make final taxonomy claims from a tiny reference panel.

For this project:

```text
B. subtilis reference high ANI → supports B. subtilis-like identity
B. cereus group reference high ANI → Bacillus cereus group warning
B. cereus reference no output → no B. cereus warning from provided reference panel
```

Correct language:

```text
No Bacillus cereus group warning detected from the provided FastANI reference panel.
```

Not allowed:

```text
This strain is safe.
```

---

## 10.2 RGI/CARD AMR warning

Parse RGI output.

Possible report statuses:

```text
no_major_AMR_marker_detected
AMR_hit_detected_manual_review
not_evaluated
```

Important:

CARD/RGI hit requires interpretation. Do not automatically condemn or approve.

---

## 10.3 VFDB virulence warning

Parse VFDB DIAMOND output.

Use conservative thresholds only if explicitly configured.

Default V2 can initially report:

```text
number of VFDB hits
top hits
manual review required if hits above configured thresholds
```

Do not say:

```text
virulent strain
pathogenic strain
```

Say:

```text
VFDB-like hit detected; manual review required.
```

---

## 10.4 antiSMASH BGC warning

Parse antiSMASH output.

Report:

```text
BGC regions detected
cluster types
manual review warning
```

Do not say:

```text
toxin producer
dangerous strain
```

Say:

```text
secondary metabolite biosynthetic gene clusters detected; manual review recommended.
```

---

# 11. V3 Mathematical Logic

V3 is not implemented until enough wet-lab evidence exists.

---

## 11.1 Benchmark dataset

Curated dataset fields:

```text
organism
strain
genome_accession
protein_id
enzyme_class
enzyme_family
signalp_prediction
tm_status
substrate
side_stream
literature_reference
activity_tested
activity_result
extracellular_or_intracellular
pH
temperature
assay_method
evidence_category
```

Labels:

```text
1       = experimentally tested positive
0       = experimentally tested negative
unknown = not tested / unclear / not reported
```

Do not convert unknown to zero.

---

## 11.2 Validation metrics

For benchmark validation:

```text
Sensitivity = TP / (TP + FN)
Precision   = TP / (TP + FP)
Recall      = TP / (TP + FN)
F1          = 2 * Precision * Recall / (Precision + Recall)
Specificity = TN / (TN + FP), if true negatives exist
```

Metrics evaluate the pipeline.  
They are not final candidate scores.

---

## 11.3 Calibrated model

Only if benchmark is sufficient:

```text
logit P(activity = 1) =
β0
+ β1 * family_supported
+ β2 * SignalP_positive
+ β3 * TM_excluded
+ β4 * substrate_match
+ β5 * literature_evidence
```

β coefficients must be learned from data.

No manually invented β.

Probability can only be displayed if calibrated.

Calibration tools:

```text
calibration curve
Brier score
cross-validation
```

---

## 11.4 Conformal prediction

If using MAPIE/conformal prediction:

Output prediction sets, not fake certainty.

Example:

```text
{active_candidate}
{active_candidate, manual_review}
{uncertain}
```

---

## 11.5 Sequence similarity / novelty

Use MMseqs2.

Logic:

```text
protein sequences → similarity search / clustering
known characterized enzymes → reference nodes
candidate proteins → distance/cluster relation
```

Categories:

```text
known-like
close homolog
divergent but motif/family-supported
unknown/manual_review
```

No novelty score unless calibrated.

---

## 11.6 Bayesian optimization / active learning

Only after real wet-lab feedback.

Objective example:

```text
maximize measured extracellular enzyme activity
```

Variables:

```text
pH
temperature
substrate concentration
incubation time
medium
```

Possible acquisition:

```text
Expected Improvement
```

But only with real measured data.

---

# 12. Required Repository Structure

Create or update the repository:

```text
SafeBac-EnzymeScout/
│
├── README.md
├── START_PROMPT.md
├── requirements.txt
├── pyproject.toml
├── app.py
├── run_pipeline.py
│
├── configs/
│   ├── paths.example.yaml
│   ├── enzyme_rules.yaml
│   ├── substrate_rules.yaml
│   └── safety_rules.yaml
│
├── data/
│   ├── enzyme_family_rules.csv
│   ├── substrate_rules.csv
│   ├── evidence_categories.csv
│   └── example_metadata.csv
│
├── examples/
│   ├── example_proteins.faa
│   ├── example_dbcan_overview.tsv
│   ├── example_merops_hits.tsv
│   ├── example_signalp_prediction_results.txt
│   ├── example_deeptmhmm_topologies.3line
│   ├── example_fastani.tsv
│   ├── example_rgi.txt
│   ├── example_vfdb_hits.tsv
│   ├── example_antismash_summary.json
│   └── expected_candidate_report.md
│
├── safebac/
│   ├── __init__.py
│   ├── constants.py
│   ├── io_utils.py
│   ├── fasta_reader.py
│   ├── dbcan_parser.py
│   ├── merops_parser.py
│   ├── signalp_parser.py
│   ├── deeptmhmm_parser.py
│   ├── enzyme_classifier.py
│   ├── substrate_mapper.py
│   ├── evidence_model.py
│   ├── report_generator.py
│   ├── safety/
│   │   ├── __init__.py
│   │   ├── fastani_parser.py
│   │   ├── rgi_parser.py
│   │   ├── vfdb_parser.py
│   │   ├── antismash_parser.py
│   │   └── safety_gate.py
│   └── ml/
│       ├── __init__.py
│       ├── benchmark_schema.py
│       ├── validation_metrics.py
│       ├── calibration.py
│       ├── conformal.py
│       └── active_learning.py
│
├── tests/
│   ├── test_fasta_reader.py
│   ├── test_dbcan_parser.py
│   ├── test_merops_parser.py
│   ├── test_signalp_parser.py
│   ├── test_deeptmhmm_parser.py
│   ├── test_enzyme_classifier.py
│   ├── test_substrate_mapper.py
│   ├── test_evidence_model.py
│   ├── test_report_generator.py
│   ├── test_fastani_parser.py
│   ├── test_rgi_parser.py
│   ├── test_vfdb_parser.py
│   ├── test_antismash_parser.py
│   └── test_safety_gate.py
│
└── outputs/
    ├── candidate_table.csv
    ├── candidate_report.md
    └── candidate_report.html
```

---

# 13. Module Specifications

---

## 13.1 fasta_reader.py

Read FASTA.

Function:

```python
read_fasta(filepath: str) -> pd.DataFrame
```

Output columns:

```text
protein_id
description
sequence
length
```

Rules:

```text
protein_id = first token after >
description = full remaining header
sequence = concatenated sequence lines
duplicate IDs → controlled error
empty file → ValueError
```

---

## 13.2 dbcan_parser.py

Parse dbCAN output.

Primary target:

```text
overview.tsv
```

Function:

```python
parse_dbcan_overview(filepath: str | None) -> pd.DataFrame
```

Output columns:

```text
protein_id
cazyme_family
tool_support
raw_annotation
threshold_status
evidence_source
```

Rules:

```text
If family in GH13/GH10/GH11/GH28/PL1/CE8 etc., preserve family.
If no threshold/pass flag available, mark not_available/manual_review.
Do not invent threshold.
```

---

## 13.3 merops_parser.py

Parse MEROPS DIAMOND output.

Input:

```text
merops_hits.tsv
```

Known format:

```text
qseqid sseqid pident length evalue bitscore stitle
```

Function:

```python
parse_merops_hits(filepath: str | None) -> pd.DataFrame
```

Output columns:

```text
protein_id
merops_subject_id
pident
alignment_length
evalue
bitscore
subject_title
evidence_source
```

Classification rules should be conservative.

Do not use raw hit as proof of protease unless thresholds are configured. Initial status can be:

```text
merops_hit_detected_manual_review
```

Then later config can define strict thresholds.

---

## 13.4 signalp_parser.py

Parse SignalP 6.0 `prediction_results.txt`.

Function:

```python
parse_signalp_results(filepath: str | None) -> pd.DataFrame
```

Output columns:

```text
protein_id
signalp_prediction
signalp_status
signal_peptide_type
cleavage_site
raw_line
```

Decision:

```text
OTHER → secretion_not_supported
SP    → secretion_supported
LIPO/TAT/TATLIPO/PILIN → signal_peptide_detected_pathway_specific
missing → secretion_not_evaluated
```

---

## 13.5 deeptmhmm_parser.py

Parse DeepTMHMM output.

Inputs:

```text
predicted_topologies.3line
TMRs.gff3
```

Function:

```python
parse_deeptmhmm_topologies(filepath: str | None) -> pd.DataFrame
```

Output columns:

```text
protein_id
topology_raw
tm_status
number_of_tm_regions
membrane_interpretation
```

Decision:

```text
multi-pass TM → membrane_associated_warning
zero/single non-problematic TM → membrane_exclusion_passed
missing → membrane_not_evaluated
```

---

## 13.6 enzyme_classifier.py

Combine dbCAN and MEROPS.

Function:

```python
classify_enzymes(protein_df, dbcan_df, merops_df, rules_df) -> pd.DataFrame
```

Output:

```text
protein_id
enzyme_class
enzyme_family
evidence_type
evidence_level
candidate_evidence_status
evidence_reason
```

Rules:

```text
GH13 → amylase
GH10/GH11 → xylanase
GH28/PL1 → pectinase
MEROPS family/hit → protease candidate, threshold-dependent/manual review if weak
keyword-only → weak_keyword_only
```

---

## 13.7 substrate_mapper.py

Map enzyme class to side-stream.

Function:

```python
map_substrates(candidate_df, substrate_rules_df) -> pd.DataFrame
```

Output:

```text
protein_id
enzyme_class
matched_side_stream
substrate_match_status
substrate_match_reason
```

Rules:

```text
amylase → starch-rich waste
protease → protein-rich waste
xylanase → xylan-rich plant residue
pectinase → pectin-rich fruit waste
```

No score.

---

## 13.8 evidence_model.py

Assign final V1 candidate categories.

Function:

```python
assign_candidate_categories(candidate_df, signalp_df, tm_df, substrate_df) -> pd.DataFrame
```

Output:

```text
protein_id
enzyme_class
candidate_category
category_reason
manual_review_flags
```

Apply conservative priority:

```text
membrane_associated_warning
> manual_review
> enzyme_candidate_but_secretion_uncertain
> extracellular_industrial_candidate
> not_candidate
```

---

## 13.9 safety parsers

V2 modules:

```text
fastani_parser.py
rgi_parser.py
vfdb_parser.py
antismash_parser.py
safety_gate.py
```

### fastani_parser.py

Parse:

```text
query reference ANI matching_fragments total_fragments
```

Output:

```text
closest_reference
ani
taxonomy_status
bcereus_group_warning
```

### rgi_parser.py

Parse RGI txt/json if available.

Output:

```text
num_amr_hits
top_amr_hits
amr_warning_status
```

### vfdb_parser.py

Parse DIAMOND VFDB hits.

Output:

```text
num_vfdb_hits
top_vfdb_hits
vfdb_warning_status
```

### antismash_parser.py

Parse antiSMASH output.

Output:

```text
num_bgc_regions
cluster_types
bgc_warning_status
```

### safety_gate.py

Combine safety outputs.

Statuses:

```text
no_major_warning_detected
warning_manual_review
hold_due_to_major_flag
not_evaluated
```

No safety score.

---

# 14. CLI Requirements

Create `run_pipeline.py`.

Example V1 command:

```bash
python run_pipeline.py \
  --fasta ~/safebac_test/bsubtilis/proteins_clean.faa \
  --dbcan ~/safebac_test/bsubtilis/dbcan_out/overview.tsv \
  --merops ~/safebac_test/bsubtilis/merops_hits.tsv \
  --signalp ~/safebac_test/bsubtilis/signalp6_out_full_clean/prediction_results.txt \
  --deeptmhmm ~/safebac_test/bsubtilis/biolib_results/predicted_topologies.3line \
  --organism "Bacillus subtilis 168" \
  --output outputs/
```

Example V2 optional flags:

```bash
  --fastani ~/safebac_test/bsubtilis/v2_outputs/fastani/bsubtilis_fastani.tsv \
  --rgi ~/safebac_test/bsubtilis/v2_outputs/rgi/bsubtilis_rgi.txt \
  --vfdb ~/safebac_test/bsubtilis/v2_outputs/vfdb/bsubtilis_vfdb_hits.tsv \
  --antismash ~/safebac_test/bsubtilis/v2_outputs/antismash/
```

V2 inputs are optional until implemented.

---

# 15. Streamlit App Requirements

Create `app.py`.

Inputs:

```text
FASTA upload
dbCAN overview upload
MEROPS hits upload
SignalP prediction_results upload
DeepTMHMM topology upload
optional FastANI upload
optional RGI upload
optional VFDB upload
optional antiSMASH folder/file upload if feasible
organism name text box
target side-stream selector
```

Views:

```text
Input summary
Enzyme candidates
Secretion evidence
Membrane topology
Side-stream matches
Candidate categories
Safety warnings if available
Download CSV
Download Markdown report
```

Keep it simple.

---

# 16. Report Requirements

The Markdown report must include:

```text
Project version
Input summary
Tool outputs used
Missing outputs
Enzyme candidate table
Secretion table
Membrane table
Side-stream matching table
Candidate category summary
Manual review warnings
Optional V2 safety summary
Experimental validation suggestions
Limitations
```

Mandatory limitation text:

```text
SafeBac-EnzymeScout is a genome/proteome-level candidate screening tool. It does not validate enzyme activity, expression level, secretion efficiency, industrial yield, strain safety, or regulatory suitability. Experimental validation is required.
```

Experimental validation suggestions:

```text
amylase   → culture supernatant starch assay
protease  → casein or skim milk assay
xylanase  → xylan-based reducing sugar assay
pectinase → pectin/polygalacturonic acid assay
```

---

# 17. Tests

Use pytest.

Tests must cover:

```text
FASTA parsing
dbCAN parsing
MEROPS parsing
SignalP parsing
DeepTMHMM parsing
enzyme classification
substrate mapping
candidate category assignment
report generation
FastANI parser
RGI parser
VFDB parser
antiSMASH parser
safety gate
```

Minimum expected V1 example:

```text
GH13 + SP + no multi-pass TM + starch match → extracellular_industrial_candidate
GH11 + OTHER + no multi-pass TM → enzyme_candidate_but_secretion_uncertain
GH28 + SP + multi-pass TM → membrane_associated_warning/manual_review
MEROPS protease + SP + no multi-pass TM → extracellular_industrial_candidate
no enzyme evidence → not_candidate
```

---

# 18. First Development Order

Claude Code must implement in this order:

```text
1. repository structure
2. rule CSV files
3. example input files
4. fasta_reader.py
5. dbcan_parser.py
6. merops_parser.py
7. signalp_parser.py
8. deeptmhmm_parser.py
9. enzyme_classifier.py
10. substrate_mapper.py
11. evidence_model.py
12. report_generator.py
13. run_pipeline.py
14. V1 tests
15. minimal Streamlit app
16. README
17. optional V2 parser skeletons
18. final example run
```

Do not start with V3.  
Do not train a model.  
Do not implement fake scores.

---

# 19. Final Deliverable Expected from Claude Code

After implementation, provide:

```text
file tree
created/modified files
how to run V1 CLI
how to run Streamlit app
example output summary
candidate table
Markdown report
test status
what remains for V2
```

---

# 20. Core Reminder

SafeBac-EnzymeScout is:

```text
an evidence-gated, no-arbitrary-score, Bacillus-focused industrial enzyme candidate screening pipeline
```

It is not:

```text
a black-box AI model
a regulatory safety system
an enzyme activity predictor
a guarantee of industrial performance
```

The project must start with V1 and remain conservative.

Build carefully.  
Document every assumption.  
Prefer "manual review" over overclaiming.
