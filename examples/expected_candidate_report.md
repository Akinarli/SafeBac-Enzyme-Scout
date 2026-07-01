# SafeBac-EnzymeScout — Candidate Report

- **Project version:** V1
- **Organism:** Bacillus subtilis 168
- **Generated:** 2026-07-01 01:27
- **Proteins analysed:** 5

## Input summary

**Tool outputs used:**

- `fasta`: examples/example_proteins.faa
- `dbcan`: examples/example_dbcan_overview.tsv
- `merops`: examples/example_merops_hits.tsv
- `signalp`: examples/example_signalp_prediction_results.txt
- `deeptmhmm`: examples/example_deeptmhmm_topologies.3line
- `fastani`: examples/example_fastani.tsv
- `rgi`: examples/example_rgi.txt
- `vfdb`: examples/example_vfdb_hits.tsv
- `antismash`: examples/example_antismash_summary.json
- `annotation`: examples/example_genome.gff

**Missing / not provided outputs (not evaluated — not negative):**

- benchmark

## Candidate category summary

- **membrane_associated_warning**: 1
- **enzyme_candidate_but_secretion_uncertain**: 1
- **extracellular_industrial_candidate**: 2
- **not_candidate**: 1

> The detail tables below list the **4 candidate proteins** only. 1 proteins classified `not_candidate` are omitted here; the full per-protein table (all proteins, all columns) is in `candidate_table.csv`.

## Enzyme candidate table

| protein_id | enzyme_class | enzyme_family | candidate_evidence_status | evidence_reason |
| --- | --- | --- | --- | --- |
| P1 | amylase | GH13 | family_supported | dbCAN GH13 (GH13 is associated with alpha-amylase / glycoside hydrolase activity; family-level evidence only) |
| P2 | xylanase | GH11 | family_supported | dbCAN GH11 (GH11 endo-1.4-beta-xylanase family; family-level evidence only) |
| P3 | pectinase | GH28 | family_supported | dbCAN GH28 (GH28 polygalacturonase family; family-level evidence only) |
| P4 | protease | S8 | family_supported | MEROPS hit MER0000911 (clan/family S8) |

## Secretion evidence table

| protein_id | signalp_prediction | signalp_status |
| --- | --- | --- |
| P1 | SP | secretion_supported |
| P2 | OTHER | secretion_not_supported |
| P3 | SP | secretion_supported |
| P4 | SP | secretion_supported |

## Membrane topology table

| protein_id | tm_status | number_of_tm_regions |
| --- | --- | --- |
| P1 | membrane_exclusion_passed | 0 |
| P2 | membrane_exclusion_passed | 0 |
| P3 | membrane_associated_warning | 2 |
| P4 | membrane_exclusion_passed | 0 |

## Side-stream matching table

| protein_id | enzyme_class | matched_side_stream | substrate_match_status |
| --- | --- | --- | --- |
| P1 | amylase | starch-rich waste | supported |
| P2 | xylanase | xylan-rich plant residue | supported |
| P3 | pectinase | pectin-rich fruit waste | supported |
| P4 | protease | protein-rich waste | supported |

## Candidate categories

| protein_id | enzyme_class | candidate_category | candidate_safety_review | category_reason | manual_review_flags |
| --- | --- | --- | --- | --- | --- |
| P1 | amylase | extracellular_industrial_candidate | warning_manual_review | enzyme-family + secretion + membrane-exclusion + substrate match supported |  |
| P2 | xylanase | enzyme_candidate_but_secretion_uncertain | no_major_warning_detected | enzyme-family evidence supported but secretion secretion_not_supported |  |
| P3 | pectinase | membrane_associated_warning | warning_manual_review | enzyme evidence present with multi-pass TM topology | multi-pass transmembrane topology detected |
| P4 | protease | extracellular_industrial_candidate | warning_manual_review | enzyme-family + secretion + membrane-exclusion + substrate match supported |  |

## Manual review warnings

| protein_id | candidate_category | manual_review_flags |
| --- | --- | --- |
| P3 | membrane_associated_warning | multi-pass transmembrane topology detected |

## Protease relevance triage (V2)

Conservative sub-classification of protease candidates by MEROPS clan. This is triage to help prioritise — not a claim of industrial suitability.

- **industrial_protease_candidate**: 1

**Industrial protease candidates:**

| protein_id | enzyme_family | candidate_category |
| --- | --- | --- |
| P4 | S8 | extracellular_industrial_candidate |

## Per-protein safety flags (V2)

Candidate proteins linked to a per-protein safety signal — manual review required. A flag is NOT a virulence / resistance / toxicity claim (virulence factors and industrial enzymes share families; cluster membership is common). Absence of a flag is not an approval.

- **VFDB-like hits**: 1
- **AMR-marker (coordinate-mapped)**: 1
- **Within BGC region (coordinate-mapped)**: 1

| protein_id | enzyme_class | candidate_category | per_protein_safety_detail |
| --- | --- | --- | --- |
| P1 | amylase | extracellular_industrial_candidate | VFDB: VFG000123 (demoVF) demo metalloprotease-like virulence factor homolog |
| P3 | pectinase | membrane_associated_warning | BGC: demo_contig_region001, nrps |
| P4 | protease | extracellular_industrial_candidate | AMR: blaDemo, cephalosporin |

## Per-candidate safety review (V2)

Reviewer-facing verdict per candidate, combining the genome-level safety gate with per-protein flags. Orthogonal to `candidate_category` — it does not change enzyme classification.

- **no_major_warning_detected**: 1
- **warning_manual_review**: 3

## V2 safety summary (optional layer)

- **taxonomy**: species_level_match_supported; no_bcereus_group_warning_from_provided_panel
- **amr**: warning_manual_review
- **virulence**: warning_manual_review
- **bgc**: warning_manual_review
- **overall_gate**: warning_manual_review

## Experimental validation suggestions

- amylase → culture supernatant starch assay
- pectinase → pectin / polygalacturonic acid assay
- protease → casein or skim milk assay
- xylanase → xylan-based reducing sugar assay

## Limitations

SafeBac-EnzymeScout is a genome/proteome-level candidate screening tool. It does not validate enzyme activity, expression level, secretion efficiency, industrial yield, strain safety, or regulatory suitability. Experimental validation is required.
