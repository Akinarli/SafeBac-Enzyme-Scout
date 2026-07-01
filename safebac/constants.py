"""Canonical status strings and decision constants for SafeBac-EnzymeScout.

This module is the single source of truth for every status label used across the
parsers, the evidence model, the report and the tests. Centralising the strings here
prevents silent drift (e.g. "manual_review" vs "manual review") between modules.

SCIENTIFIC RULES ENCODED HERE
-----------------------------
* No arbitrary numeric scores or weights are defined anywhere.
* "Missing evidence" maps to a dedicated *not_evaluated* status, never to a negative
  one. (not tested != inactive, no hit != absent, no output != safe.)
* Warnings override optimistic categories (see CATEGORY_PRIORITY).
"""

from __future__ import annotations

PROJECT_NAME = "SafeBac-EnzymeScout"
PROJECT_VERSION = "V1"

# --------------------------------------------------------------------------- #
# Enzyme-family evidence statuses (dbCAN / MEROPS)
# --------------------------------------------------------------------------- #
FAMILY_SUPPORTED = "family_supported"
MANUAL_REVIEW = "manual_review"
WEAK_KEYWORD_ONLY = "weak_keyword_only"
NOT_AVAILABLE = "not_available"
NOT_SUPPORTED = "not_supported"
NOT_EVALUATED = "not_evaluated"
MEROPS_HIT_MANUAL_REVIEW = "merops_hit_detected_manual_review"

# --------------------------------------------------------------------------- #
# Secretion (SignalP) statuses
# --------------------------------------------------------------------------- #
SECRETION_SUPPORTED = "secretion_supported"
SECRETION_NOT_SUPPORTED = "secretion_not_supported"
SECRETION_NOT_EVALUATED = "secretion_not_evaluated"
SIGNAL_PEPTIDE_PATHWAY_SPECIFIC = "signal_peptide_detected_pathway_specific"

# SignalP prediction label -> secretion status
SIGNALP_DECISION = {
    "OTHER": SECRETION_NOT_SUPPORTED,
    "SP": SECRETION_SUPPORTED,
    "LIPO": SIGNAL_PEPTIDE_PATHWAY_SPECIFIC,
    "TAT": SIGNAL_PEPTIDE_PATHWAY_SPECIFIC,
    "TATLIPO": SIGNAL_PEPTIDE_PATHWAY_SPECIFIC,
    "PILIN": SIGNAL_PEPTIDE_PATHWAY_SPECIFIC,
}

# --------------------------------------------------------------------------- #
# Membrane topology (DeepTMHMM) statuses
# --------------------------------------------------------------------------- #
MEMBRANE_ASSOCIATED_WARNING = "membrane_associated_warning"
MEMBRANE_EXCLUSION_PASSED = "membrane_exclusion_passed"
MEMBRANE_NOT_EVALUATED = "membrane_not_evaluated"

# A protein with this many or more transmembrane regions is considered multi-pass.
MULTIPASS_TM_THRESHOLD = 2

# --------------------------------------------------------------------------- #
# Substrate / side-stream match statuses
# --------------------------------------------------------------------------- #
SUBSTRATE_SUPPORTED = "supported"
SUBSTRATE_CONDITIONAL = "conditional_support"
SUBSTRATE_MANUAL_REVIEW = "manual_review"
SUBSTRATE_NOT_SUPPORTED = "not_supported"
SUBSTRATE_NOT_EVALUATED = "not_evaluated"

# --------------------------------------------------------------------------- #
# V1 candidate categories + conservative priority (lower number == higher priority).
# Warnings override optimistic categories.
# --------------------------------------------------------------------------- #
CAT_MEMBRANE_WARNING = "membrane_associated_warning"
CAT_MANUAL_REVIEW = "manual_review"
CAT_SECRETION_UNCERTAIN = "enzyme_candidate_but_secretion_uncertain"
CAT_EXTRACELLULAR = "extracellular_industrial_candidate"
CAT_NOT_CANDIDATE = "not_candidate"

CATEGORY_PRIORITY = {
    CAT_MEMBRANE_WARNING: 1,
    CAT_MANUAL_REVIEW: 2,
    CAT_SECRETION_UNCERTAIN: 3,
    CAT_EXTRACELLULAR: 4,
    CAT_NOT_CANDIDATE: 5,
}

# --------------------------------------------------------------------------- #
# Protease relevance sub-classification (V2 refinement).
# Distinguishes likely industrial secreted proteases from cell-wall / housekeeping
# peptidases. This is candidate-level triage, NOT a claim of industrial suitability.
# --------------------------------------------------------------------------- #
PROTEASE_INDUSTRIAL = "industrial_protease_candidate"
PROTEASE_HOUSEKEEPING = "housekeeping_peptidase_manual_review"
PROTEASE_OTHER = "other_peptidase_manual_review"
PROTEASE_NA = ""  # not a protease / not applicable

# --------------------------------------------------------------------------- #
# Per-protein safety flags (V2). Linking genome-level safety hits to specific
# candidate proteins. Absence of a flag is NOT a safety approval.
# --------------------------------------------------------------------------- #
PROT_SAFETY_VFDB_FLAG = "vfdb_like_hit_manual_review"
PROT_SAFETY_AMR_FLAG = "amr_marker_manual_review"
PROT_SAFETY_BGC_FLAG = "within_bgc_region_manual_review"
PROT_SAFETY_FLAGGED = "flagged_manual_review"
PROT_SAFETY_NO_FLAG = "no_per_protein_safety_flag_in_provided_set"
PROT_SAFETY_NOT_EVALUATED = "per_protein_safety_not_evaluated"

# --------------------------------------------------------------------------- #
# V2 safety gate statuses (no safety score)
# --------------------------------------------------------------------------- #
SAFETY_NO_MAJOR_WARNING = "no_major_warning_detected"
SAFETY_WARNING_MANUAL_REVIEW = "warning_manual_review"
SAFETY_HOLD_MAJOR_FLAG = "hold_due_to_major_flag"
SAFETY_NOT_EVALUATED = "not_evaluated"

# --------------------------------------------------------------------------- #
# Experimental validation suggestions per enzyme class (spec section 16).
# --------------------------------------------------------------------------- #
VALIDATION_SUGGESTIONS = {
    "amylase": "culture supernatant starch assay",
    "protease": "casein or skim milk assay",
    "xylanase": "xylan-based reducing sugar assay",
    "pectinase": "pectin / polygalacturonic acid assay",
}

# --------------------------------------------------------------------------- #
# V3 modeling statuses. A probability is NEVER shown unless the model is calibrated
# AND the benchmark passed the data-sufficiency gate.
# --------------------------------------------------------------------------- #
V3_INSUFFICIENT_DATA = "insufficient_data_model_not_calibrated"
V3_CALIBRATED = "calibrated_model_available"
V3_NOT_EVALUATED = "v3_not_evaluated"

# Minimum benchmark size below which V3 refuses to train/calibrate (a floor, not a
# recommendation). With fewer labels than this, no model and no probability are produced.
V3_MIN_TOTAL_LABELS = 50
V3_MIN_PER_CLASS = 15

# MMseqs2 novelty categories (no novelty score unless calibrated).
NOVELTY_KNOWN_LIKE = "known_like"
NOVELTY_DIVERGENT_FAMILY_SUPPORTED = "divergent_but_family_supported"
NOVELTY_UNKNOWN_MANUAL_REVIEW = "unknown_manual_review"
NOVELTY_NOT_EVALUATED = "novelty_not_evaluated"

# Mandatory limitation text — must appear verbatim in every report (spec section 16).
LIMITATION_TEXT = (
    "SafeBac-EnzymeScout is a genome/proteome-level candidate screening tool. "
    "It does not validate enzyme activity, expression level, secretion efficiency, "
    "industrial yield, strain safety, or regulatory suitability. "
    "Experimental validation is required."
)
