"""Safety gate (V2): combine FastANI / RGI / VFDB / antiSMASH warnings.

Produces an overall *gate status* using hard rules and warnings only — no safety score.
The gate can only output one of:
    no_major_warning_detected | warning_manual_review | hold_due_to_major_flag | not_evaluated

A Bacillus cereus group taxonomy warning is treated as a HOLD (major flag). All other
warnings are manual_review. Absence of warnings is reported conservatively and is never an
approval.
"""

from __future__ import annotations

from typing import Optional

import pandas as pd

from .. import constants as C


def combine_safety(
    fastani_df: Optional[pd.DataFrame] = None,
    rgi_df: Optional[pd.DataFrame] = None,
    vfdb_df: Optional[pd.DataFrame] = None,
    antismash_df: Optional[pd.DataFrame] = None,
) -> dict:
    """Combine the four safety layers into a single summary dict.

    Returns a dict suitable for inclusion in the report's V2 safety summary.
    """
    summary: dict[str, str] = {}
    statuses: list[str] = []
    hold = False

    def _first(df: Optional[pd.DataFrame], col: str) -> Optional[str]:
        if df is None or df.empty or col not in df.columns:
            return None
        return str(df.iloc[0][col])

    # Taxonomy / Bacillus cereus group
    tax = _first(fastani_df, "taxonomy_status")
    bcereus = _first(fastani_df, "bcereus_group_warning")
    if tax is None:
        summary["taxonomy"] = C.SAFETY_NOT_EVALUATED
    else:
        summary["taxonomy"] = f"{tax}; {bcereus}"
        if bcereus == "bacillus_cereus_group_warning":
            hold = True
            statuses.append(C.SAFETY_HOLD_MAJOR_FLAG)

    # AMR
    amr = _first(rgi_df, "amr_warning_status")
    summary["amr"] = amr or C.SAFETY_NOT_EVALUATED
    if amr and amr != C.SAFETY_NOT_EVALUATED:
        statuses.append(amr)

    # Virulence
    vf = _first(vfdb_df, "vfdb_warning_status")
    summary["virulence"] = vf or C.SAFETY_NOT_EVALUATED
    if vf and vf != C.SAFETY_NOT_EVALUATED:
        statuses.append(vf)

    # BGC
    bgc = _first(antismash_df, "bgc_warning_status")
    summary["bgc"] = bgc or C.SAFETY_NOT_EVALUATED
    if bgc and bgc != C.SAFETY_NOT_EVALUATED:
        statuses.append(bgc)

    # Overall gate
    if hold:
        gate = C.SAFETY_HOLD_MAJOR_FLAG
    elif any(s == C.SAFETY_WARNING_MANUAL_REVIEW for s in statuses):
        gate = C.SAFETY_WARNING_MANUAL_REVIEW
    elif statuses and all(s == C.SAFETY_NO_MAJOR_WARNING for s in statuses):
        gate = C.SAFETY_NO_MAJOR_WARNING
    else:
        gate = C.SAFETY_NOT_EVALUATED

    summary["overall_gate"] = gate
    return summary


def per_candidate_safety_review(
    candidate_table: pd.DataFrame,
    genome_gate: Optional[str] = None,
) -> pd.Series:
    """Combine the genome-level safety gate with per-protein flags into a per-row verdict.

    Returns a Series aligned to ``candidate_table.index`` using the standard gate
    vocabulary (``hold_due_to_major_flag`` / ``warning_manual_review`` /
    ``no_major_warning_detected`` / ``not_evaluated``). It does NOT change
    ``candidate_category`` — it is an orthogonal reviewer-facing safety verdict. ``not_candidate``
    rows are left ``not_evaluated`` (no point reviewing the safety of a non-candidate).

    A genome-level HOLD (e.g. Bacillus cereus group) is a strain-level dealbreaker and
    propagates to every candidate. A *genome-level warning* (BGCs/VFDB exist somewhere) is
    reported separately in the genome gate and does NOT blanket every candidate — that
    would wash out the per-candidate signal. So the verdict is driven by each candidate's
    own per-protein flags: a flagged candidate yields ``warning_manual_review``; a candidate
    with at least one layer evaluated and no flag yields ``no_major_warning_detected`` (not
    an approval — see module docstring); otherwise ``not_evaluated``.
    """
    has_pp = "per_protein_safety_flag" in candidate_table.columns

    def _verdict(row) -> str:
        if row.get("candidate_category") == C.CAT_NOT_CANDIDATE:
            return C.SAFETY_NOT_EVALUATED
        if genome_gate == C.SAFETY_HOLD_MAJOR_FLAG:
            return C.SAFETY_HOLD_MAJOR_FLAG
        pp = row.get("per_protein_safety_flag") if has_pp else None
        if pp == C.PROT_SAFETY_FLAGGED:
            return C.SAFETY_WARNING_MANUAL_REVIEW
        if pp == C.PROT_SAFETY_NO_FLAG:
            return C.SAFETY_NO_MAJOR_WARNING
        return C.SAFETY_NOT_EVALUATED

    return candidate_table.apply(_verdict, axis=1)
