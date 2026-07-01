import pandas as pd

from safebac import constants as C
from safebac.safety.safety_gate import combine_safety, per_candidate_safety_review


def test_bcereus_warning_is_hold():
    fastani = pd.DataFrame([{
        "taxonomy_status": "species_level_match_supported",
        "bcereus_group_warning": "bacillus_cereus_group_warning",
    }])
    summary = combine_safety(fastani_df=fastani)
    assert summary["overall_gate"] == C.SAFETY_HOLD_MAJOR_FLAG


def test_manual_review_when_amr_hit():
    rgi = pd.DataFrame([{"amr_warning_status": C.SAFETY_WARNING_MANUAL_REVIEW}])
    summary = combine_safety(rgi_df=rgi)
    assert summary["overall_gate"] == C.SAFETY_WARNING_MANUAL_REVIEW


def test_all_clear_is_no_major_warning():
    rgi = pd.DataFrame([{"amr_warning_status": C.SAFETY_NO_MAJOR_WARNING}])
    vfdb = pd.DataFrame([{"vfdb_warning_status": C.SAFETY_NO_MAJOR_WARNING}])
    summary = combine_safety(rgi_df=rgi, vfdb_df=vfdb)
    assert summary["overall_gate"] == C.SAFETY_NO_MAJOR_WARNING


def test_nothing_provided_is_not_evaluated():
    summary = combine_safety()
    assert summary["overall_gate"] == C.SAFETY_NOT_EVALUATED


def _cand_table():
    return pd.DataFrame(
        [
            {"protein_id": "A", "candidate_category": C.CAT_EXTRACELLULAR, "per_protein_safety_flag": C.PROT_SAFETY_FLAGGED},
            {"protein_id": "B", "candidate_category": C.CAT_EXTRACELLULAR, "per_protein_safety_flag": C.PROT_SAFETY_NO_FLAG},
            {"protein_id": "C", "candidate_category": C.CAT_NOT_CANDIDATE, "per_protein_safety_flag": C.PROT_SAFETY_NO_FLAG},
        ]
    )


def test_per_candidate_review_is_discriminating_under_genome_warning():
    t = _cand_table()
    verdict = per_candidate_safety_review(t, genome_gate=C.SAFETY_WARNING_MANUAL_REVIEW)
    # genome warning does NOT blanket all candidates; flag drives the verdict
    assert verdict.iloc[0] == C.SAFETY_WARNING_MANUAL_REVIEW   # A flagged
    assert verdict.iloc[1] == C.SAFETY_NO_MAJOR_WARNING        # B clean
    assert verdict.iloc[2] == C.SAFETY_NOT_EVALUATED           # C not_candidate


def test_per_candidate_review_genome_hold_propagates():
    t = _cand_table()
    verdict = per_candidate_safety_review(t, genome_gate=C.SAFETY_HOLD_MAJOR_FLAG)
    assert verdict.iloc[0] == C.SAFETY_HOLD_MAJOR_FLAG
    assert verdict.iloc[1] == C.SAFETY_HOLD_MAJOR_FLAG
    assert verdict.iloc[2] == C.SAFETY_NOT_EVALUATED          # not_candidate still skipped
