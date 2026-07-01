import pandas as pd

from safebac import constants as C
from safebac.safety.per_protein_safety import annotate_protein_safety, PER_PROTEIN_SAFETY_COLUMNS
from safebac.safety.vfdb_parser import parse_vfdb_per_protein, VFDB_PER_PROTEIN_COLUMNS


def test_per_protein_vfdb_parse(tmp_path):
    p = tmp_path / "vfdb.tsv"
    p.write_text(
        "P1\tVFG001\t90.0\t200\t1e-50\t300\tVFG001 (toxA) some toxin\n"
        "P1\tVFG002\t70.0\t180\t1e-20\t150\tVFG002 weaker hit\n"
        "P2\tVFG003\t85.0\t150\t1e-40\t250\tVFG003 (hblA) hemolysin\n"
    )
    df = parse_vfdb_per_protein(p)
    assert list(df.columns) == VFDB_PER_PROTEIN_COLUMNS
    assert set(df["protein_id"]) == {"P1", "P2"}
    assert "toxA" in df[df["protein_id"] == "P1"].iloc[0]["vfdb_top_hit"]


def test_overall_flag_combines_layers():
    vfdb = pd.DataFrame([{"protein_id": "P2", "vfdb_top_hit": "VFG003 hemolysin"}])
    amr = pd.DataFrame([{"protein_id": "P1", "amr_aro": "mphK", "amr_drug_class": "macrolide"}])
    bgc = pd.DataFrame([{"protein_id": "P4", "bgc_region_id": "r1", "bgc_cluster_types": "NRPS"}])
    out = annotate_protein_safety(["P1", "P2", "P3", "P4"], vfdb, amr, bgc)
    assert list(out.columns) == PER_PROTEIN_SAFETY_COLUMNS
    flag = dict(zip(out["protein_id"], out["per_protein_safety_flag"]))
    assert flag["P1"] == C.PROT_SAFETY_FLAGGED   # AMR
    assert flag["P2"] == C.PROT_SAFETY_FLAGGED   # VFDB
    assert flag["P4"] == C.PROT_SAFETY_FLAGGED   # BGC
    assert flag["P3"] == C.PROT_SAFETY_NO_FLAG   # evaluated, no hit
    # per-layer columns set correctly
    p1 = out[out["protein_id"] == "P1"].iloc[0]
    assert p1["amr_flag"] == C.PROT_SAFETY_AMR_FLAG
    assert p1["vfdb_flag"] == C.PROT_SAFETY_NO_FLAG


def test_not_evaluated_when_no_layers():
    out = annotate_protein_safety(["P1", "P2"], None, None, None)
    assert (out["per_protein_safety_flag"] == C.PROT_SAFETY_NOT_EVALUATED).all()
    assert (out["vfdb_flag"] == C.PROT_SAFETY_NOT_EVALUATED).all()
