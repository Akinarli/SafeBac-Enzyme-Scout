import pandas as pd

from safebac import constants as C
from safebac.substrate_mapper import load_substrate_rules, map_substrates, SUBSTRATE_COLUMNS


def test_maps_classes(data_dir):
    rules = load_substrate_rules(data_dir / "substrate_rules.csv")
    candidates = pd.DataFrame(
        {"protein_id": ["P1", "P2", "P3", "P4", "P5"],
         "enzyme_class": ["amylase", "xylanase", "pectinase", "protease", ""]}
    )
    df = map_substrates(candidates, rules)
    assert list(df.columns) == SUBSTRATE_COLUMNS
    mp = dict(zip(df["protein_id"], df["matched_side_stream"]))
    assert mp["P1"] == "starch-rich waste"
    assert mp["P2"] == "xylan-rich plant residue"
    assert mp["P3"] == "pectin-rich fruit waste"
    assert mp["P4"] == "protein-rich waste"
    # no class -> not evaluated, no side stream
    p5 = df[df["protein_id"] == "P5"].iloc[0]
    assert p5["substrate_match_status"] == C.SUBSTRATE_NOT_EVALUATED


def test_supported_status(data_dir):
    rules = load_substrate_rules(data_dir / "substrate_rules.csv")
    candidates = pd.DataFrame({"protein_id": ["P1"], "enzyme_class": ["amylase"]})
    df = map_substrates(candidates, rules)
    assert df.iloc[0]["substrate_match_status"] == C.SUBSTRATE_SUPPORTED
