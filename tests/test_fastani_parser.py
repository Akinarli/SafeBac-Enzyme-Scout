from safebac.safety.fastani_parser import parse_fastani, FASTANI_COLUMNS


def test_parses_closest_reference(examples_dir):
    df = parse_fastani(examples_dir / "example_fastani.tsv")
    assert list(df.columns) == FASTANI_COLUMNS
    row = df.iloc[0]
    assert "bsubtilis_168" in row["closest_reference"]
    assert row["ani"] == 100.0
    assert row["taxonomy_status"] == "species_level_match_supported"
    # closest ref is subtilis -> no cereus warning from this panel
    assert row["bcereus_group_warning"] == "no_bcereus_group_warning_from_provided_panel"


def test_cereus_warning(tmp_path):
    p = tmp_path / "ani.tsv"
    p.write_text("q.fna\t/refs/bcereus_ATCC14579.fna\t98.7\t1400\t1450\n")
    df = parse_fastani(p)
    assert df.iloc[0]["bcereus_group_warning"] == "bacillus_cereus_group_warning"


def test_missing_returns_empty():
    assert parse_fastani(None).empty
