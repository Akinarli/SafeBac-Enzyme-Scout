import pytest

from safebac.fasta_reader import read_fasta, FASTA_COLUMNS


def test_reads_example_proteins(examples_dir):
    df = read_fasta(examples_dir / "example_proteins.faa")
    assert list(df.columns) == FASTA_COLUMNS
    assert len(df) == 5
    assert set(df["protein_id"]) == {"P1", "P2", "P3", "P4", "P5"}
    p1 = df[df["protein_id"] == "P1"].iloc[0]
    assert p1["length"] == len(p1["sequence"]) > 0
    assert "amylase" in p1["description"]


def test_missing_file_raises(tmp_path):
    with pytest.raises(FileNotFoundError):
        read_fasta(tmp_path / "nope.faa")


def test_empty_file_raises(tmp_path):
    p = tmp_path / "empty.faa"
    p.write_text("\n\n")
    with pytest.raises(ValueError):
        read_fasta(p)


def test_duplicate_ids_raise(tmp_path):
    p = tmp_path / "dup.faa"
    p.write_text(">P1 a\nMKL\n>P1 b\nMKV\n")
    with pytest.raises(ValueError):
        read_fasta(p)
    # allowed when explicitly permitted
    df = read_fasta(p, allow_duplicates=True)
    assert len(df) == 2
