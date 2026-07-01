"""MMseqs2 novelty classifier (pure-python cluster-TSV parsing)."""

from safebac import constants as C
from safebac.ml.mmseqs_novelty import classify_novelty, load_cluster_tsv, NOVELTY_COLUMNS


def _write_clusters(tmp_path):
    # rep<TAB>member ; REF is a reference enzyme, C1 co-clusters with REF, C2/C3 are alone
    p = tmp_path / "clusters_cluster.tsv"
    p.write_text(
        "REF\tREF\n"
        "REF\tC1\n"      # C1 clusters with the reference
        "C2\tC2\n"       # C2 is its own cluster (no reference)
        "C3\tC3\n"
    )
    return p


def test_load_cluster_tsv(tmp_path):
    lut = load_cluster_tsv(_write_clusters(tmp_path))
    assert lut["C1"] == "REF" and lut["C2"] == "C2"


def test_novelty_categories(tmp_path):
    cl = _write_clusters(tmp_path)
    out = classify_novelty(
        cl,
        reference_ids=["REF"],
        candidate_ids=["C1", "C2", "C3"],
        family_supported_ids=["C2"],   # C2 has family evidence, C3 does not
    )
    assert list(out.columns) == NOVELTY_COLUMNS
    cat = dict(zip(out["protein_id"], out["novelty_category"]))
    assert cat["C1"] == C.NOVELTY_KNOWN_LIKE                      # clusters with reference
    assert cat["C2"] == C.NOVELTY_DIVERGENT_FAMILY_SUPPORTED      # alone but family-supported
    assert cat["C3"] == C.NOVELTY_UNKNOWN_MANUAL_REVIEW           # alone, no family evidence
