"""GECCO BGC parser (fast antiSMASH alternative) — emits the shared region schema."""

from safebac import constants as C
from safebac.safety.antismash_parser import (
    ANTISMASH_REGION_COLUMNS,
    ANTISMASH_PER_PROTEIN_COLUMNS,
    map_proteins_to_bgc,
)
from safebac.safety.gecco_parser import gecco_regions_summary, parse_gecco_clusters
from safebac.safety.genome_coords import load_protein_coords


def test_parse_gecco_regions(examples_dir):
    regions = parse_gecco_clusters(examples_dir / "example_gecco_clusters.tsv")
    assert list(regions.columns) == ANTISMASH_REGION_COLUMNS
    assert len(regions) == 2
    r0 = regions.iloc[0]
    assert r0["contig"] == "demo_contig" and r0["start"] == 800 and r0["end"] == 1200
    assert r0["cluster_types"] == "Terpene"
    # hybrid type normalised
    assert regions.iloc[1]["cluster_types"] == "NRP; Polyketide"


def test_gecco_feeds_same_per_protein_mapping(examples_dir, tmp_path):
    coords = load_protein_coords(examples_dir / "example_genome.gff")
    regions = parse_gecco_clusters(examples_dir / "example_gecco_clusters.tsv")
    perprot = map_proteins_to_bgc(coords, regions)
    assert list(perprot.columns) == ANTISMASH_PER_PROTEIN_COLUMNS
    mp = dict(zip(perprot["protein_id"], perprot["bgc_cluster_types"]))
    # P3 (900-1100) sits in cluster_1 (800-1200) -> Terpene
    assert "Terpene" in mp.get("P3", "")


def test_gecco_summary_and_missing(examples_dir):
    regions = parse_gecco_clusters(examples_dir / "example_gecco_clusters.tsv")
    s = gecco_regions_summary(regions)
    assert s.iloc[0]["num_bgc_regions"] == 2
    assert s.iloc[0]["bgc_warning_status"] == C.SAFETY_WARNING_MANUAL_REVIEW
    # missing file -> empty regions + not_evaluated summary
    empty = parse_gecco_clusters(None)
    assert empty.empty
    assert gecco_regions_summary(empty).iloc[0]["bgc_warning_status"] == C.SAFETY_NOT_EVALUATED
