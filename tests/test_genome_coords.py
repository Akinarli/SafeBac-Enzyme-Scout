"""Tests for coordinate mapping infra + RGI/antiSMASH per-protein linkage."""

import pandas as pd

from safebac.safety.genome_coords import (
    load_protein_coords,
    map_interval_to_protein,
    proteins_in_interval,
    COORD_COLUMNS,
)
from safebac.safety.rgi_parser import parse_rgi_per_protein, RGI_PER_PROTEIN_COLUMNS
from safebac.safety.antismash_parser import (
    parse_antismash_regions,
    map_proteins_to_bgc,
    ANTISMASH_REGION_COLUMNS,
    ANTISMASH_PER_PROTEIN_COLUMNS,
)


GFF = """##gff-version 3
NC_1\tRefSeq\tgene\t100\t500\t.\t+\t.\tID=gene-g1
NC_1\tRefSeq\tCDS\t100\t500\t.\t+\t0\tID=cds-NP_1;gene=amyX;protein_id=NP_1
NC_1\tRefSeq\tCDS\t800\t1200\t.\t-\t0\tID=cds-NP_2;gene=aprX;protein_id=NP_2
NC_1\tRefSeq\tCDS\t2000\t2600\t.\t+\t0\tID=cds-NP_3;protein_id=NP_3
"""


def _coords(tmp_path):
    p = tmp_path / "genomic.gff"
    p.write_text(GFF)
    return load_protein_coords(p)


def test_load_gff_coords(tmp_path):
    df = _coords(tmp_path)
    assert list(df.columns) == COORD_COLUMNS
    assert set(df["protein_id"]) == {"NP_1", "NP_2", "NP_3"}
    np1 = df[df["protein_id"] == "NP_1"].iloc[0]
    assert np1["start"] == 100 and np1["end"] == 500 and np1["gene"] == "amyX"


def test_interval_mapping(tmp_path):
    df = _coords(tmp_path)
    # overlaps NP_2 (800-1200)
    assert map_interval_to_protein("NC_1", 850, 1100, df) == "NP_2"
    # interval spanning two CDS returns the best-overlap one
    assert map_interval_to_protein("NC_1", 100, 520, df) == "NP_1"
    # wrong contig -> None
    assert map_interval_to_protein("NC_X", 100, 500, df) is None
    # region covering NP_1 and NP_2
    assert set(proteins_in_interval("NC_1", 50, 1300, df)) == {"NP_1", "NP_2"}


def test_rgi_per_protein_maps_by_coords(tmp_path):
    df = _coords(tmp_path)
    rgi = tmp_path / "rgi.txt"
    rgi.write_text(
        "ORF_ID\tContig\tStart\tStop\tCut_Off\tBest_Hit_ARO\tDrug Class\tAMR Gene Family\n"
        "NC_1_2 # 800 # 1200\tNC_1\t800\t1200\tStrict\tlmrB\tlincosamide\tABC-F\n"
        "NC_1_9 # 2000 # 2600\tNC_1\t2000\t2600\tLoose\tsomeLoose\tx\ty\n"
    )
    out = parse_rgi_per_protein(rgi, df)
    assert list(out.columns) == RGI_PER_PROTEIN_COLUMNS
    # Strict hit mapped to NP_2; Loose excluded
    assert list(out["protein_id"]) == ["NP_2"]
    assert out.iloc[0]["amr_aro"] == "lmrB"


def test_antismash_regions_and_protein_mapping(tmp_path):
    df = _coords(tmp_path)
    js = tmp_path / "genome.json"
    js.write_text(
        '{"records":[{"id":"NC_1","areas":['
        '{"start":50,"end":600,"products":["sactipeptide"]},'
        '{"start":1900,"end":2700,"products":["NRPS"]}]}]}'
    )
    regions = parse_antismash_regions(js)
    assert list(regions.columns) == ANTISMASH_REGION_COLUMNS
    assert len(regions) == 2
    perprot = map_proteins_to_bgc(df, regions)
    assert list(perprot.columns) == ANTISMASH_PER_PROTEIN_COLUMNS
    mp = dict(zip(perprot["protein_id"], perprot["bgc_cluster_types"]))
    assert mp["NP_1"] == "sactipeptide"   # NP_1 (100-500) in region 1 (50-600)
    assert mp["NP_3"] == "NRPS"            # NP_3 (2000-2600) in region 2 (1900-2700)
    assert "NP_2" not in mp                # NP_2 (800-1200) in neither region
