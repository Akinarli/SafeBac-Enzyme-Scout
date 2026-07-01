"""Genome coordinate mapping infrastructure (V2).

Several safety layers are coordinate-based rather than keyed on the protein accession:

* **RGI/CARD** reports each AMR hit with a gene-caller ``ORF_ID`` plus contig/start/stop
  (its own Prodigal call), not the RefSeq ``NP_`` accession.
* **antiSMASH** reports biosynthetic gene cluster (BGC) *regions* as genomic intervals.

To link these to candidate proteins we need a ``protein_id -> (contig, start, end)`` map
from the genome annotation. This module builds that map from a RefSeq **GFF3** (preferred)
or a **GenBank** file, and provides interval-overlap helpers.

Coordinates are 1-based inclusive (GFF/GenBank convention); overlap is computed on closed
intervals.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Optional

import pandas as pd

from ..io_utils import expand

COORD_COLUMNS = ["protein_id", "gene", "contig", "start", "end", "strand"]


def _parse_gff_attributes(attr: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for field in attr.strip().split(";"):
        if "=" in field:
            k, v = field.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def _load_from_gff(path: Path) -> pd.DataFrame:
    rows: dict[str, dict] = {}
    with open(path, "r", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 9 or cols[2] != "CDS":
                continue
            attrs = _parse_gff_attributes(cols[8])
            pid = attrs.get("protein_id")
            if not pid:
                continue
            contig, start, end, strand = cols[0], int(cols[3]), int(cols[4]), cols[6]
            gene = attrs.get("gene", "")
            if pid in rows:  # multi-segment CDS: widen the span
                r = rows[pid]
                r["start"] = min(r["start"], start)
                r["end"] = max(r["end"], end)
            else:
                rows[pid] = {
                    "protein_id": pid,
                    "gene": gene,
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "strand": strand,
                }
    return pd.DataFrame(list(rows.values()), columns=COORD_COLUMNS)


def _load_from_genbank(path: Path) -> pd.DataFrame:
    from Bio import SeqIO  # local import; biopython is a core dep

    rows: list[dict] = []
    for record in SeqIO.parse(str(path), "genbank"):
        for feat in record.features:
            if feat.type != "CDS":
                continue
            pid = feat.qualifiers.get("protein_id", [None])[0]
            if not pid:
                continue
            rows.append(
                {
                    "protein_id": pid,
                    "gene": feat.qualifiers.get("gene", [""])[0],
                    "contig": record.id,
                    "start": int(feat.location.start) + 1,  # BioPython is 0-based start
                    "end": int(feat.location.end),
                    "strand": "+" if feat.location.strand == 1 else "-",
                }
            )
    return pd.DataFrame(rows, columns=COORD_COLUMNS)


def load_protein_coords(filepath: str | os.PathLike) -> pd.DataFrame:
    """Build a ``protein_id -> (contig, start, end, strand)`` table from GFF3 or GenBank.

    File type is chosen by extension (``.gff``/``.gff3`` -> GFF, else GenBank).
    """
    path = expand(filepath)
    if path is None or not path.exists():
        raise FileNotFoundError(f"genome annotation not found: {filepath}")
    suffix = path.suffix.lower()
    if suffix in {".gff", ".gff3"}:
        return _load_from_gff(path)
    return _load_from_genbank(path)


def _overlap(a0: int, a1: int, b0: int, b1: int) -> int:
    """Length of overlap between closed intervals [a0,a1] and [b0,b1] (0 if disjoint)."""
    return max(0, min(a1, b1) - max(a0, b0) + 1)


def map_interval_to_protein(
    contig: str, start: int, end: int, coords_df: pd.DataFrame
) -> Optional[str]:
    """Return the protein_id whose CDS best overlaps the given interval (same contig)."""
    if coords_df is None or coords_df.empty:
        return None
    same = coords_df[coords_df["contig"] == contig]
    best_pid, best_ov = None, 0
    for _, r in same.iterrows():
        ov = _overlap(int(start), int(end), int(r["start"]), int(r["end"]))
        if ov > best_ov:
            best_ov, best_pid = ov, r["protein_id"]
    return best_pid


def proteins_in_interval(
    contig: str, start: int, end: int, coords_df: pd.DataFrame
) -> list[str]:
    """Return all protein_ids whose CDS overlaps the given interval (same contig)."""
    if coords_df is None or coords_df.empty:
        return []
    same = coords_df[coords_df["contig"] == contig]
    hits: list[str] = []
    for _, r in same.iterrows():
        if _overlap(int(start), int(end), int(r["start"]), int(r["end"])) > 0:
            hits.append(r["protein_id"])
    return hits
