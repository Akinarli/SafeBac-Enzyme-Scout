"""antiSMASH biosynthetic gene cluster (BGC) warning parser (V2).

Reads an antiSMASH output directory or a summary JSON and reports the number of BGC
regions and their cluster types. A detected BGC means manual review may be needed — it is
not a toxin/danger claim.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
from typing import Optional

import pandas as pd

from .. import constants as C
from ..io_utils import expand

ANTISMASH_COLUMNS = ["num_bgc_regions", "cluster_types", "bgc_warning_status"]
ANTISMASH_REGION_COLUMNS = ["region_id", "contig", "start", "end", "cluster_types"]
ANTISMASH_PER_PROTEIN_COLUMNS = ["protein_id", "bgc_region_id", "bgc_cluster_types"]


def _iter_region_areas(path: Path):
    """Yield (contig, start, end, products) for every antiSMASH area in a JSON file."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return
    if not isinstance(data, dict):
        return
    for rec in data.get("records", []) or []:
        contig = rec.get("id", "")
        for area in rec.get("areas", []) or []:
            start, end = area.get("start"), area.get("end")
            if start is None or end is None:
                continue
            products = [str(p) for p in area.get("products", []) or []]
            yield contig, int(start), int(end), products


def parse_antismash_regions(filepath: Optional[str | os.PathLike]) -> pd.DataFrame:
    """Extract BGC regions as genomic intervals with their cluster (product) types."""
    path = expand(filepath)
    if path is None or not path.exists():
        return pd.DataFrame(columns=ANTISMASH_REGION_COLUMNS)
    json_files = sorted(path.glob("*.json")) if path.is_dir() else ([path] if path.suffix == ".json" else [])
    rows: list[dict] = []
    for jf in json_files:
        for i, (contig, start, end, products) in enumerate(_iter_region_areas(jf), 1):
            rows.append(
                {
                    "region_id": f"{contig}_region{i:03d}",
                    "contig": contig,
                    "start": start,
                    "end": end,
                    "cluster_types": "; ".join(products),
                }
            )
    return pd.DataFrame(rows, columns=ANTISMASH_REGION_COLUMNS)


def map_proteins_to_bgc(coords_df, regions_df: pd.DataFrame) -> pd.DataFrame:
    """Map proteins to the BGC region(s) they fall within (one row per protein).

    Uses genome coordinates (``coords_df`` from
    :func:`safebac.safety.genome_coords.load_protein_coords`). A protein inside multiple
    regions gets its region ids / cluster types aggregated.
    """
    from .genome_coords import proteins_in_interval

    if regions_df is None or regions_df.empty or coords_df is None or coords_df.empty:
        return pd.DataFrame(columns=ANTISMASH_PER_PROTEIN_COLUMNS)

    agg: dict[str, dict] = {}
    for _, reg in regions_df.iterrows():
        for pid in proteins_in_interval(str(reg["contig"]), int(reg["start"]), int(reg["end"]), coords_df):
            entry = agg.setdefault(pid, {"regions": [], "types": []})
            entry["regions"].append(str(reg["region_id"]))
            for t in str(reg["cluster_types"]).split("; "):
                if t and t not in entry["types"]:
                    entry["types"].append(t)

    rows = [
        {
            "protein_id": pid,
            "bgc_region_id": "; ".join(v["regions"]),
            "bgc_cluster_types": "; ".join(v["types"]),
        }
        for pid, v in agg.items()
    ]
    return pd.DataFrame(rows, columns=ANTISMASH_PER_PROTEIN_COLUMNS)


def _load_json_records(path: Path) -> list[dict]:
    """Collect region records from an antiSMASH JSON (best-effort, schema-tolerant)."""
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return []
    records: list[dict] = []
    # antiSMASH JSON nests regions under records[].areas / features; be tolerant.
    if isinstance(data, dict):
        for rec in data.get("records", []) or []:
            for area in rec.get("areas", []) or []:
                records.append({"products": area.get("products", [])})
    return records


def parse_antismash(filepath: Optional[str | os.PathLike]) -> pd.DataFrame:
    """Parse an antiSMASH directory or JSON file into a one-row BGC summary."""
    path = expand(filepath)
    if path is None or not path.exists():
        return pd.DataFrame(
            [{"num_bgc_regions": 0, "cluster_types": "", "bgc_warning_status": C.SAFETY_NOT_EVALUATED}],
            columns=ANTISMASH_COLUMNS,
        )

    json_files: list[Path] = []
    if path.is_dir():
        json_files = sorted(path.glob("*.json"))
    elif path.suffix == ".json":
        json_files = [path]

    cluster_types: list[str] = []
    for jf in json_files:
        for rec in _load_json_records(jf):
            for prod in rec.get("products", []):
                cluster_types.append(str(prod))

    num = len(cluster_types)
    status = C.SAFETY_WARNING_MANUAL_REVIEW if num else C.SAFETY_NO_MAJOR_WARNING
    return pd.DataFrame(
        [
            {
                "num_bgc_regions": num,
                "cluster_types": "; ".join(sorted(set(cluster_types))),
                "bgc_warning_status": status,
            }
        ],
        columns=ANTISMASH_COLUMNS,
    )
