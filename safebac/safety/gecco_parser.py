"""GECCO biosynthetic gene cluster parser (fast antiSMASH alternative, V2).

GECCO (https://gecco.embl.de) predicts BGCs with a CRF model in seconds-to-minutes versus
antiSMASH's minutes-to-tens-of-minutes. Its ``*.clusters.tsv`` lists each predicted cluster
with a contig (``sequence_id``), 1-based ``start``/``end`` and a predicted ``type``.

This adapter emits the SAME schema as
:func:`safebac.safety.antismash_parser.parse_antismash_regions`
(``region_id, contig, start, end, cluster_types``) so the downstream per-protein mapping
(:func:`safebac.safety.antismash_parser.map_proteins_to_bgc`) and the safety gate work
unchanged. GECCO is a predictor (faster, less curated); antiSMASH remains the publication
standard. A BGC is a manual-review signal, never a danger claim.
"""

from __future__ import annotations

import os

import pandas as pd

from .. import constants as C
from ..io_utils import expand
from .antismash_parser import ANTISMASH_COLUMNS, ANTISMASH_REGION_COLUMNS


def parse_gecco_clusters(filepath: str | os.PathLike) -> pd.DataFrame:
    """Parse a GECCO ``*.clusters.tsv`` into the shared BGC-region schema.

    Header-driven (column order varies across GECCO versions). Returns an empty,
    well-formed frame if the file is missing.
    """
    path = expand(filepath)
    if path is None or not path.exists():
        return pd.DataFrame(columns=ANTISMASH_REGION_COLUMNS)

    raw = pd.read_csv(path, sep="\t", dtype=str, engine="python").fillna("")
    if raw.empty:
        return pd.DataFrame(columns=ANTISMASH_REGION_COLUMNS)

    cols = {c.strip().lower(): c for c in raw.columns}
    contig_c = cols.get("sequence_id") or cols.get("seqid") or list(raw.columns)[0]
    start_c = cols.get("start")
    end_c = cols.get("end")
    type_c = cols.get("type") or cols.get("types")
    bgc_c = cols.get("bgc_id") or cols.get("cluster_id")
    if not (start_c and end_c):
        return pd.DataFrame(columns=ANTISMASH_REGION_COLUMNS)

    rows: list[dict] = []
    for i, r in enumerate(raw.itertuples(index=False), 1):
        rd = dict(zip(raw.columns, r))
        try:
            start, end = int(float(rd[start_c])), int(float(rd[end_c]))
        except (ValueError, TypeError):
            continue
        contig = str(rd[contig_c]).strip()
        # GECCO 'type' may be a ';'-joined hybrid (e.g. "Polyketide;NRP"); normalise spacing.
        ctype = str(rd[type_c]).strip() if type_c else ""
        ctype = "; ".join(t.strip() for t in ctype.replace(",", ";").split(";") if t.strip())
        region_id = str(rd[bgc_c]).strip() if bgc_c and str(rd[bgc_c]).strip() else f"{contig}_gecco{i:03d}"
        rows.append(
            {
                "region_id": region_id,
                "contig": contig,
                "start": min(start, end),
                "end": max(start, end),
                "cluster_types": ctype or "unknown",
            }
        )
    return pd.DataFrame(rows, columns=ANTISMASH_REGION_COLUMNS)


def gecco_regions_summary(regions_df: pd.DataFrame) -> pd.DataFrame:
    """One-row BGC summary (matching antiSMASH's schema) for the genome safety gate."""
    if regions_df is None or regions_df.empty:
        return pd.DataFrame(
            [{"num_bgc_regions": 0, "cluster_types": "", "bgc_warning_status": C.SAFETY_NOT_EVALUATED}],
            columns=ANTISMASH_COLUMNS,
        )
    types = sorted({t for row in regions_df["cluster_types"] for t in str(row).split("; ") if t})
    return pd.DataFrame(
        [
            {
                "num_bgc_regions": int(len(regions_df)),
                "cluster_types": "; ".join(types),
                "bgc_warning_status": C.SAFETY_WARNING_MANUAL_REVIEW if len(regions_df) else C.SAFETY_NO_MAJOR_WARNING,
            }
        ],
        columns=ANTISMASH_COLUMNS,
    )
