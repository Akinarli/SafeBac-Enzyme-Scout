"""VFDB virulence-factor reference-hit parser (V2).

Parses a DIAMOND tabular search against VFDB. A VFDB-like hit is a manual-review warning,
never an automatic virulence claim. Thresholds are optional and disabled by default.
"""

from __future__ import annotations

import os
from typing import Optional

import pandas as pd

from .. import constants as C
from ..io_utils import expand, to_float

VFDB_COLUMNS = ["num_vfdb_hits", "top_vfdb_hits", "vfdb_warning_status"]
VFDB_PER_PROTEIN_COLUMNS = ["protein_id", "vfdb_top_hit", "vfdb_pident", "vfdb_evalue"]

_DIAMOND_FIELDS = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "stitle"]


def _read_vfdb_raw(path):
    first = pd.read_csv(path, sep="\t", dtype=str, nrows=1, header=None, engine="python")
    has_header = str(first.iloc[0, 0]).strip().lower() == "qseqid"
    return pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        engine="python",
        header=0 if has_header else None,
        names=None if has_header else _DIAMOND_FIELDS,
    ).fillna("")


def parse_vfdb_per_protein(
    filepath: Optional[str | os.PathLike],
    thresholds_enabled: bool = False,
    min_pident: float = 80.0,
    max_evalue: float = 1e-10,
) -> pd.DataFrame:
    """Per-protein VFDB hits (best hit per query) so candidates can be flagged individually.

    The DIAMOND ``qseqid`` is the query protein ID (e.g. ``NP_387890.1``), which lets us
    link a virulence-factor-like hit to a specific candidate protein. Returns an empty
    frame when the file is missing.
    """
    path = expand(filepath)
    if path is None or not path.exists():
        return pd.DataFrame(columns=VFDB_PER_PROTEIN_COLUMNS)

    raw = _read_vfdb_raw(path)
    if raw.empty:
        return pd.DataFrame(columns=VFDB_PER_PROTEIN_COLUMNS)

    cols = {c.strip().lower(): c for c in raw.columns}
    q, s = cols.get("qseqid"), cols.get("sseqid")
    pid_col, ev_col = cols.get("pident"), cols.get("evalue")
    title_col = cols.get("stitle") or s

    if thresholds_enabled and pid_col and ev_col:
        raw = raw[raw[pid_col].map(lambda v: to_float(v, 0.0)) >= min_pident]
        raw = raw[raw[ev_col].map(lambda v: to_float(v, 1.0)) <= max_evalue]

    rows: list[dict] = []
    for _, r in raw.iterrows():
        pid = str(r[q]).strip().split()[0] if q else ""
        if not pid:
            continue
        rows.append(
            {
                "protein_id": pid,
                "vfdb_top_hit": str(r[title_col]) if title_col else "",
                "vfdb_pident": to_float(r[pid_col]) if pid_col else None,
                "vfdb_evalue": to_float(r[ev_col]) if ev_col else None,
            }
        )

    if not rows:
        return pd.DataFrame(columns=VFDB_PER_PROTEIN_COLUMNS)
    df = pd.DataFrame(rows, columns=VFDB_PER_PROTEIN_COLUMNS)
    # Keep best (lowest e-value, then highest pident) hit per protein.
    df = df.sort_values(["vfdb_evalue", "vfdb_pident"], ascending=[True, False], na_position="last")
    return df.drop_duplicates("protein_id", keep="first").reset_index(drop=True)


def parse_vfdb(
    filepath: Optional[str | os.PathLike],
    thresholds_enabled: bool = False,
    min_pident: float = 80.0,
    max_evalue: float = 1e-10,
) -> pd.DataFrame:
    """Parse a VFDB DIAMOND tabular file into a one-row summary."""
    path = expand(filepath)
    if path is None or not path.exists():
        return pd.DataFrame(
            [{"num_vfdb_hits": 0, "top_vfdb_hits": "", "vfdb_warning_status": C.SAFETY_NOT_EVALUATED}],
            columns=VFDB_COLUMNS,
        )

    raw = _read_vfdb_raw(path)

    if thresholds_enabled and {"pident", "evalue"}.issubset({c.lower() for c in raw.columns}):
        cols = {c.lower(): c for c in raw.columns}
        keep = raw[
            raw[cols["pident"]].map(lambda v: to_float(v, 0.0)) >= min_pident
        ]
        keep = keep[keep[cols["evalue"]].map(lambda v: to_float(v, 1.0)) <= max_evalue]
    else:
        keep = raw

    num = len(keep)
    title_col = next((c for c in keep.columns if c.lower() in {"stitle", "sseqid"}), keep.columns[0] if len(keep.columns) else None)
    top = "; ".join(keep[title_col].astype(str).head(5)) if title_col is not None and num else ""
    status = C.SAFETY_WARNING_MANUAL_REVIEW if num else C.SAFETY_NO_MAJOR_WARNING

    return pd.DataFrame(
        [{"num_vfdb_hits": num, "top_vfdb_hits": top, "vfdb_warning_status": status}],
        columns=VFDB_COLUMNS,
    )
