"""MEROPS DIAMOND hits parser.

Expected input is a DIAMOND tabular file (``merops_hits.tsv``) with columns::

    qseqid sseqid pident length evalue bitscore stitle

A raw DIAMOND hit is, by default, **not** treated as proof of protease activity. The
status is ``merops_hit_detected_manual_review`` unless the caller explicitly enables
thresholds (``thresholds_enabled=True``), in which case hits passing all configured
cut-offs become ``family_supported``.

MEROPS clan/family identifiers (e.g. ``S8``, ``M4``) are extracted from the subject id
or title when present, so the enzyme classifier can map them.
"""

from __future__ import annotations

import os
import re
from typing import Optional

import pandas as pd

from . import constants as C
from .io_utils import expand, missing_input_frame, to_float

MEROPS_COLUMNS = [
    "protein_id",
    "merops_subject_id",
    "merops_family",
    "pident",
    "alignment_length",
    "evalue",
    "bitscore",
    "subject_title",
    "merops_status",
    "evidence_source",
]

_DIAMOND_FIELDS = ["qseqid", "sseqid", "pident", "length", "evalue", "bitscore", "stitle"]

# MEROPS identifier like S08.034 or clan/family tokens S8, M4, A1, C1, T1 embedded in text.
_MEROPS_ID_RE = re.compile(r"\b([ASCGMNPTU]\d{1,2})(?:\.\d+)?\b")


def _extract_family(*texts: Optional[str]) -> str:
    for t in texts:
        if not t:
            continue
        m = _MEROPS_ID_RE.search(str(t))
        if m:
            # Normalise S08 -> S8 (strip leading zero in the numeric part).
            letter, num = m.group(1)[0], m.group(1)[1:]
            return f"{letter}{int(num)}"
    return ""


def parse_merops_hits(
    filepath: Optional[str | os.PathLike],
    thresholds_enabled: bool = False,
    min_pident: float = 40.0,
    max_evalue: float = 1e-5,
    min_bitscore: float = 50.0,
) -> pd.DataFrame:
    """Parse a MEROPS DIAMOND tabular file.

    If ``filepath`` is ``None`` / missing, returns an empty frame (MEROPS not evaluated).
    With ``thresholds_enabled=False`` (default) every hit is
    ``merops_hit_detected_manual_review``.
    """
    path = expand(filepath)
    if path is None or not path.exists():
        return missing_input_frame(MEROPS_COLUMNS)

    # Detect whether the file already carries a header row.
    first = pd.read_csv(path, sep="\t", dtype=str, nrows=1, header=None, engine="python")
    has_header = str(first.iloc[0, 0]).strip().lower() == "qseqid"

    raw = pd.read_csv(
        path,
        sep="\t",
        dtype=str,
        engine="python",
        header=0 if has_header else None,
        names=None if has_header else _DIAMOND_FIELDS,
        skip_blank_lines=True,
    ).fillna("")
    if raw.empty:
        return missing_input_frame(MEROPS_COLUMNS)

    # Normalise column access.
    cols = {c.strip().lower(): c for c in raw.columns}

    def col(name: str):
        return cols.get(name)

    rows: list[dict] = []
    for _, r in raw.iterrows():
        protein_id = str(r[col("qseqid")]).strip() if col("qseqid") else ""
        if not protein_id:
            continue
        sseqid = str(r[col("sseqid")]).strip() if col("sseqid") else ""
        stitle = str(r[col("stitle")]).strip() if col("stitle") else ""
        pident = to_float(r[col("pident")]) if col("pident") else None
        length = to_float(r[col("length")]) if col("length") else None
        evalue = to_float(r[col("evalue")]) if col("evalue") else None
        bitscore = to_float(r[col("bitscore")]) if col("bitscore") else None

        if thresholds_enabled:
            passes = (
                (pident is not None and pident >= min_pident)
                and (evalue is not None and evalue <= max_evalue)
                and (bitscore is not None and bitscore >= min_bitscore)
            )
            status = C.FAMILY_SUPPORTED if passes else C.MANUAL_REVIEW
        else:
            status = C.MEROPS_HIT_MANUAL_REVIEW

        rows.append(
            {
                "protein_id": protein_id,
                "merops_subject_id": sseqid,
                "merops_family": _extract_family(sseqid, stitle),
                "pident": pident,
                "alignment_length": int(length) if length is not None else None,
                "evalue": evalue,
                "bitscore": bitscore,
                "subject_title": stitle,
                "merops_status": status,
                "evidence_source": "MEROPS",
            }
        )

    if not rows:
        return missing_input_frame(MEROPS_COLUMNS)

    df = pd.DataFrame(rows, columns=MEROPS_COLUMNS)
    # Keep the single best (highest bitscore) hit per protein for classification clarity.
    df = (
        df.sort_values("bitscore", ascending=False, na_position="last")
        .drop_duplicates("protein_id", keep="first")
        .reset_index(drop=True)
    )
    return df
