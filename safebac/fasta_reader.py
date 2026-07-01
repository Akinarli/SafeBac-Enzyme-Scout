"""FASTA reader.

Produces a tidy DataFrame of protein records. Headers are split into a short
``protein_id`` (first whitespace token after ``>``) and the remaining ``description``.
"""

from __future__ import annotations

import os
from typing import Optional

import pandas as pd

from .io_utils import expand

FASTA_COLUMNS = ["protein_id", "description", "sequence", "length"]


def read_fasta(filepath: str | os.PathLike, allow_duplicates: bool = False) -> pd.DataFrame:
    """Read a protein FASTA file into a DataFrame.

    Parameters
    ----------
    filepath:
        Path to a FASTA file (``~`` and env vars are expanded).
    allow_duplicates:
        If ``False`` (default), a repeated ``protein_id`` raises ``ValueError``.

    Returns
    -------
    DataFrame with columns ``protein_id, description, sequence, length``.

    Raises
    ------
    FileNotFoundError
        If the file does not exist.
    ValueError
        If the file is empty / contains no records, has sequence before any header,
        or (unless ``allow_duplicates``) contains duplicate protein IDs.
    """
    path = expand(filepath)
    if path is None or not path.exists():
        raise FileNotFoundError(f"FASTA file not found: {filepath}")

    records: list[dict] = []
    current_id: Optional[str] = None
    current_desc: str = ""
    current_seq: list[str] = []

    def _flush() -> None:
        if current_id is not None:
            seq = "".join(current_seq)
            records.append(
                {
                    "protein_id": current_id,
                    "description": current_desc,
                    "sequence": seq,
                    "length": len(seq),
                }
            )

    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n").rstrip("\r")
            if not line.strip():
                continue
            if line.startswith(">"):
                _flush()
                header = line[1:].strip()
                parts = header.split(maxsplit=1)
                current_id = parts[0] if parts else ""
                current_desc = parts[1] if len(parts) > 1 else ""
                current_seq = []
            else:
                if current_id is None:
                    raise ValueError(
                        f"sequence data found before any '>' header in {filepath}"
                    )
                current_seq.append(line.strip())
    _flush()

    if not records:
        raise ValueError(f"no FASTA records found in {filepath} (empty file?)")

    df = pd.DataFrame(records, columns=FASTA_COLUMNS)

    dup_mask = df["protein_id"].duplicated(keep=False)
    if dup_mask.any() and not allow_duplicates:
        dups = sorted(df.loc[dup_mask, "protein_id"].unique())
        raise ValueError(f"duplicate protein IDs in {filepath}: {dups}")

    return df
