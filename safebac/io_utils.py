"""Shared I/O helpers for SafeBac-EnzymeScout.

Design rule: a *missing* optional input must never crash the pipeline and must never be
silently treated as a negative result. Parsers call :func:`missing_input_frame` to
produce a well-formed empty DataFrame with the expected columns, so downstream code sees
"not_evaluated" rather than a KeyError.
"""

from __future__ import annotations

import os
from pathlib import Path
from typing import Iterable, Optional

import pandas as pd


def expand(path: Optional[str | os.PathLike]) -> Optional[Path]:
    """Expand ``~`` and environment variables; return ``None`` for ``None``/empty."""
    if path is None:
        return None
    s = str(path).strip()
    if not s:
        return None
    return Path(os.path.expanduser(os.path.expandvars(s)))


def resolve_existing(path: Optional[str | os.PathLike]) -> Optional[Path]:
    """Return an existing :class:`Path`, or ``None`` if missing/unspecified.

    A specified-but-missing path is treated the same as an unspecified one for optional
    inputs (returns ``None``). Callers that require a file should check separately.
    """
    p = expand(path)
    if p is None:
        return None
    return p if p.exists() else None


def missing_input_frame(columns: Iterable[str]) -> pd.DataFrame:
    """Empty DataFrame with the given columns (used when an input is absent)."""
    return pd.DataFrame(columns=list(columns))


def read_table(
    path: str | os.PathLike,
    sep: str = "\t",
    comment: Optional[str] = None,
    header: Optional[int | str] = "infer",
    names: Optional[list[str]] = None,
    dtype=str,
) -> pd.DataFrame:
    """Thin wrapper around :func:`pandas.read_csv` with safe defaults.

    Reads as strings by default so numeric look-alike IDs are preserved and no implicit
    type coercion changes evidence values. Blank lines are skipped.
    """
    p = expand(path)
    if p is None or not p.exists():
        raise FileNotFoundError(f"input file not found: {path}")
    return pd.read_csv(
        p,
        sep=sep,
        comment=comment,
        header=header,
        names=names,
        dtype=dtype,
        engine="python",
        skip_blank_lines=True,
    )


def to_float(value, default: Optional[float] = None) -> Optional[float]:
    """Best-effort float parse that never raises (returns ``default`` on failure)."""
    try:
        if value is None:
            return default
        s = str(value).strip()
        if s == "" or s.lower() in {"na", "nan", "none", "-"}:
            return default
        return float(s)
    except (TypeError, ValueError):
        return default


def to_int(value, default: Optional[int] = None) -> Optional[int]:
    """Best-effort int parse that never raises (returns ``default`` on failure)."""
    f = to_float(value, None)
    if f is None:
        return default
    return int(f)


def ensure_dir(path: str | os.PathLike) -> Path:
    """Create ``path`` (and parents) if needed; return it as a :class:`Path`."""
    p = expand(path)
    assert p is not None
    p.mkdir(parents=True, exist_ok=True)
    return p
