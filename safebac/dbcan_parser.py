"""dbCAN ``overview.tsv`` parser.

The run_dbCAN ``overview.tsv`` layout has shifted across versions, so this parser is
header-driven rather than position-driven. It identifies the gene-ID column, the
per-tool prediction columns (HMMER / dbCAN_hmm, dbCAN_sub, DIAMOND) and the
``#ofTools`` consensus column when present.

Threshold handling follows the spec strictly: we *never invent a threshold*. When a
tool-consensus count is available we use it; otherwise the row is flagged
``manual_review`` / ``not_available``.
"""

from __future__ import annotations

import os
import re
from typing import Optional

import pandas as pd

from . import constants as C
from .io_utils import expand, missing_input_frame, to_int

DBCAN_COLUMNS = [
    "protein_id",
    "cazyme_family",
    "tool_support",
    "raw_annotation",
    "threshold_status",
    "predicted_substrate",
    "ec_number",
    "evidence_source",
]

# CAZyme family token, e.g. GH13, GH10, PL1, CE8, CBM50, GT2. Optional subfamily and
# coordinate suffixes (GH13_e1, GH13(1-100)) are stripped to the base family.
_FAMILY_RE = re.compile(r"\b((?:GH|GT|PL|CE|AA|CBM)\d+)")

_GENE_ID_CANDIDATES = {"gene id", "geneid", "gene_id", "protein_id", "query", "#gene id"}
_TOOL_COL_CANDIDATES = {
    "hmmer",
    "dbcan_hmm",
    "dbcan-hmm",
    "ecami",
    "dbcan_sub",
    "dbcansub",
    "dbcan-sub",
    "diamond",
}
_NTOOLS_CANDIDATES = {"#oftools", "number of tools", "ntools", "#ofools"}


def _extract_families(cell: Optional[str]) -> list[str]:
    if cell is None:
        return []
    s = str(cell).strip()
    if s in {"", "-", "N", "NA", "nan"}:
        return []
    return _FAMILY_RE.findall(s)


def parse_dbcan_overview(
    filepath: Optional[str | os.PathLike],
    min_tool_consensus: int = 2,
) -> pd.DataFrame:
    """Parse a dbCAN ``overview.tsv`` into a tidy per-family DataFrame.

    Returns one row per (protein, CAZyme family). If ``filepath`` is ``None`` or the
    file is missing, an empty (well-formed) frame is returned — dbCAN was *not
    evaluated*, which is not the same as "no CAZyme".
    """
    path = expand(filepath)
    if path is None or not path.exists():
        return missing_input_frame(DBCAN_COLUMNS)

    raw = pd.read_csv(path, sep="\t", dtype=str, engine="python", skip_blank_lines=True)
    raw = raw.fillna("")
    if raw.empty:
        return missing_input_frame(DBCAN_COLUMNS)

    lower_map = {c: c.strip().lower() for c in raw.columns}

    gene_col = next((c for c, lc in lower_map.items() if lc in _GENE_ID_CANDIDATES), raw.columns[0])
    tool_cols = [c for c, lc in lower_map.items() if lc in _TOOL_COL_CANDIDATES]
    ntools_col = next((c for c, lc in lower_map.items() if lc in _NTOOLS_CANDIDATES), None)
    # dbCAN's own predicted substrate / EC number (present in newer overview.tsv).
    substrate_col = next((c for c, lc in lower_map.items() if lc == "substrate"), None)
    ec_col = next((c for c, lc in lower_map.items() if lc in {"ec#", "ec"}), None)

    def _clean(val):
        s = str(val).strip()
        return "" if s in {"-", "N", "NA", "nan", "-|-|-"} else s

    rows: list[dict] = []
    for _, r in raw.iterrows():
        protein_id = str(r[gene_col]).strip()
        if not protein_id:
            continue

        # Gather families per tool to know which tools support each family.
        family_to_tools: dict[str, list[str]] = {}
        for tc in tool_cols:
            for fam in _extract_families(r[tc]):
                family_to_tools.setdefault(fam, []).append(tc)

        n_tools = to_int(r[ntools_col]) if ntools_col is not None else None
        raw_annotation = " | ".join(f"{tc}:{r[tc]}" for tc in tool_cols) if tool_cols else ""
        substrate = _clean(r[substrate_col]) if substrate_col is not None else ""
        ec_raw = _clean(r[ec_col]) if ec_col is not None else ""
        # dbCAN EC# looks like "3.2.1.1:8|3.2.1.1:20"; keep unique EC codes only.
        ec_codes = list(dict.fromkeys(re.findall(r"\d+\.\d+\.\d+\.\d+", ec_raw)))
        ec_number = "; ".join(ec_codes)

        if not family_to_tools:
            continue

        for fam, tools in sorted(family_to_tools.items()):
            # Prefer the explicit #ofTools consensus; otherwise fall back to how many
            # tool columns reported this family.
            consensus = n_tools if n_tools is not None else len(set(tools))

            if n_tools is None and not tool_cols:
                # No way to judge consensus -> never invent a threshold.
                threshold_status = C.NOT_AVAILABLE
            elif consensus >= min_tool_consensus:
                threshold_status = C.FAMILY_SUPPORTED
            else:
                threshold_status = C.MANUAL_REVIEW

            rows.append(
                {
                    "protein_id": protein_id,
                    "cazyme_family": fam,
                    "tool_support": consensus,
                    "raw_annotation": raw_annotation,
                    "threshold_status": threshold_status,
                    "predicted_substrate": substrate,
                    "ec_number": ec_number,
                    "evidence_source": "dbCAN",
                }
            )

    if not rows:
        return missing_input_frame(DBCAN_COLUMNS)
    return pd.DataFrame(rows, columns=DBCAN_COLUMNS)
