"""RGI / CARD AMR marker parser (V2).

Parses an RGI ``.txt`` (tab-separated) result. Reports a count of AMR hits and a
conservative warning status. A CARD/RGI hit requires interpretation — it neither
condemns nor approves a strain automatically.
"""

from __future__ import annotations

import os
from typing import Optional

import pandas as pd

from .. import constants as C
from ..io_utils import expand, missing_input_frame

RGI_COLUMNS = ["num_amr_hits", "top_amr_hits", "amr_warning_status"]
RGI_PER_PROTEIN_COLUMNS = ["protein_id", "amr_aro", "amr_cutoff", "amr_drug_class", "amr_gene_family"]

_DEFAULT_REPORTABLE_CUTOFFS = ("Perfect", "Strict")


def parse_rgi(
    filepath: Optional[str | os.PathLike],
    reportable_cutoffs: tuple[str, ...] = _DEFAULT_REPORTABLE_CUTOFFS,
) -> pd.DataFrame:
    """Parse an RGI tab-separated result file into a one-row summary."""
    path = expand(filepath)
    if path is None or not path.exists():
        return pd.DataFrame(
            [{"num_amr_hits": 0, "top_amr_hits": "", "amr_warning_status": C.SAFETY_NOT_EVALUATED}],
            columns=RGI_COLUMNS,
        )

    raw = pd.read_csv(path, sep="\t", dtype=str, engine="python").fillna("")
    cols = {c.strip().lower(): c for c in raw.columns}
    cutoff_col = cols.get("cut_off") or cols.get("cutoff")
    gene_col = cols.get("best_hit_aro") or cols.get("aro") or (raw.columns[0] if len(raw.columns) else None)

    if cutoff_col is not None:
        reportable = raw[raw[cutoff_col].isin(reportable_cutoffs)]
    else:
        reportable = raw

    num = len(reportable)
    top = "; ".join(reportable[gene_col].astype(str).head(5)) if gene_col is not None else ""

    if num == 0:
        status = C.SAFETY_NO_MAJOR_WARNING  # no major AMR marker among reportable cut-offs
    else:
        status = C.SAFETY_WARNING_MANUAL_REVIEW

    return pd.DataFrame(
        [{"num_amr_hits": num, "top_amr_hits": top, "amr_warning_status": status}],
        columns=RGI_COLUMNS,
    )


def parse_rgi_per_protein(
    filepath: Optional[str | os.PathLike],
    coords_df,
    reportable_cutoffs: tuple[str, ...] = _DEFAULT_REPORTABLE_CUTOFFS,
) -> pd.DataFrame:
    """Map each reportable RGI AMR hit to its RefSeq protein via genome coordinates.

    RGI ``ORF_ID`` is a gene-caller id, so we use the ``Contig``/``Start``/``Stop`` columns
    and overlap them against ``coords_df`` (from
    :func:`safebac.safety.genome_coords.load_protein_coords`). Returns an empty frame when
    RGI or the annotation is missing. Only ``reportable_cutoffs`` (Perfect/Strict) hits are
    mapped; Loose hits are excluded from per-protein flags.
    """
    from .genome_coords import map_interval_to_protein

    path = expand(filepath)
    if path is None or not path.exists() or coords_df is None or coords_df.empty:
        return pd.DataFrame(columns=RGI_PER_PROTEIN_COLUMNS)

    raw = pd.read_csv(path, sep="\t", dtype=str, engine="python").fillna("")
    cols = {c.strip().lower(): c for c in raw.columns}
    contig_c, start_c, stop_c = cols.get("contig"), cols.get("start"), cols.get("stop")
    cutoff_c = cols.get("cut_off") or cols.get("cutoff")
    aro_c = cols.get("best_hit_aro")
    drug_c = cols.get("drug class")
    fam_c = cols.get("amr gene family")
    if not (contig_c and start_c and stop_c):
        return pd.DataFrame(columns=RGI_PER_PROTEIN_COLUMNS)

    rows: list[dict] = []
    for _, r in raw.iterrows():
        if cutoff_c and r[cutoff_c] not in reportable_cutoffs:
            continue
        try:
            start, stop = int(float(r[start_c])), int(float(r[stop_c]))
        except (ValueError, TypeError):
            continue
        lo, hi = min(start, stop), max(start, stop)
        pid = map_interval_to_protein(str(r[contig_c]), lo, hi, coords_df)
        if pid is None:
            continue
        rows.append(
            {
                "protein_id": pid,
                "amr_aro": str(r[aro_c]) if aro_c else "",
                "amr_cutoff": str(r[cutoff_c]) if cutoff_c else "",
                "amr_drug_class": str(r[drug_c]) if drug_c else "",
                "amr_gene_family": str(r[fam_c]) if fam_c else "",
            }
        )

    if not rows:
        return pd.DataFrame(columns=RGI_PER_PROTEIN_COLUMNS)
    return pd.DataFrame(rows, columns=RGI_PER_PROTEIN_COLUMNS).drop_duplicates("protein_id")
