"""Per-protein safety linkage (V2).

Genome-level safety layers are linked to individual candidate proteins where possible:

* **VFDB** — DIAMOND ``qseqid`` is the candidate protein id (direct join).
* **RGI/CARD AMR** — mapped via genome coordinates (RGI ORF interval -> RefSeq protein),
  see :func:`safebac.safety.rgi_parser.parse_rgi_per_protein`.
* **antiSMASH BGC** — proteins falling inside a biosynthetic gene cluster region, mapped
  via genome coordinates, see :func:`safebac.safety.antismash_parser.map_proteins_to_bgc`.

Each layer contributes a per-protein flag column; ``per_protein_safety_flag`` is the
overall summary. A flag always means *manual review*, never a virulence / resistance /
toxicity claim — virulence factors and industrial enzymes share families, so homology and
cluster membership are expected and must be triaged by a human. Absence of a flag is not
an approval, and a layer that was not provided is reported as *not evaluated*.
"""

from __future__ import annotations

import pandas as pd

from .. import constants as C

PER_PROTEIN_SAFETY_COLUMNS = [
    "protein_id",
    "vfdb_flag",
    "amr_flag",
    "bgc_flag",
    "per_protein_safety_flag",
    "per_protein_safety_detail",
]


def _layer_lut(df, key_cols):
    """Map protein_id -> joined detail string for a per-protein layer (or None if absent)."""
    if df is None or df.empty:
        return None
    lut: dict[str, str] = {}
    for _, r in df.iterrows():
        detail = ", ".join(str(r[c]) for c in key_cols if c in df.columns and str(r[c]))
        lut[str(r["protein_id"])] = detail
    return lut


def annotate_protein_safety(
    protein_ids,
    vfdb_per_protein_df: pd.DataFrame | None = None,
    amr_per_protein_df: pd.DataFrame | None = None,
    bgc_per_protein_df: pd.DataFrame | None = None,
) -> pd.DataFrame:
    """Attach per-protein VFDB / AMR / BGC flags and an overall safety flag.

    Each ``*_per_protein_df`` is the output of its layer parser, or ``None`` / empty when
    that layer was not provided (then its flag is *not evaluated*).
    """
    ids = [str(p) for p in protein_ids]

    vfdb_lut = _layer_lut(vfdb_per_protein_df, ["vfdb_top_hit"])
    amr_lut = _layer_lut(amr_per_protein_df, ["amr_aro", "amr_drug_class"])
    bgc_lut = _layer_lut(bgc_per_protein_df, ["bgc_region_id", "bgc_cluster_types"])

    def _layer_flag(pid, lut, hit_flag):
        if lut is None:
            return C.PROT_SAFETY_NOT_EVALUATED, ""
        if pid in lut:
            return hit_flag, lut[pid]
        return C.PROT_SAFETY_NO_FLAG, ""

    rows: list[dict] = []
    for pid in ids:
        vf, vfd = _layer_flag(pid, vfdb_lut, C.PROT_SAFETY_VFDB_FLAG)
        am, amd = _layer_flag(pid, amr_lut, C.PROT_SAFETY_AMR_FLAG)
        bg, bgd = _layer_flag(pid, bgc_lut, C.PROT_SAFETY_BGC_FLAG)

        hits = []
        if vf == C.PROT_SAFETY_VFDB_FLAG:
            hits.append(f"VFDB: {vfd}")
        if am == C.PROT_SAFETY_AMR_FLAG:
            hits.append(f"AMR: {amd}")
        if bg == C.PROT_SAFETY_BGC_FLAG:
            hits.append(f"BGC: {bgd}")

        if hits:
            overall = C.PROT_SAFETY_FLAGGED
            detail = " | ".join(hits)
        elif all(f == C.PROT_SAFETY_NOT_EVALUATED for f in (vf, am, bg)):
            overall, detail = C.PROT_SAFETY_NOT_EVALUATED, "no per-protein safety layer provided"
        else:
            overall, detail = C.PROT_SAFETY_NO_FLAG, "no per-protein safety hit in provided sets"

        rows.append(
            {
                "protein_id": pid,
                "vfdb_flag": vf,
                "amr_flag": am,
                "bgc_flag": bg,
                "per_protein_safety_flag": overall,
                "per_protein_safety_detail": detail,
            }
        )

    return pd.DataFrame(rows, columns=PER_PROTEIN_SAFETY_COLUMNS)
