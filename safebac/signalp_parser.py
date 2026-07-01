"""SignalP 6.0 ``prediction_results.txt`` parser.

The file is tab-separated with ``#`` comment/header lines. The first two data columns
are the protein ID and the prediction label (OTHER / SP / LIPO / TAT / TATLIPO / PILIN).
A free-text cleavage-site annotation ("CS pos: 23-24. ...") usually appears in the last
column.

Decision mapping (spec section 9.3) lives in :data:`safebac.constants.SIGNALP_DECISION`.
Raw probabilities, if present, are preserved but are **not** final scores.
"""

from __future__ import annotations

import os
import re
from typing import Optional

import pandas as pd

from . import constants as C
from .io_utils import expand, missing_input_frame

SIGNALP_COLUMNS = [
    "protein_id",
    "signalp_prediction",
    "signalp_status",
    "signal_peptide_type",
    "cleavage_site",
    "raw_line",
]

_CS_RE = re.compile(r"CS pos:\s*([0-9]+-[0-9]+)")


def _signal_peptide_type(prediction: str) -> str:
    pred = prediction.upper()
    if pred == "OTHER":
        return "none"
    if pred == "SP":
        return "Sec/SPI (classical signal peptide)"
    if pred == "LIPO":
        return "Sec/SPII (lipoprotein signal peptide)"
    if pred == "TAT":
        return "Tat/SPI (Tat signal peptide)"
    if pred == "TATLIPO":
        return "Tat/SPII (Tat lipoprotein signal peptide)"
    if pred == "PILIN":
        return "Sec/SPIII (pilin-like)"
    return "unknown"


def parse_signalp_results(filepath: Optional[str | os.PathLike]) -> pd.DataFrame:
    """Parse a SignalP 6.0 ``prediction_results.txt``.

    Returns an empty frame when ``filepath`` is ``None`` / missing (secretion not
    evaluated). Unknown prediction labels are mapped to ``manual_review``.
    """
    path = expand(filepath)
    if path is None or not path.exists():
        return missing_input_frame(SIGNALP_COLUMNS)

    rows: list[dict] = []
    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n").rstrip("\r")
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.split("\t")
            if len(fields) < 2:
                continue
            # SignalP may be run on FASTA with full descriptive headers; the ID column then
            # holds "<accession> <description ...>". Take the first whitespace token so the
            # protein_id matches fasta_reader / dbCAN / MEROPS (which use the bare accession).
            id_field = fields[0].strip()
            protein_id = id_field.split()[0] if id_field else ""
            prediction = fields[1].strip()
            if not protein_id:
                continue

            status = C.SIGNALP_DECISION.get(prediction.upper(), C.MANUAL_REVIEW)
            cs_match = _CS_RE.search(line)
            cleavage_site = cs_match.group(1) if cs_match else ""

            rows.append(
                {
                    "protein_id": protein_id,
                    "signalp_prediction": prediction,
                    "signalp_status": status,
                    "signal_peptide_type": _signal_peptide_type(prediction),
                    "cleavage_site": cleavage_site,
                    "raw_line": line,
                }
            )

    if not rows:
        return missing_input_frame(SIGNALP_COLUMNS)
    return pd.DataFrame(rows, columns=SIGNALP_COLUMNS)


# Classic prokaryotic lipobox consensus at the SPII cleavage site: [LVI][ASTVI][GAS]|C.
# The invariant, lipidated Cys sits a short distance into the sequence (signal peptide).
_LIPOBOX_RE = re.compile(r"[LVI][ASTVI][GAS]C")


def is_likely_lipoprotein(sequence: str, min_c: int = 11, max_c: int = 40) -> bool:
    """Heuristic lipobox detection in the N-terminal region.

    Returns True if a lipobox motif ``[LVI][ASTVI][GAS]C`` occurs with the conserved Cys
    between residues ``min_c`` and ``max_c`` (1-based). Lipoproteins are membrane-anchored,
    not freely secreted, so a DeepTMHMM ``SP`` hit that is really a lipoprotein should not be
    called ``secretion_supported``. Heuristic — a transparent flag, not a definitive call.
    """
    if not sequence:
        return False
    window = str(sequence)[: max_c]
    for m in _LIPOBOX_RE.finditer(window):
        cys_pos = m.end()  # 1-based position of the Cys (end of the 4-mer)
        if min_c <= cys_pos <= max_c:
            return True
    return False


def flag_lipoproteins(signalp_df: pd.DataFrame, protein_df: pd.DataFrame) -> pd.DataFrame:
    """Demote DeepTMHMM-derived ``SP`` calls that look like lipoproteins (license-free mode).

    Only affects rows whose prediction is exactly ``DeepTMHMM:SP`` (the fallback signal). If
    the protein's N-terminus carries a lipobox, its status drops from ``secretion_supported``
    to ``signal_peptide_detected_pathway_specific`` (uncertain) so membrane-anchored
    lipoproteins are not called extracellular. SignalP-provided rows are never touched.
    """
    if signalp_df is None or signalp_df.empty or protein_df is None or protein_df.empty:
        return signalp_df
    seqs = dict(zip(protein_df["protein_id"].astype(str), protein_df["sequence"].astype(str)))
    df = signalp_df.copy()
    for i, r in df.iterrows():
        if str(r.get("signalp_prediction")) != "DeepTMHMM:SP":
            continue
        if is_likely_lipoprotein(seqs.get(str(r["protein_id"]), "")):
            df.at[i, "signalp_status"] = C.SIGNAL_PEPTIDE_PATHWAY_SPECIFIC
            df.at[i, "signalp_prediction"] = "DeepTMHMM:SP(likely-lipoprotein)"
            df.at[i, "signal_peptide_type"] = "likely lipoprotein (lipobox); membrane-anchored"
    return df


def derive_secretion_from_deeptmhmm(tm_df: pd.DataFrame) -> pd.DataFrame:
    """Secretion fallback from DeepTMHMM when SignalP is not available (license-free mode).

    DeepTMHMM also classifies signal peptides (its ``deeptmhmm_type`` is SP / SP+TM / GLOB /
    TM / BETA) at SignalP-comparable detection recall, so when SignalP6 (licensed) is absent
    we derive a secretion signal from it:

    * type contains ``SP`` -> ``secretion_supported`` (prediction string ``DeepTMHMM:SP``).
      DeepTMHMM detects the signal peptide but does not resolve its type (Sec/SPI vs
      lipoprotein vs Tat), so the ``DeepTMHMM:SP`` label flags the pathway as unresolved —
      a few membrane-anchored lipoproteins may be included; all are validation candidates.
    * type without ``SP`` (GLOB/TM/BETA) -> ``secretion_not_supported``.

    Returns a SignalP-shaped DataFrame. Empty input -> empty (secretion stays not_evaluated).
    This is less granular than SignalP6; if SignalP6 output is supplied the pipeline uses it
    instead and results are unchanged (this fallback only runs when SignalP is absent).
    """
    if tm_df is None or tm_df.empty or "deeptmhmm_type" not in tm_df.columns:
        return missing_input_frame(SIGNALP_COLUMNS)

    rows: list[dict] = []
    for _, r in tm_df.iterrows():
        pid = str(r["protein_id"]).strip()
        if not pid:
            continue
        dtype = str(r.get("deeptmhmm_type", "")).upper()
        if "SP" in dtype:
            # DeepTMHMM detects a signal peptide at SignalP-comparable recall but does not
            # resolve its type (Sec/SPI vs lipoprotein vs Tat). We treat it as secretion
            # support so genuine secreted enzymes surface as extracellular candidates; the
            # 'DeepTMHMM:SP' prediction string flags that the pathway is unresolved (a few
            # lipoprotein/Tat proteins may be included — all are validation candidates).
            status = C.SECRETION_SUPPORTED
            pred = "DeepTMHMM:SP"
            sp_type = "DeepTMHMM signal peptide (Sec-type assumed; pathway not resolved)"
        else:
            status = C.SECRETION_NOT_SUPPORTED
            pred = f"DeepTMHMM:{dtype or 'NA'}"
            sp_type = "none"
        rows.append(
            {
                "protein_id": pid,
                "signalp_prediction": pred,
                "signalp_status": status,
                "signal_peptide_type": sp_type,
                "cleavage_site": "",
                "raw_line": f"derived_from_deeptmhmm_type={dtype}",
            }
        )

    if not rows:
        return missing_input_frame(SIGNALP_COLUMNS)
    return pd.DataFrame(rows, columns=SIGNALP_COLUMNS)
