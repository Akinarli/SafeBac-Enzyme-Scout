"""DeepTMHMM ``predicted_topologies.3line`` parser.

The ``.3line`` format is, per protein::

    >protein_id | PREDICTED_TYPE
    AMINOACIDSEQUENCE
    TOPOLOGYSTRING

The topology string uses single-letter per-residue labels: ``I`` inside, ``O`` outside,
``M`` alpha-helical membrane, ``B`` beta-strand membrane, ``S`` signal peptide,
``P`` periplasm. The number of transmembrane regions is the number of contiguous runs of
membrane labels (``M`` or ``B``).

A protein with >= :data:`safebac.constants.MULTIPASS_TM_THRESHOLD` TM regions raises a
``membrane_associated_warning``; 0 or 1 region passes membrane exclusion; a missing file
means membrane topology was *not evaluated*.
"""

from __future__ import annotations

import os
import re
from typing import Optional

import pandas as pd

from . import constants as C
from .io_utils import expand, missing_input_frame

DEEPTMHMM_COLUMNS = [
    "protein_id",
    "deeptmhmm_type",
    "topology_raw",
    "tm_status",
    "number_of_tm_regions",
    "membrane_interpretation",
]

_TM_RUN_RE = re.compile(r"[MB]+")
_TOPO_ALPHABET = set("IOMBSP")


def _count_tm_regions(topology: str) -> int:
    return len(_TM_RUN_RE.findall(topology or ""))


def _pick_topology_line(lines: list[str]) -> str:
    """Choose the topology line from the sequence/topology pair.

    The topology string draws from a tiny alphabet (IOMBSP); the amino-acid sequence does
    not. We pick the line whose characters are entirely within the topology alphabet; if
    both/neither qualify we fall back to the last line (3line convention).
    """
    candidates = [ln for ln in lines if ln and set(ln.upper()) <= _TOPO_ALPHABET]
    if candidates:
        return candidates[-1]
    return lines[-1] if lines else ""


def parse_deeptmhmm_topologies(filepath: Optional[str | os.PathLike]) -> pd.DataFrame:
    """Parse a DeepTMHMM ``.3line`` file into a per-protein topology DataFrame."""
    path = expand(filepath)
    if path is None or not path.exists():
        return missing_input_frame(DEEPTMHMM_COLUMNS)

    # Group lines by header.
    groups: list[tuple[str, str, list[str]]] = []  # (protein_id, header_label, body_lines)
    pid: Optional[str] = None
    label = ""
    body: list[str] = []

    def _flush() -> None:
        if pid is not None:
            groups.append((pid, label, list(body)))

    with open(path, "r", encoding="utf-8") as fh:
        for raw in fh:
            line = raw.rstrip("\n").rstrip("\r").strip()
            if not line:
                continue
            if line.startswith(">"):
                _flush()
                header = line[1:].strip()
                if "|" in header:
                    left, right = header.split("|", 1)
                    pid = left.strip().split()[0] if left.strip() else ""
                    label = right.strip()
                else:
                    pid = header.split()[0] if header else ""
                    label = ""
                body = []
            else:
                body.append(line)
    _flush()

    if not groups:
        return missing_input_frame(DEEPTMHMM_COLUMNS)

    rows: list[dict] = []
    for protein_id, header_label, body_lines in groups:
        if not protein_id:
            continue
        topology = _pick_topology_line(body_lines)
        n_tm = _count_tm_regions(topology)

        if n_tm >= C.MULTIPASS_TM_THRESHOLD:
            tm_status = C.MEMBRANE_ASSOCIATED_WARNING
            interpretation = f"multi-pass transmembrane protein ({n_tm} TM regions)"
        else:
            tm_status = C.MEMBRANE_EXCLUSION_PASSED
            interpretation = (
                "no transmembrane region detected"
                if n_tm == 0
                else "single transmembrane region (membrane exclusion passed)"
            )

        rows.append(
            {
                "protein_id": protein_id,
                # DeepTMHMM protein-type label from the header (SP / GLOB / TM / SP+TM / BETA).
                "deeptmhmm_type": header_label.strip().upper(),
                "topology_raw": topology or header_label,
                "tm_status": tm_status,
                "number_of_tm_regions": n_tm,
                "membrane_interpretation": interpretation,
            }
        )

    if not rows:
        return missing_input_frame(DEEPTMHMM_COLUMNS)
    return pd.DataFrame(rows, columns=DEEPTMHMM_COLUMNS)
