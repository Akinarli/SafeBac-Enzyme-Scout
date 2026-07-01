"""FastANI taxonomy pre-check parser (V2).

FastANI tabular output columns: ``query reference ANI matching_fragments total_fragments``.
This produces an internal taxonomy status and a Bacillus cereus group warning. It does
NOT make a final taxonomy or safety claim from a small reference panel.
"""

from __future__ import annotations

import os
from typing import Optional

import pandas as pd

from .. import constants as C
from ..io_utils import expand, missing_input_frame, to_float

FASTANI_COLUMNS = [
    "closest_reference",
    "ani",
    "matching_fragments",
    "total_fragments",
    "taxonomy_status",
    "bcereus_group_warning",
]

_DEFAULT_BCEREUS_TOKENS = ("cereus", "thuringiensis", "anthracis", "mycoides", "cytotoxicus")


def parse_fastani(
    filepath: Optional[str | os.PathLike],
    species_level_min_ani: float = 95.0,
    related_min_ani: float = 90.0,
    bcereus_group_tokens: tuple[str, ...] = _DEFAULT_BCEREUS_TOKENS,
) -> pd.DataFrame:
    """Parse a FastANI tabular file; one row for the closest (highest-ANI) reference."""
    path = expand(filepath)
    if path is None or not path.exists():
        return missing_input_frame(FASTANI_COLUMNS)

    raw = pd.read_csv(
        path,
        sep="\t",
        header=None,
        names=["query", "reference", "ANI", "matching_fragments", "total_fragments"],
        dtype=str,
        engine="python",
        skip_blank_lines=True,
    ).fillna("")
    if raw.empty:
        return missing_input_frame(FASTANI_COLUMNS)

    raw["ANI_f"] = raw["ANI"].map(lambda v: to_float(v, 0.0))
    best = raw.sort_values("ANI_f", ascending=False).iloc[0]
    ani = float(best["ANI_f"])
    ref = os.path.basename(str(best["reference"]))

    if ani >= species_level_min_ani:
        taxonomy_status = "species_level_match_supported"
    elif ani >= related_min_ani:
        taxonomy_status = "related_manual_review"
    else:
        taxonomy_status = "not_close_to_provided_reference"

    bcereus = any(tok in ref.lower() for tok in bcereus_group_tokens) and ani >= related_min_ani
    warning = (
        "bacillus_cereus_group_warning"
        if bcereus
        else "no_bcereus_group_warning_from_provided_panel"
    )

    return pd.DataFrame(
        [
            {
                "closest_reference": ref,
                "ani": ani,
                "matching_fragments": best["matching_fragments"],
                "total_fragments": best["total_fragments"],
                "taxonomy_status": taxonomy_status,
                "bcereus_group_warning": warning,
            }
        ],
        columns=FASTANI_COLUMNS,
    )
