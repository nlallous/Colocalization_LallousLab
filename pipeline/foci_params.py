"""Load and validate foci_params.yaml — the tunable knobs for Step 1's nucleus-ROI
extraction and Step 2's cellSens-foci ingest, kept in one human-editable file
separate from config.yaml.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Every value here is read fresh at the start of every pipeline run (see
pipeline.config.load_config), so changing a number in foci_params.yaml and re-running
step1_extract_nuclei.py / step2_ingest_foci.py always changes the result — nothing
here is cached or hard-coded elsewhere.
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

# Every key an ingest channel block (gfp/partner) must have. See
# foci_params.default.yaml for what each means and pipeline/cellsens_ingest.py for
# how they're used.
INGEST_CHANNEL_KEYS = (
    "foci_min_val",
    "foci_min_diff",
    "hole_fill",
    "max_gap_close_px",
    "min_focus_area_um2",
    "max_focus_area_um2",
    "min_circularity",
    "outline_min_r",
    "outline_max_g",
    "outline_max_b",
    "outline_close_radius_px",
    "nucleus_min_area_um2",
    "nucleus_max_area_um2",
)

# Every key the nucleus_roi block (Step 1's own nucleus extraction) must have.
NUCLEUS_ROI_KEYS = (
    "outline_min_r",
    "outline_max_g",
    "outline_max_b",
    "outline_close_radius_px",
    "nucleus_min_area_um2",
    "nucleus_max_area_um2",
    "cross_check_min_overlap",
)

# Every key a channel's own `detection` block (our own raw-image foci detector —
# pipeline/foci_detect.py, selected via config.yaml's foci_source) must have.
DETECTION_KEYS = (
    "tophat_radius_px",
    "adaptive_block_size_px",
    "adaptive_offset",
    "intensity_floor",
    "min_focus_area_um2",
    "max_focus_area_um2",
    "min_circularity",
    "min_prominence",
    "min_distance_px",
)

POSITIVE_DETECTION_KEYS = (
    "tophat_radius_px",
    "adaptive_block_size_px",
    "intensity_floor",
    "min_focus_area_um2",
    "max_focus_area_um2",
    "min_distance_px",
)

# adaptive_offset/min_prominence can legitimately be 0 (no offset / no contrast
# floor) or, for adaptive_offset, negative (a looser-than-local-mean threshold) —
# neither is checked against a minimum, only that they're real numbers.
NUMERIC_ONLY_DETECTION_KEYS = ("adaptive_offset", "min_prominence")

POSITIVE_INGEST_KEYS = (
    "foci_min_val",
    "min_focus_area_um2",
    "max_focus_area_um2",
    "outline_min_r",
    "outline_close_radius_px",
    "nucleus_min_area_um2",
    "nucleus_max_area_um2",
)

POSITIVE_NUCLEUS_ROI_KEYS = (
    "outline_min_r",
    "outline_close_radius_px",
    "nucleus_min_area_um2",
    "nucleus_max_area_um2",
)

# max_gap_close_px=0 is a legitimate "don't close, just fill" setting, so it's checked
# separately from POSITIVE_INGEST_KEYS (>= 0, not > 0).
NON_NEGATIVE_INGEST_KEYS = ("foci_min_diff", "max_gap_close_px", "outline_max_g", "outline_max_b")


def _require_keys(block: dict, required: tuple, block_name: str) -> None:
    missing = [k for k in required if k not in block]
    if missing:
        raise ValueError(f"foci_params.yaml: '{block_name}' is missing required key(s): {missing}")


def _check_numeric(block: dict, keys: tuple, block_name: str, *, minimum: float, inclusive: bool) -> None:
    for key in keys:
        value = block[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            raise ValueError(f"foci_params.yaml: {block_name}.{key}={value!r} must be a number")
        ok = value >= minimum if inclusive else value > minimum
        if not ok:
            cmp = ">=" if inclusive else ">"
            raise ValueError(f"foci_params.yaml: {block_name}.{key}={value!r} must be {cmp} {minimum}")


def _check_rgb_bounds(block: dict, keys: tuple, block_name: str) -> None:
    for key in keys:
        value = block[key]
        if not (0 <= value <= 255):
            raise ValueError(
                f"foci_params.yaml: {block_name}.{key}={value!r} must be in [0, 255] (an 8-bit RGB channel value)"
            )


def _check_circularity(block: dict, block_name: str) -> None:
    circularity = block["min_circularity"]
    if (
        not isinstance(circularity, (int, float))
        or isinstance(circularity, bool)
        or not (0 < circularity <= 1)
    ):
        raise ValueError(
            f"foci_params.yaml: {block_name}.min_circularity={circularity!r} must be a number in (0, 1] "
            "(1.0 = perfect circle)"
        )


def _validate_detection_block(block: dict, channel_name: str) -> None:
    block_name = f"{channel_name}.detection"
    _require_keys(block, DETECTION_KEYS, block_name)
    _check_numeric(block, POSITIVE_DETECTION_KEYS, block_name, minimum=0, inclusive=False)
    for key in NUMERIC_ONLY_DETECTION_KEYS:
        value = block[key]
        if not isinstance(value, (int, float)) or isinstance(value, bool):
            raise ValueError(f"foci_params.yaml: {block_name}.{key}={value!r} must be a number")

    if block["min_focus_area_um2"] >= block["max_focus_area_um2"]:
        raise ValueError(
            f"foci_params.yaml: {block_name}.min_focus_area_um2 must be < max_focus_area_um2 "
            f"(got {block['min_focus_area_um2']} >= {block['max_focus_area_um2']})"
        )
    _check_circularity(block, block_name)


def _validate_channel_block(block: dict, channel_name: str) -> None:
    _require_keys(block, INGEST_CHANNEL_KEYS, channel_name)
    _check_numeric(block, POSITIVE_INGEST_KEYS, channel_name, minimum=0, inclusive=False)
    _check_numeric(block, NON_NEGATIVE_INGEST_KEYS, channel_name, minimum=0, inclusive=True)

    if not isinstance(block["hole_fill"], bool):
        raise ValueError(
            f"foci_params.yaml: {channel_name}.hole_fill must be true/false, got {block['hole_fill']!r}"
        )

    if block["min_focus_area_um2"] >= block["max_focus_area_um2"]:
        raise ValueError(
            f"foci_params.yaml: {channel_name}.min_focus_area_um2 must be < max_focus_area_um2 "
            f"(got {block['min_focus_area_um2']} >= {block['max_focus_area_um2']})"
        )
    if block["nucleus_min_area_um2"] >= block["nucleus_max_area_um2"]:
        raise ValueError(
            f"foci_params.yaml: {channel_name}.nucleus_min_area_um2 must be < nucleus_max_area_um2 "
            f"(got {block['nucleus_min_area_um2']} >= {block['nucleus_max_area_um2']})"
        )

    _check_circularity(block, channel_name)
    _check_rgb_bounds(block, ("outline_min_r", "outline_max_g", "outline_max_b"), channel_name)

    if "detection" not in block:
        raise ValueError(f"foci_params.yaml: '{channel_name}' is missing required key: 'detection'")
    _validate_detection_block(block["detection"], channel_name)


def _validate_nucleus_roi_block(block: dict) -> None:
    _require_keys(block, NUCLEUS_ROI_KEYS, "nucleus_roi")
    _check_numeric(block, POSITIVE_NUCLEUS_ROI_KEYS, "nucleus_roi", minimum=0, inclusive=False)
    _check_numeric(block, ("outline_max_g", "outline_max_b"), "nucleus_roi", minimum=0, inclusive=True)

    if block["nucleus_min_area_um2"] >= block["nucleus_max_area_um2"]:
        raise ValueError(
            "foci_params.yaml: nucleus_roi.nucleus_min_area_um2 must be < nucleus_max_area_um2 "
            f"(got {block['nucleus_min_area_um2']} >= {block['nucleus_max_area_um2']})"
        )
    overlap = block["cross_check_min_overlap"]
    if not isinstance(overlap, (int, float)) or isinstance(overlap, bool) or not (0 < overlap <= 1):
        raise ValueError(
            f"foci_params.yaml: nucleus_roi.cross_check_min_overlap={overlap!r} must be a number in (0, 1]"
        )
    _check_rgb_bounds(block, ("outline_min_r", "outline_max_g", "outline_max_b"), "nucleus_roi")


def validate_foci_params(params: dict[str, Any]) -> None:
    """Raise ValueError with a specific, actionable message on any missing/invalid key."""
    missing_top = [k for k in ("gfp", "partner", "nucleus_roi") if k not in params]
    if missing_top:
        raise ValueError(f"foci_params.yaml is missing required top-level key(s): {missing_top}")

    _validate_channel_block(params["gfp"], "gfp")
    _validate_channel_block(params["partner"], "partner")
    _validate_nucleus_roi_block(params["nucleus_roi"])


def load_foci_params(path: Path) -> dict[str, Any]:
    """Load + validate foci_params.yaml. Raises ValueError immediately on any problem
    so a bad edit fails loudly at the start of a run rather than silently downstream.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"foci_params.yaml not found at {path} — copy foci_params.default.yaml there "
            "to restore the checked-in defaults."
        )
    with open(path, "r", encoding="utf-8") as f:
        params = yaml.safe_load(f)
    if not isinstance(params, dict):
        raise ValueError(f"{path}: expected a YAML mapping at the top level, got {type(params)}")
    validate_foci_params(params)
    return params
