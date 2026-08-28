"""Load and resolve config.yaml. All tunable parameters flow from here.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

from pathlib import Path
from typing import Any

import yaml

from pipeline import foci_params as foci_params_mod

REQUIRED_TOP_LEVEL_KEYS = (
    "seed",
    "run",
    "paths",
    "folder_names",
    "overlay_suffixes",
    "imaging",
    "filename_pattern",
    "assays",
    "foci_source",
    "colocalization",
    "randomization",
    "stats",
)

FOCI_SOURCE_VALUES = ("cellsens", "detected", "both")
# NOTE: "nucleus_roi" and "foci_detection" are deliberately absent here — they don't
# live in config.yaml at all. They're loaded from foci_params.yaml below and merged
# into the returned dict, so every downstream call site (config["nucleus_roi"], etc.)
# is unchanged; only the on-disk location and the validation path differ.


def load_config(config_path: Path) -> dict[str, Any]:
    """Load config.yaml into a nested dict and check required sections are present.

    Paths under `paths` are resolved relative to `config_path`'s parent directory
    and rewritten to absolute `pathlib.Path` objects in the returned dict, so callers
    never need to know where config.yaml lives on disk.

    Also loads and validates foci_params.yaml (path given by paths.foci_params) and
    merges it in as config["foci_detection"] = {"gfp": ..., "partner": ...} and
    config["nucleus_roi"] = ... — see pipeline/foci_params.py for the schema and
    validation rules. A missing/invalid foci_params.yaml raises here, before any
    step script runs, rather than failing partway through a run.
    """
    config_path = Path(config_path)
    with open(config_path, "r", encoding="utf-8") as f:
        config = yaml.safe_load(f)

    missing = [k for k in REQUIRED_TOP_LEVEL_KEYS if k not in config]
    if missing:
        raise ValueError(f"config.yaml is missing required top-level key(s): {missing}")
    if "foci_params" not in config.get("paths", {}):
        raise ValueError("config.yaml is missing required paths key: 'foci_params'")

    for channel in ("gfp", "partner"):
        if channel not in config["foci_source"]:
            raise ValueError(f"config.yaml: 'foci_source' is missing required key: {channel!r}")
        value = config["foci_source"][channel]
        if value not in FOCI_SOURCE_VALUES:
            raise ValueError(
                f"config.yaml: foci_source.{channel}={value!r} must be one of {FOCI_SOURCE_VALUES}"
            )

    base_dir = config_path.parent.resolve()
    config["paths"] = {key: (base_dir / value).resolve() for key, value in config["paths"].items()}
    config["_config_path"] = config_path.resolve()

    resolved_foci_params = foci_params_mod.load_foci_params(config["paths"]["foci_params"])
    config["foci_detection"] = {
        "gfp": resolved_foci_params["gfp"],
        "partner": resolved_foci_params["partner"],
    }
    config["nucleus_roi"] = resolved_foci_params["nucleus_roi"]

    return config


def resolve_assay(config: dict[str, Any], assay_name: str) -> dict[str, Any]:
    """Effective per-assay settings: `red_label`, `folder_label`, `filename_pattern`,
    and `overlay_suffixes`, with any per-assay override in config["assays"][assay_name]
    taking precedence over the top-level defaults. Raises KeyError with the list of
    known assays if `assay_name` isn't one of config["assays"]'s keys — every step
    script should call this right after parsing `--assay` so a typo fails
    immediately with a useful message, not partway through a run.
    """
    assays = config["assays"]
    if assay_name not in assays:
        raise KeyError(
            f"Unknown assay {assay_name!r} — config.yaml's 'assays' section defines: {sorted(assays)}"
        )
    assay_cfg = assays[assay_name]
    return {
        "red_label": assay_cfg["red_label"],
        "folder_label": assay_cfg.get("folder_label", assay_name),
        "filename_pattern": assay_cfg.get("filename_pattern", config["filename_pattern"]),
        "overlay_suffixes": {**config["overlay_suffixes"], **assay_cfg.get("overlay_suffixes", {})},
    }


def pixel_size_um(config: dict[str, Any], ome_pixel_size_um: float | None) -> float:
    """Resolve the pixel size to use for one image.

    Prefers the per-file OME pixel size when `imaging.use_ome_pixel_size` is true and
    a value was actually found in that file's metadata; otherwise falls back to the
    constant in config.yaml. This is the only place pixel size resolution happens.
    """
    imaging = config["imaging"]
    if imaging["use_ome_pixel_size"] and ome_pixel_size_um is not None:
        return float(ome_pixel_size_um)
    return float(imaging["pixel_size_um"])


def channel_index(config: dict[str, Any], name: str) -> int:
    """Look up a channel index (name in {'dapi', 'gfp', 'partner'}) from config."""
    return int(config["imaging"]["channels"][name])
