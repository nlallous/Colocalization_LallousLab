"""Filename parsing and OME-TIFF loading.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

import numpy as np
import tifffile


@dataclass(frozen=True)
class ParsedName:
    """Fields identifying one input image. `assay` and `replicate` come from the
    DATA/<assay>/rep<N>/ folder an image was discovered in (see pipeline/dataset.py)
    — not re-parsed out of the filename, which only needs to carry treatment and
    image_num. Carried through every downstream record.
    """

    assay: str
    replicate: int
    treatment: str
    image_num: int | None
    sample_id: str
    source_filename: str


def parse_filename(filename: str, pattern: str, assay: str, replicate: int) -> ParsedName:
    """Parse treatment / image_num out of one TIFF's stem via `pattern` (searched
    anywhere in the stem with `re.search`, not required to match the whole
    string — robust to whatever prefix/suffix a given assay's raw TIFF names
    carry). `assay`/`replicate` are supplied by the caller (from the DATA/ folder
    this file was discovered in), not parsed here.

    Raises ValueError if `pattern` doesn't match at all (fail loudly on genuinely
    unexpected input). image_num is allowed to be absent — sample_id uses "0000"
    in its place when so, matching pipeline/dataset.py's own fallback (this
    function has no visibility into sibling files in the same replicate/
    treatment group, so it can't do that module's collision-safe disambiguation
    if more than one is unnumbered — not a real gap in practice, since nothing
    downstream actually reads this `ParsedName.sample_id`; the authoritative
    sample_id every step/CSV/the viewer use is dataset.py's own, built with full
    group context).
    """
    from pipeline.dataset import parse_treatment_and_image_num

    stem = filename
    for suffix in (".tif", ".tiff"):
        if stem.lower().endswith(suffix):
            stem = stem[: -len(suffix)]
            break

    treatment, image_num = parse_treatment_and_image_num(stem, pattern)
    if treatment is None:
        raise ValueError(
            f"Filename does not match expected pattern.\n  filename: {filename}\n  pattern: {pattern}"
        )

    num_str = f"{image_num:04d}" if image_num is not None else "0000"
    sample_id = f"{assay}_{replicate}_{treatment}_{num_str}"

    return ParsedName(
        assay=assay,
        replicate=replicate,
        treatment=treatment,
        image_num=image_num,
        sample_id=sample_id,
        source_filename=filename,
    )


def _extract_ome_pixel_size_x(ome_xml: str | None) -> float | None:
    """Pull PhysicalSizeX out of an OME-XML string, in microns. None if absent/unparsable."""
    if not ome_xml:
        return None
    match = re.search(r'PhysicalSizeX="([^"]+)"', ome_xml)
    if match is None:
        return None
    try:
        return float(match.group(1))
    except ValueError:
        return None


@dataclass
class LoadedImage:
    """One loaded input image plus everything needed to trace it back to its source."""

    array: np.ndarray  # (C, Y, X), uint16
    pixel_size_um: float  # resolved value actually used (OME or config fallback)
    ome_pixel_size_um: float | None  # raw value found in OME metadata, if any
    parsed: ParsedName
    source_path: Path


MIN_FIELD_PX = 64
MAX_FIELD_PX = 8192
# Sanity bounds on the per-image field size (px), not a fixed allowlist — different
# images in the same assay/dataset can legitimately be scanned at different fields
# of view (e.g. 512x512, 1024x1024, 2048x2048, 4096x4096 have all been seen in
# practice), each internally consistent with its own overlay exports and OME pixel
# size. These bounds only exist to still catch a genuinely corrupt/garbage file
# (e.g. a 3x3 or a six-figure array), not to constrain legitimate field sizes.


def load_tiff(path: Path, config: dict[str, Any], assay: str, replicate: int) -> LoadedImage:
    """Load one OME-TIFF, validate its shape/dtype, and resolve its pixel size.

    Fails loudly (raises) if the array doesn't look like a genuine 3-channel field
    image (wrong channel count, non-square field, an implausible field size, or the
    wrong dtype) — a corrupt/unexpected-input guard, not a style choice. The field
    size itself (e.g. 1024x1024 vs. 2048x2048) is NOT compared against a fixed
    constant: it's read per-image from the file itself, since different images in
    the same dataset can be genuine scans at different fields of view. Every
    downstream consumer (overlay-alignment checks, label-mask allocation, viewer
    rendering) already derives its own working shape from this same per-image
    array rather than from a global config value — see step1_extract_nuclei.py's
    `expected_hw = loaded.array.shape[1:]` (computed per-image, right after this
    call) for the pattern every step script follows.
    `assay`/`replicate` come from the DATA/<assay>/rep<N>/ folder this file was
    discovered in (see pipeline/dataset.py) — only treatment/image_num are parsed
    out of the filename itself.
    """
    from . import config as config_mod  # local import avoids a module-level cycle

    path = Path(path)
    with tifffile.TiffFile(str(path)) as tf:
        array = tf.series[0].asarray()
        ome_xml = tf.ome_metadata if tf.is_ome else None

    n_channels = len(config["imaging"]["channels"])
    if array.ndim != 3 or array.shape[0] != n_channels:
        raise ValueError(
            f"{path.name}: expected a ({n_channels}, H, W) array, got shape {array.shape}"
        )
    _, h, w = array.shape
    if h != w:
        raise ValueError(f"{path.name}: expected a square field, got {h}x{w}")
    if not (MIN_FIELD_PX <= h <= MAX_FIELD_PX):
        raise ValueError(
            f"{path.name}: field size {h}x{w} is outside the plausible range "
            f"[{MIN_FIELD_PX}, {MAX_FIELD_PX}] — looks corrupt, not just a different zoom level"
        )
    if array.dtype != np.uint16:
        raise ValueError(f"{path.name}: expected dtype uint16, got {array.dtype}")

    ome_px = _extract_ome_pixel_size_x(ome_xml)
    resolved_px = config_mod.pixel_size_um(config, ome_px)
    parsed = parse_filename(path.name, config["filename_pattern"], assay, replicate)

    return LoadedImage(
        array=array,
        pixel_size_um=resolved_px,
        ome_pixel_size_um=ome_px,
        parsed=parsed,
        source_path=path,
    )


def raw_channel_crop(loaded: LoadedImage, channel_idx: int, bbox: tuple[int, int, int, int]) -> np.ndarray:
    """THE single place every intensity MEASUREMENT in this pipeline reads pixel
    VALUES from — always `loaded.array` (the raw OME-TIFF), never a cellSens
    overlay PNG. Both `pipeline.foci.foci_properties` (per-focus mean/integrated
    intensity) and `pipeline.colocalization.masked_pixel_manders_pearson`
    (Manders M1/M2, Pearson's r) are called with the array this function returns.
    Overlay PNGs contribute mask geometry only (see pipeline/cellsens_ingest.py);
    their 8-bit RGB values are a display-only, contrast-stretched rendering and
    are never read as intensity data.
    """
    y0, x0, y1, x1 = bbox
    return loaded.array[channel_idx][y0:y1, x0:x1]
