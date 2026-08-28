"""Per-focus measurement (centroid/area/intensity) and geometry helpers shared by
both Step 2 foci sources (cellSens ingest and our own detection).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

`foci_properties()` turns a labeled focus mask (geometry, from either source) plus
the corresponding raw-TIFF intensity crop into a flat list of per-focus rows —
independent of which pipeline step produced the label mask. `circularity()` is the
one shared roundness formula both `pipeline.cellsens_ingest` (filtering cellSens's
own hole-filled markers) and `pipeline.foci_detect` (filtering our own detected
blobs) filter foci by, so "round" means the same thing regardless of source.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from skimage import measure


def circularity(mask: np.ndarray) -> float:
    """4*pi*area / perimeter^2 on a small local boolean array — 1.0 for a perfect
    circle. Shared by every foci source's own roundness filter.
    """
    labeled = measure.label(mask, connectivity=2)
    regions = measure.regionprops(labeled)
    if not regions:
        return 0.0
    region = max(regions, key=lambda r: r.area)
    perimeter = region.perimeter
    if perimeter <= 0:
        return 0.0
    return float(4 * np.pi * region.area / (perimeter**2))


@dataclass
class FocusProperties:
    sample_id: str
    nucleus_id: int
    channel: str  # "gfp" | "partner"
    focus_id: int  # 1..N within (sample_id, nucleus_id, channel) — not globally unique
    centroid_y: float  # full-image coordinates
    centroid_x: float
    area_um2: float
    mean_intensity: float
    integrated_intensity: float  # mean_intensity * area_px


def foci_properties(
    labels: np.ndarray,
    intensity_crop: np.ndarray,
    pixel_size_um: float,
    sample_id: str,
    nucleus_id: int,
    channel: str,
    crop_offset: tuple[int, int],
) -> list[FocusProperties]:
    """Per-focus centroid/area/intensity, measured against the RAW TIFF intensity
    crop (never the cellSens overlay, which carries no real intensity information).
    `crop_offset` = (y0, x0) of the crop within the full image, added to centroids
    so they're directly interpretable/traceable.
    """
    px_area_um2 = pixel_size_um**2
    y0, x0 = crop_offset
    rows = []
    for region in measure.regionprops(labels, intensity_image=intensity_crop):
        rows.append(
            FocusProperties(
                sample_id=sample_id,
                nucleus_id=nucleus_id,
                channel=channel,
                focus_id=int(region.label),
                centroid_y=float(region.centroid[0] + y0),
                centroid_x=float(region.centroid[1] + x0),
                area_um2=float(region.area * px_area_um2),
                mean_intensity=float(region.intensity_mean),
                integrated_intensity=float(region.intensity_mean * region.area),
            )
        )
    return rows
