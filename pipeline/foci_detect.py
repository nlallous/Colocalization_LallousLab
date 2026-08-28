"""Our own foci detection — round, distinct puncta found directly in the raw TIFF
channel, restricted to one nucleus's own mask, as an alternative foci source to
cellSens's ingested markers (pipeline/cellsens_ingest.py).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Built to catch the kind of faint, real puncta cellSens's own adaptive threshold
sometimes misses (visible by eye in the raw channel, no cyan/purple mark in the
overlay export) — see config.yaml's `foci_source` and foci_params.yaml's per-
channel `detection` block. Output is the SAME contract cellSens ingest produces
(a densely labeled, 1..N int32 array, same shape as the input crop) so it plugs
into `pipeline.foci.foci_properties` and every downstream colocalization/
randomization step unchanged — nothing downstream needs to know which source a
focus mask came from.

Algorithm, per channel (mirrors cellSens's own "adaptive threshold" concept,
never the whole field's global brightness):
  1. `skimage.filters.threshold_local` on the RAW crop (`adaptive_block_size_px`,
     `adaptive_offset`) — a genuinely local per-pixel threshold (the local
     Gaussian-weighted mean, minus the offset), same idea as cellSens's own
     adaptive threshold: the reference is each pixel's own neighbourhood, never
     the whole field's brightness. Deliberately run on the RAW crop, not a
     background-subtracted one — thresholding an already-flattened (near-zero
     everywhere) image against ITS OWN local mean makes the threshold trivially
     permissive almost everywhere (confirmed by inspecting a real over-detecting
     result), which defeats the whole point of "local."
  2. A hard `intensity_floor` on that same raw crop is ANDed in too — mirrors
     cellSens's own absolute minimum setting (e.g. its "GFP min 2500"), so a
     technically-above-local-threshold pixel in a genuinely dark region still
     can't pass.
  3. Restricted to the nucleus mask throughout — a candidate pixel outside the
     nucleus is dropped before any labeling happens, not filtered out afterward.
  4. White top-hat (radius `tophat_radius_px`) is computed SEPARATELY, purely to
     seed and score candidates — it isolates small bright peaks against their
     immediate local background, which is a better surface than the raw crop
     for "where is the actual center of a punctum" and "how much brighter is
     it than its own immediate surroundings."
  5. `skimage.feature.peak_local_max` (`min_distance_px`) seeds local intensity
     maxima (on the top-hat surface) inside the candidate mask;
     `skimage.segmentation.watershed` grows from those seeds, constrained to the
     candidate mask, splitting touching puncta into distinct regions instead of
     merging them into one blob.
  6. Each resulting region is filtered by area (`min/max_focus_area_um2`),
     roundness (`pipeline.foci.circularity`, `min_circularity`), and local
     contrast (`min_prominence` — that region's own top-hat peak, in raw
     intensity units, i.e. how far it stands above its immediate local
     background) — the same "round, distinct, real signal" criteria as
     cellSens ingest's own hole-filled markers use, just measured directly
     instead of parsed from an overlay.
"""

from __future__ import annotations

from typing import Any

import numpy as np
from scipy import ndimage as ndi
from skimage.feature import peak_local_max
from skimage.filters import threshold_local
from skimage.measure import regionprops
from skimage.morphology import disk, white_tophat
from skimage.segmentation import watershed

from pipeline.foci import circularity

EIGHT_CONN = np.ones((3, 3), dtype=bool)


def detect_foci_in_nucleus(
    intensity_crop: np.ndarray,
    nucleus_mask_crop: np.ndarray,
    params: dict[str, Any],
    pixel_size_um: float,
) -> np.ndarray:
    """Densely labeled (1..N, int32) foci mask, same (H, W) shape as
    `intensity_crop` — round, distinct puncta detected inside `nucleus_mask_crop`
    only. `intensity_crop` is the RAW TIFF channel crop (uint16), never a cellSens
    overlay; `nucleus_mask_crop` is Step 1's own selected-nucleus mask (bool),
    cropped to the same bbox — the identical crop/bbox convention every other
    per-nucleus mask in this pipeline already uses, so this plugs into
    `pipeline.foci.foci_properties` and Step 3/3b unchanged.
    """
    shape = intensity_crop.shape
    img = intensity_crop.astype(np.float64)

    block_size = int(params["adaptive_block_size_px"])
    if block_size % 2 == 0:
        block_size += 1
    block_size = max(3, block_size)
    # Local threshold on the RAW crop — see module docstring for why this must
    # NOT run on an already background-subtracted image.
    local_thresh = threshold_local(img, block_size=block_size, offset=float(params["adaptive_offset"]))

    candidate = (img > local_thresh) & (img >= float(params["intensity_floor"])) & nucleus_mask_crop
    output = np.zeros(shape, dtype=np.int32)
    if not candidate.any():
        return output

    tophat_radius = max(1, int(params["tophat_radius_px"]))
    peak_surface = white_tophat(img, footprint=disk(tophat_radius))

    min_distance = max(1, int(params["min_distance_px"]))
    coords = peak_local_max(
        peak_surface,
        min_distance=min_distance,
        labels=candidate.astype(np.int32),
        exclude_border=False,
    )
    if len(coords) == 0:
        # Candidate mask is non-empty but flat enough that no distinct local max
        # stands out (e.g. one small blob at a near-uniform intensity) — fall
        # back to plain connected-component labeling instead of losing it.
        seed_labels, _ = ndi.label(candidate, structure=EIGHT_CONN)
    else:
        seed_mask = np.zeros(candidate.shape, dtype=bool)
        seed_mask[tuple(coords.T)] = True
        seed_markers, _ = ndi.label(seed_mask, structure=EIGHT_CONN)
        seed_labels = watershed(-peak_surface, markers=seed_markers, mask=candidate)

    px_area_um2 = pixel_size_um**2
    min_area_px = params["min_focus_area_um2"] / px_area_um2
    max_area_px = params["max_focus_area_um2"] / px_area_um2
    min_circularity = params["min_circularity"]
    min_prominence = float(params["min_prominence"])

    next_id = 1
    for region in regionprops(seed_labels):
        if not (min_area_px <= region.area <= max_area_px):
            continue
        region_mask = seed_labels == region.label
        if circularity(region_mask) < min_circularity:
            continue
        prominence = float(peak_surface[region_mask].max())
        if prominence < min_prominence:
            continue
        output[region_mask] = next_id
        next_id += 1

    return output
