"""Nucleus selection (from the analyst's hand-drawn cellSens ROIs) and foci ingest
(from cellSens's own detected foci) — no nucleus segmentation, QC, or foci
detection is performed by this pipeline.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

All of the above is read back out of cellSens's
own exported overlay PNGs (one per image, one folder per channel/purpose) into
plain label-mask arrays the rest of the pipeline works with. The hand-drawn
outline is both the nucleus selection and the quality control, already made by a
human reviewing the images in cellSens.

Overlay convention (confirmed by direct pixel inspection of real exports; assumed
to hold across assays since it is how cellSens itself renders any export, not
something specific to one marker): same-field-size-as-its-raw-TIFF RGB (field
size varies image to image — see pipeline/io_utils.py's load_tiff), one or more
nuclei outlined in red, foci drawn as small round markers in a second colour — cyan in the red-
channel-partner export (RED FOCI QUANT/*_RED.png), purple in the GFP/green-channel
export (GREEN FOCI QUANT/*_GREEN.png). The canonical nucleus-outline source is
REF GOOD NUC/*_NUC.png (a DAPI+merge background, not a single raw channel) — see
`extract_nucleus_rois`'s docstring for why the other two exports' own outlines are
cross-checked against it rather than trusted directly.

Two problems a naive "just threshold the colour" approach does not solve:

1. In the RED FOCI QUANT files specifically, the outline is drawn in the same hue
   family (red) as the background image itself (that export's background is the
   raw red-channel-partner signal, rendered in red). A single global colour
   threshold for "the outline" also catches scattered bright-red pixels from every
   other nucleus's own channel texture elsewhere in the field — hundreds of small,
   unrelated fragments, not gaps in the real outline. The fix is not a looser
   colour threshold (that makes the contamination worse); it is a shape/size
   filter applied after closing+filling: a genuine outline, once closed and
   filled, is one nucleus-sized solid blob, while unrelated background debris,
   even after the same closing, stays far smaller. See `extract_nucleus_rois`.
   REF GOOD NUC's background is a multi-channel merge, not a single raw channel,
   so this contamination is much rarer there — one more reason it is the
   canonical source.
2. Some larger foci markers are hollow rings (cellSens marks the rim, not the
   centre); left unfilled, a ring's area and pixel membership are both wrong for
   the overlap math. Each focus is closed and filled independently, in its own
   local crop containing only that focus's own raw pixels, so two nearby but
   distinct foci can never merge into one during this step. See
   `extract_foci_labels`.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure
from skimage.morphology import disk

from pipeline.foci import circularity

EIGHT_CONN = np.ones((3, 3), dtype=bool)


@dataclass
class NucleusROI:
    """One red-outlined, closed+filled nucleus region extracted from an overlay."""

    mask: np.ndarray  # full-field (this image's own field size) bool
    area_px: int
    bbox: tuple[int, int, int, int]  # y0, x0, y1, x1


@dataclass
class IngestStats:
    """Per-(image, channel) counters for the sanity-check log line."""

    n_nucleus_rois: int = 0
    n_foci_kept: int = 0
    n_foci_holes_filled: int = 0
    area_added_by_holefill_px: int = 0


class OverlayAlignmentError(ValueError):
    """Raised by `load_overlay_rgb` when an overlay's pixel dimensions don't match
    its paired raw TIFF's field size — see that function's docstring.
    """


def load_overlay_rgb(path: Path, expected_hw: tuple[int, int]) -> np.ndarray:
    """Load an overlay PNG as an (H, W, 3) int32 array.

    Every mask this module extracts from an overlay gets paired, pixel-for-pixel,
    with raw-TIFF intensity data downstream (via `io_utils.raw_channel_crop`) —
    that pairing is only valid if the overlay and its raw TIFF are the exact same
    grid. `expected_hw` is THIS image's own raw TIFF field size (read from that
    image's own array shape by the caller — different images in the same dataset
    can legitimately have different field sizes), so this IS the overlay/TIFF
    pixel-alignment check: raises `OverlayAlignmentError` on any size mismatch
    instead of silently resizing.
    (Neither a PNG nor this dataset's OME-TIFFs carry any positional/registration
    metadata beyond their own pixel grid, so shape equality is the entire check
    that's actually possible here — there is no separate "offset" to measure.)
    A caller that wants to keep processing other images should catch this
    specifically and skip just the one sample, per the project's established
    log-and-skip convention for other per-image problems (see step1/step2's
    missing-export handling).
    """
    im = Image.open(path).convert("RGB")
    if (im.height, im.width) != expected_hw:
        raise OverlayAlignmentError(
            f"{path.name}: overlay is {im.height}x{im.width}px, expected {expected_hw} "
            "to match its raw TIFF — refusing to measure on a misaligned pair"
        )
    return np.array(im).astype(np.int32)


def _two_high_one_low_mask(
    rgb: np.ndarray, high1: int, high2: int, low: int, min_val: float, min_diff: float
) -> np.ndarray:
    """Shared shape of both foci colour rules: two RGB channels must clear `min_val`
    AND each exceed the third ("low") channel by at least `min_diff`.
    """
    c_high1, c_high2, c_low = rgb[..., high1], rgb[..., high2], rgb[..., low]
    return (
        (c_high1 > min_val)
        & (c_high2 > min_val)
        & ((c_high1 - c_low) > min_diff)
        & ((c_high2 - c_low) > min_diff)
    )


def cyan_foci_mask(rgb: np.ndarray, min_val: float, min_diff: float) -> np.ndarray:
    """Red-channel-partner export (MED1/RNAPOLII/PLA): foci drawn cyan (G, B high; R low)."""
    return _two_high_one_low_mask(rgb, high1=1, high2=2, low=0, min_val=min_val, min_diff=min_diff)


def purple_foci_mask(rgb: np.ndarray, min_val: float, min_diff: float) -> np.ndarray:
    """GFP/green-channel export: foci drawn purple (R, B high; G low)."""
    return _two_high_one_low_mask(rgb, high1=0, high2=2, low=1, min_val=min_val, min_diff=min_diff)


def outline_candidate_mask(rgb: np.ndarray, min_r: float, max_g: float, max_b: float) -> np.ndarray:
    """Pure-red-family pixels — candidates for a hand-drawn nucleus outline. On its
    own this can also match unrelated bright background texture (see module
    docstring); always followed by close -> fill -> nucleus-size filter in
    `extract_nucleus_rois`, never used directly as a mask.
    """
    R, G, B = rgb[..., 0], rgb[..., 1], rgb[..., 2]
    return (R > min_r) & (G < max_g) & (B < max_b)


def extract_nucleus_rois(rgb: np.ndarray, params: dict[str, Any], pixel_size_um: float) -> list[NucleusROI]:
    """Recover the red-outlined nucleus ROI(s) from an overlay (REF GOOD NUC FOR EACH
    IMAGE, or either foci-quant export for the cross-check).

    Two passes, in this order — confirmed necessary on real data: two adjacent but
    genuinely SEPARATE outlined nuclei can be as little as ~2px apart at their
    closest point, well within a naive single-pass global closing radius, which
    silently fused them into one oversized ROI (caught by inspecting an actual
    validation render — the fused ROI's "figure-8" shape was the tell).

    Pass 1 — NO closing, just fill_holes on the raw candidate mask directly. Any
    component that's already a fully closed loop (confirmed the common case on this
    dataset — real outlines are cleanly drawn) becomes a solid nucleus-sized blob
    with zero risk of reaching across to a neighbour, because no dilation happened at
    all. Accepted immediately by the size filter.
    Pass 2 — only the LEFTOVER raw pixels (not already part of an accepted pass-1
    ROI) get morphological closing at `outline_close_radius_px`, for the genuinely
    broken/gapped rings pass 1 couldn't fill on its own. Because pass 1 already
    claimed every well-formed nucleus, pass 2's closing has nothing well-formed
    nearby left to accidentally merge into.

    The size filter — not "biggest component" — is what actually separates real
    nucleus-sized outlines from unrelated background debris fragments (see module
    docstring point 1); using a size RANGE rather than just "the largest" also
    correctly keeps every ROI in a field with more than one outlined nucleus (a
    field can have more than one selected).
    """
    candidate = outline_candidate_mask(
        rgb, params["outline_min_r"], params["outline_max_g"], params["outline_max_b"]
    )
    px_area_um2 = pixel_size_um**2
    min_area_px = params["nucleus_min_area_um2"] / px_area_um2
    max_area_px = params["nucleus_max_area_um2"] / px_area_um2

    rois: list[NucleusROI] = []
    claimed = np.zeros(candidate.shape, dtype=bool)

    filled_pass1 = ndi.binary_fill_holes(candidate)
    labeled1, n1 = ndi.label(filled_pass1, structure=EIGHT_CONN)
    for region in measure.regionprops(labeled1):
        if min_area_px <= region.area <= max_area_px:
            mask = labeled1 == region.label
            rois.append(NucleusROI(mask=mask, area_px=int(region.area), bbox=region.bbox))
            claimed |= mask

    leftover = candidate & ~claimed
    if leftover.any():
        closed = ndi.binary_closing(leftover, structure=disk(params["outline_close_radius_px"]))
        filled2 = ndi.binary_fill_holes(closed)
        labeled2, n2 = ndi.label(filled2, structure=EIGHT_CONN)
        for region in measure.regionprops(labeled2):
            if min_area_px <= region.area <= max_area_px:
                rois.append(
                    NucleusROI(mask=(labeled2 == region.label), area_px=int(region.area), bbox=region.bbox)
                )

    rois.sort(key=lambda r: r.area_px, reverse=True)
    return rois


def rois_to_label_mask(rois: list[NucleusROI], shape: tuple[int, int]) -> np.ndarray:
    """Densely labeled (1..N, int32) full-field mask from a list of ROIs, sorted by
    descending area — the same label-mask shape every other pipeline module (foci
    ingest, colocalization) already expects, so no other code needs to know these
    nuclei came from hand-drawn outlines rather than a segmentation algorithm.
    """
    labels = np.zeros(shape, dtype=np.int32)
    for i, roi in enumerate(rois, start=1):
        labels[roi.mask] = i
    return labels


def roi_overlap_fraction(roi_a: NucleusROI, roi_b: NucleusROI) -> float:
    """Intersection / smaller-of-the-two-areas — used only for the Step 1 cross-check
    between REF GOOD NUC's outline and the same nucleus's outline in a foci-quant
    export (different exports, drawn independently, so pixel-for-pixel agreement
    isn't expected even when they mean the same nucleus).
    """
    intersection = int((roi_a.mask & roi_b.mask).sum())
    denom = min(roi_a.area_px, roi_b.area_px)
    return intersection / denom if denom > 0 else 0.0


def extract_foci_labels(
    rgb: np.ndarray,
    color_mask_fn: Callable[[np.ndarray, float, float], np.ndarray],
    outline_mask: np.ndarray,
    params: dict[str, Any],
    pixel_size_um: float,
) -> tuple[np.ndarray, IngestStats]:
    """Full-field (this image's own field size) densely-labeled (1..N, int32) foci mask, hole-filled
    and size/circularity-filtered. `outline_mask` (this channel's own
    `outline_candidate_mask`, already computed by the caller) is subtracted first so
    outline pixels can never be mistaken for a focus.

    Each raw connected component is closed+filled independently, inside a small crop
    containing ONLY that component's own pixels (every other label zeroed out first)
    — this is what guarantees closing can never bridge two distinct nearby foci into
    one, regardless of how close together they are, since a different label's pixels
    are simply not present in the array being closed.
    """
    stats = IngestStats()
    raw_mask = color_mask_fn(rgb, params["foci_min_val"], params["foci_min_diff"])
    # A focus marker is never drawn on top of the outline stroke itself; dilate the
    # outline by 1px to also exclude its immediate antialiased fringe.
    raw_mask &= ~ndi.binary_dilation(outline_mask, iterations=1)

    raw_labels, n = ndi.label(raw_mask, structure=EIGHT_CONN)
    output = np.zeros(rgb.shape[:2], dtype=np.int32)
    if n == 0:
        return output, stats

    px_area_um2 = pixel_size_um**2
    min_area_px = params["min_focus_area_um2"] / px_area_um2
    max_area_px = params["max_focus_area_um2"] / px_area_um2
    close_radius = int(params["max_gap_close_px"])
    hole_fill = bool(params["hole_fill"])
    min_circularity = params["min_circularity"]
    H, W = rgb.shape[:2]

    next_id = 1
    for region in measure.regionprops(raw_labels):
        y0, x0, y1, x1 = region.bbox
        pad = close_radius + 1
        py0, px0 = max(0, y0 - pad), max(0, x0 - pad)
        py1, px1 = min(H, y1 + pad), min(W, x1 + pad)
        local_raw = raw_labels[py0:py1, px0:px1] == region.label

        if hole_fill and close_radius > 0:
            closed = ndi.binary_closing(local_raw, structure=disk(close_radius))
        else:
            closed = local_raw
        filled = ndi.binary_fill_holes(closed)
        area_added = int(filled.sum() - local_raw.sum())

        area = int(filled.sum())
        if not (min_area_px <= area <= max_area_px):
            continue
        if circularity(filled) < min_circularity:
            continue

        # First-writer-wins: two independently-closed foci ending up with genuinely
        # overlapping filled pixels would be a real anomaly (closing stays localized
        # to each focus's own footprint) — guard against silently double-writing.
        dest = output[py0:py1, px0:px1]
        new_pixels = filled & (dest == 0)
        dest[new_pixels] = next_id
        output[py0:py1, px0:px1] = dest

        next_id += 1
        stats.n_foci_kept += 1
        if area_added > 0:
            stats.n_foci_holes_filled += 1
            stats.area_added_by_holefill_px += area_added

    return output, stats


def assign_foci_to_label_mask(foci_labels: np.ndarray, nucleus_label_mask: np.ndarray) -> dict[int, int]:
    """Map focus label -> nucleus_id, by direct lookup of `nucleus_label_mask` at
    each focus's own centroid pixel. A focus whose centroid falls outside every
    selected nucleus (nucleus_label_mask value 0 there) is absent from the returned
    dict — dropped, per spec, not fabricated onto the nearest nucleus.
    """
    assignment: dict[int, int] = {}
    H, W = nucleus_label_mask.shape
    for region in measure.regionprops(foci_labels):
        cy, cx = int(round(region.centroid[0])), int(round(region.centroid[1]))
        if 0 <= cy < H and 0 <= cx < W:
            nucleus_id = int(nucleus_label_mask[cy, cx])
            if nucleus_id > 0:
                assignment[region.label] = nucleus_id
    return assignment


# Per-sample-id overlay discovery lives in pipeline/dataset.py's discover_assay(),
# which walks DATA/<assay>/rep<N>/'s four sub-folders directly and matches stems
# across all of them at once, for every assay.


def ingest_channel(
    overlay_path: Path,
    color_mask_fn: Callable,
    params: dict[str, Any],
    pixel_size_um: float,
    expected_hw: tuple[int, int],
    log_fn: Callable[[str], None],
    sample_id: str,
    channel_name: str,
) -> tuple[list[NucleusROI], np.ndarray, IngestStats]:
    """The per-CHANNEL cellSens ingest primitive (one overlay in, that channel's own
    full-field foci label mask out) — public because step2_ingest_foci.py now calls
    it directly, once per channel that channel's own `foci_source` resolves to
    "cellsens" (independent of what the OTHER channel's source is; see
    pipeline/foci_source.py). `ingest_foci_for_nuclei` below (both channels via
    cellSens) still uses it too, for the plain single-source case.
    """
    try:
        rgb = load_overlay_rgb(overlay_path, expected_hw)
    except OverlayAlignmentError as exc:
        log_fn(f"ERROR: {sample_id} {channel_name}: {exc}")
        raise
    outline_mask = outline_candidate_mask(
        rgb, params["outline_min_r"], params["outline_max_g"], params["outline_max_b"]
    )
    rois = extract_nucleus_rois(rgb, params, pixel_size_um)
    foci_labels, stats = extract_foci_labels(rgb, color_mask_fn, outline_mask, params, pixel_size_um)
    stats.n_nucleus_rois = len(rois)
    return rois, foci_labels, stats


@dataclass
class SampleIngestResult:
    """Everything one image's foci ingest produced, at the crop-and-relabeled stage
    — no files written, no CSV rows built. `step2_ingest_foci.py` writes this to
    disk in the official run's output; `validate_cellsens_ingest.py` renders it
    instead, without touching the run's real step2_foci/ output. Sharing this one
    function between the two guarantees the preview and the real ingest never drift
    apart.

    `nucleus_crops` has one entry for EVERY nucleus in `nucleus_label_mask` (every
    selected nucleus) — there is no "matching," so a nucleus with zero foci in a
    channel still gets an entry (a real, meaningful zero), not a skip.
    """

    nucleus_crops: dict[int, tuple[np.ndarray, np.ndarray]]  # nucleus_id -> (gfp_crop, partner_crop) labels
    gfp_stats: IngestStats
    partner_stats: IngestStats
    n_nuclei: int
    # Full-field intermediates, kept so a caller (validate_cellsens_ingest.py) can
    # render exactly what was used without recomputing/duplicating any of the above.
    gfp_rois: list[NucleusROI]
    partner_rois: list[NucleusROI]
    gfp_foci_full: np.ndarray
    partner_foci_full: np.ndarray


def ingest_foci_for_nuclei(
    green_path: Path,
    red_path: Path,
    nucleus_label_mask: np.ndarray,
    gfp_params: dict[str, Any],
    partner_params: dict[str, Any],
    pixel_size_um: float,
    expected_hw: tuple[int, int],
    sample_id: str,
    log_fn: Callable[[str], None],
    partner_label: str = "partner",
) -> SampleIngestResult:
    """Ingest both channels' foci for one image and assign each focus directly to
    whichever selected nucleus (`nucleus_label_mask`, from Step 1) its centroid
    falls inside — no separate nucleus extraction/matching from the foci overlays
    themselves; those overlays are read only for their foci markers here.
    `partner_label` (e.g. "MED1"/"RNAPOLII"/"PLA") is used only for log-line
    context, never for any actual data decision.
    """
    gfp_rois, gfp_foci_full, gfp_stats = ingest_channel(
        green_path, purple_foci_mask, gfp_params, pixel_size_um, expected_hw, log_fn, sample_id, "gfp"
    )
    partner_rois, partner_foci_full, partner_stats = ingest_channel(
        red_path, cyan_foci_mask, partner_params, pixel_size_um, expected_hw, log_fn, sample_id, partner_label
    )
    gfp_assignment = assign_foci_to_label_mask(gfp_foci_full, nucleus_label_mask)
    partner_assignment = assign_foci_to_label_mask(partner_foci_full, nucleus_label_mask)

    regions_by_id = {r.label: r for r in measure.regionprops(nucleus_label_mask)}
    nucleus_crops: dict[int, tuple[np.ndarray, np.ndarray]] = {}
    for nucleus_id, region in regions_by_id.items():
        gfp_focus_ids = [fid for fid, nid in gfp_assignment.items() if nid == nucleus_id]
        partner_focus_ids = [fid for fid, nid in partner_assignment.items() if nid == nucleus_id]
        gfp_crop = crop_and_relabel(gfp_foci_full, gfp_focus_ids, region.bbox)
        partner_crop = crop_and_relabel(partner_foci_full, partner_focus_ids, region.bbox)
        nucleus_crops[nucleus_id] = (gfp_crop, partner_crop)

    return SampleIngestResult(
        nucleus_crops=nucleus_crops,
        gfp_stats=gfp_stats,
        partner_stats=partner_stats,
        n_nuclei=len(regions_by_id),
        gfp_rois=gfp_rois,
        partner_rois=partner_rois,
        gfp_foci_full=gfp_foci_full,
        partner_foci_full=partner_foci_full,
    )


def crop_and_relabel(
    full_field_labels: np.ndarray, keep_ids: list[int], bbox: tuple[int, int, int, int]
) -> np.ndarray:
    """Crop a full-field label array to `bbox` (Step 1's own nucleus bbox — the frame
    Step 3 (colocalization) independently recomputes and requires), keeping only
    `keep_ids` (this nucleus's own assigned foci — defensive, in case another
    nucleus's focus falls inside this bbox too) and relabeling them densely 1..N.
    Foci outside `bbox` entirely are simply absent from the output — see README's
    "Known limitations" for why this can clip a small number of cellSens foci near a
    nucleus's own boundary.
    """
    y0, x0, y1, x1 = bbox
    crop = full_field_labels[y0:y1, x0:x1]
    out = np.zeros_like(crop, dtype=np.int32)
    next_id = 1
    for old_id in sorted(keep_ids):
        mask = crop == old_id
        if mask.any():
            out[mask] = next_id
            next_id += 1
    return out
