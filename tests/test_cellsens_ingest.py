#!/usr/bin/env python3
"""Sanity tests for pipeline/cellsens_ingest.py, on synthetic overlay images with a
known answer.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_cellsens_ingest.py

Covers hollow-ring hole-fill, adjacent-foci separation, outline-square fill, a
regression case for two genuinely separate, already-closed nucleus outlines only
~2px apart that a naive single-pass closing can fuse into one oversized ROI,
the direct nucleus-label-mask machinery Step 1/2 use for foci
assignment, and the overlay/raw-TIFF alignment check (`load_overlay_rgb` raises on
a size mismatch rather than silently resizing).
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import cellsens_ingest as ci  # noqa: E402

FOCI_PARAMS = dict(
    foci_min_val=90.0,
    foci_min_diff=40.0,
    hole_fill=True,
    max_gap_close_px=2,
    min_focus_area_um2=1.0,
    max_focus_area_um2=1000.0,
    min_circularity=0.3,
    outline_min_r=180.0,
    outline_max_g=60.0,
    outline_max_b=60.0,
)
NUCLEUS_PARAMS = dict(
    outline_min_r=180.0,
    outline_max_g=60.0,
    outline_max_b=60.0,
    outline_close_radius_px=3,
    nucleus_min_area_um2=1.0,
    nucleus_max_area_um2=100000.0,
)


def test_hollow_ring_fills_to_solid_disc_of_expected_radius():
    """A cyan RING (cellSens marks the rim of a large focus, not its centre) must
    become a solid filled disc close to the ring's own outer radius after ingest —
    not stay hollow, and not shrink/grow wildly.
    """
    H, W = 60, 60
    yy, xx = np.mgrid[0:H, 0:W]
    cy, cx, r_out, r_in = 30, 30, 12, 8
    dist2 = (yy - cy) ** 2 + (xx - cx) ** 2
    ring = (dist2 <= r_out**2) & (dist2 >= r_in**2)

    rgb = np.zeros((H, W, 3), dtype=np.int32)
    rgb[ring] = [0, 150, 150]  # cyan

    outline_mask = np.zeros((H, W), dtype=bool)
    labels, stats = ci.extract_foci_labels(
        rgb, ci.cyan_foci_mask, outline_mask, FOCI_PARAMS, pixel_size_um=1.0
    )

    expected_area = np.pi * r_out**2
    got_area = int((labels > 0).sum())
    assert stats.n_foci_kept == 1, stats
    assert stats.n_foci_holes_filled == 1, stats
    # A discretized disc of radius r_out won't hit pi*r^2 exactly — allow 10%.
    assert abs(got_area - expected_area) / expected_area < 0.10, (got_area, expected_area)
    # It must actually be solid now, not a ring: every pixel within a small radius of
    # the centre is part of the focus.
    assert labels[cy, cx] > 0, "centre pixel is still empty — hole was not filled"
    print(
        f"test_hollow_ring_fills_to_solid_disc_of_expected_radius: PASS (area={got_area}, expected~{expected_area:.0f})"
    )


def test_two_adjacent_foci_stay_separate_after_closing():
    """Two distinct nearby foci must not merge into one during hole-fill/closing,
    regardless of how close together they are — each is closed in isolation, in a
    crop containing only its own raw pixels (see extract_foci_labels's docstring).
    """
    H, W = 60, 100
    yy, xx = np.mgrid[0:H, 0:W]
    ring1 = ((yy - 30) ** 2 + (xx - 25) ** 2 <= 100) & ((yy - 30) ** 2 + (xx - 25) ** 2 >= 49)
    ring2 = ((yy - 30) ** 2 + (xx - 55) ** 2 <= 100) & ((yy - 30) ** 2 + (xx - 55) ** 2 >= 49)  # 6px gap
    rgb = np.zeros((H, W, 3), dtype=np.int32)
    rgb[ring1 | ring2] = [0, 150, 150]

    outline_mask = np.zeros((H, W), dtype=bool)
    labels, stats = ci.extract_foci_labels(
        rgb, ci.cyan_foci_mask, outline_mask, FOCI_PARAMS, pixel_size_um=1.0
    )

    unique_ids = sorted(set(np.unique(labels)) - {0})
    assert len(unique_ids) == 2, f"expected 2 distinct foci, got {len(unique_ids)}: {unique_ids}"
    areas = [int((labels == i).sum()) for i in unique_ids]
    assert all(a > 200 for a in areas), areas  # both filled, not left as thin rings
    assert abs(areas[0] - areas[1]) < 5, "two identical rings filled to very different areas"
    print(f"test_two_adjacent_foci_stay_separate_after_closing: PASS (n={len(unique_ids)}, areas={areas})")


def test_red_outline_square_fills_to_solid_nucleus_mask():
    """A red-outlined square (the simplest possible closed nucleus outline) must
    become a solid filled mask of exactly its interior area.
    """
    H, W = 100, 100
    rgb = np.zeros((H, W, 3), dtype=np.int32)
    outline = np.zeros((H, W), dtype=bool)
    outline[20, 20:80] = True
    outline[79, 20:80] = True
    outline[20:80, 20] = True
    outline[20:80, 79] = True
    rgb[outline] = [200, 0, 0]

    rois = ci.extract_nucleus_rois(rgb, NUCLEUS_PARAMS, pixel_size_um=1.0)
    assert len(rois) == 1, f"expected exactly 1 ROI, got {len(rois)}"
    expected_area = 60 * 60  # rows/cols 20..79 inclusive
    assert rois[0].area_px == expected_area, (rois[0].area_px, expected_area)
    assert rois[0].mask[50, 50], "centre of the square is not part of the filled ROI"
    print(f"test_red_outline_square_fills_to_solid_nucleus_mask: PASS (area={rois[0].area_px})")


def test_two_close_separate_nuclei_are_not_merged():
    """Regression test: two already-closed outline rings only ~2px apart at their
    nearest point (a real case found during validation) must be
    extracted as 2 separate ROIs, not fused into one. A naive single-pass global
    closing at radius 3 bridges a 2px gap and fuses them; the two-pass design
    (accept already-closed rings first, with NO closing, before closing is ever
    applied) must not.
    """
    H, W = 200, 150
    yy, xx = np.mgrid[0:H, 0:W]

    def ring_mask(cy, cx, r_out, r_in):
        d2 = (yy - cy) ** 2 + (xx - cx) ** 2
        return (d2 <= r_out**2) & (d2 >= r_in**2)

    # Two 30px-radius rings, centres 62px apart -> outer edges ~2px apart.
    ring_a = ring_mask(70, 75, 30, 27)
    ring_b = ring_mask(132, 75, 30, 27)
    rgb = np.zeros((H, W, 3), dtype=np.int32)
    rgb[ring_a | ring_b] = [200, 0, 0]

    rois = ci.extract_nucleus_rois(rgb, NUCLEUS_PARAMS, pixel_size_um=1.0)
    assert len(rois) == 2, f"expected 2 separate ROIs, got {len(rois)} (areas: {[r.area_px for r in rois]})"
    expected_area = np.pi * (30**2 - 0)  # filled disc, not the ring itself
    for roi in rois:
        assert abs(roi.area_px - expected_area) / expected_area < 0.15, (roi.area_px, expected_area)
    print(f"test_two_close_separate_nuclei_are_not_merged: PASS (areas={[r.area_px for r in rois]})")


def test_rois_to_label_mask_assigns_dense_sequential_ids():
    """Selecting 2 nuclei in one field must become a single label mask with
    exactly ids {1, 2}, each id's area matching the corresponding ROI's own area —
    the same label-mask convention every other pipeline module expects.
    """
    H, W = 50, 100
    mask_a = np.zeros((H, W), dtype=bool)
    mask_a[10:20, 10:20] = True  # 100px
    mask_b = np.zeros((H, W), dtype=bool)
    mask_b[10:25, 60:75] = True  # 225px
    rois = [
        ci.NucleusROI(mask=mask_a, area_px=100, bbox=(10, 10, 20, 20)),
        ci.NucleusROI(mask=mask_b, area_px=225, bbox=(10, 60, 25, 75)),
    ]
    labels = ci.rois_to_label_mask(rois, (H, W))
    assert set(np.unique(labels)) == {0, 1, 2}, np.unique(labels)
    assert int((labels == 1).sum()) == 100
    assert int((labels == 2).sum()) == 225
    print("test_rois_to_label_mask_assigns_dense_sequential_ids: PASS")


def test_assign_foci_to_label_mask_drops_foci_outside_every_nucleus():
    """A focus centred inside a selected nucleus is assigned to it; a focus
    centred outside every selected nucleus is dropped, not fabricated onto the
    nearest one — direct pixel lookup, no ROI-matching involved.
    """
    nucleus_label_mask = np.zeros((50, 50), dtype=np.int32)
    nucleus_label_mask[10:20, 10:20] = 1

    foci_labels = np.zeros((50, 50), dtype=np.int32)
    foci_labels[14:16, 14:16] = 1  # inside nucleus 1
    foci_labels[40:42, 40:42] = 2  # outside every nucleus

    assignment = ci.assign_foci_to_label_mask(foci_labels, nucleus_label_mask)
    assert assignment == {1: 1}, assignment
    print("test_assign_foci_to_label_mask_drops_foci_outside_every_nucleus: PASS")


def test_load_overlay_rgb_raises_on_size_mismatch():
    """An overlay whose pixel dimensions don't match its raw TIFF's own field size
    must raise OverlayAlignmentError, not silently resize — a resized overlay's
    mask would no longer be pixel-aligned with the raw-TIFF intensity crop it gets
    read into downstream (io_utils.raw_channel_crop), corrupting every measurement
    without any visible error.
    """
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "wrong_size.png"
        Image.fromarray(np.zeros((512, 512, 3), dtype=np.uint8)).save(path)
        try:
            ci.load_overlay_rgb(path, expected_hw=(1024, 1024))
            raise AssertionError("expected OverlayAlignmentError, none was raised")
        except ci.OverlayAlignmentError:
            pass
    print("test_load_overlay_rgb_raises_on_size_mismatch: PASS")


def test_load_overlay_rgb_returns_array_when_size_matches():
    """A correctly-sized overlay loads normally, as a plain (H, W, 3) int32 array —
    confirming the alignment check doesn't false-positive on the common case.
    """
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp) / "right_size.png"
        Image.fromarray(np.full((1024, 1024, 3), 7, dtype=np.uint8)).save(path)
        rgb = ci.load_overlay_rgb(path, expected_hw=(1024, 1024))
        assert rgb.shape == (1024, 1024, 3), rgb.shape
        assert rgb.dtype == np.int32, rgb.dtype
        assert rgb[0, 0, 0] == 7, rgb[0, 0, 0]
    print("test_load_overlay_rgb_returns_array_when_size_matches: PASS")


if __name__ == "__main__":
    test_hollow_ring_fills_to_solid_disc_of_expected_radius()
    test_two_adjacent_foci_stay_separate_after_closing()
    test_red_outline_square_fills_to_solid_nucleus_mask()
    test_two_close_separate_nuclei_are_not_merged()
    test_rois_to_label_mask_assigns_dense_sequential_ids()
    test_assign_foci_to_label_mask_drops_foci_outside_every_nucleus()
    test_load_overlay_rgb_raises_on_size_mismatch()
    test_load_overlay_rgb_returns_array_when_size_matches()
    print("\nAll cellSens-ingest sanity tests passed.")
