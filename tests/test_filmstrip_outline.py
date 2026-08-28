#!/usr/bin/env python3
"""Regression tests for step3_randomization.py's `_polygon_from_mask` — the
Randomization viz filmstrip's nucleus-outline contour tracer.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_filmstrip_outline.py

Background: `nucleus_mask` is always `region.image` (bbox-cropped to the
tight box around the mask's own foreground pixels), which by definition
touches every edge of its own bounding box. `skimage.measure.find_contours`
cannot trace a single closed loop through a mask that touches the array
border, and fragments into multiple open pieces instead — `_polygon_from_mask`
used to silently keep only the longest fragment (a corner wedge), while the
viewer's foci correctly spanned the mask's real, much larger extent. This was
confirmed against a real nucleus (MED1_IF_2_DHT_0001 n1) AND against a random
sample of 47 other real nuclei, all of which fragmented under the old code.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import step3_randomization as s3r  # noqa: E402


def _diamond_mask(n: int) -> np.ndarray:
    """A mask that touches all 4 edges of its own bounding box at single
    vertices — the exact pathological shape that fragments under raw
    `skimage.measure.find_contours` (confirmed: 4 disjoint pieces for n=21).
    """
    yy, xx = np.mgrid[0:n, 0:n]
    c = n // 2
    return (np.abs(yy - c) + np.abs(xx - c)) <= c


def test_border_touching_mask_yields_one_complete_outline():
    mask = _diamond_mask(21)
    logs = []
    polygon, ok = s3r._polygon_from_mask(mask, log_fn=logs.append, context="test")
    assert ok is True, (polygon, logs)
    assert logs == []  # no degenerate-outline warning on a healthy mask
    xs = [p[0] for p in polygon]
    ys = [p[1] for p in polygon]
    h, w = mask.shape
    # the outline must reach all 4 edges — the mask does, by construction
    assert min(xs) <= 1.0 and max(xs) >= w - 2.0
    assert min(ys) <= 1.0 and max(ys) >= h - 2.0
    print("test_border_touching_mask_yields_one_complete_outline: PASS")


def test_solid_rectangle_still_works():
    # trivial case that never fragmented — must not regress
    mask = np.ones((12, 9), dtype=bool)
    polygon, ok = s3r._polygon_from_mask(mask)
    assert ok is True
    assert len(polygon) > 0
    print("test_solid_rectangle_still_works: PASS")


def test_empty_mask_flagged_not_silently_drawn():
    mask = np.zeros((10, 10), dtype=bool)
    logs = []
    polygon, ok = s3r._polygon_from_mask(mask, log_fn=logs.append, context="empty_nucleus")
    assert polygon == []
    assert ok is False
    assert len(logs) == 1 and "FAILED" in logs[0] and "empty_nucleus" in logs[0]
    print("test_empty_mask_flagged_not_silently_drawn: PASS")


def test_placement_mask_unaffected_by_outline_padding():
    # The outline fix pads/closes/dilates a COPY for contour tracing only —
    # the real nucleus_mask passed into placement
    # (pipeline.randomization._valid_origins) must stay byte-identical, never
    # touched by _polygon_from_mask.
    mask = _diamond_mask(21)
    before = mask.copy()
    s3r._polygon_from_mask(mask)
    assert np.array_equal(mask, before)
    print("test_placement_mask_unaffected_by_outline_padding: PASS")


def _notched_disk_mask(n: int) -> np.ndarray:
    """An irregular mask with a concave notch and a diagonal-only pinch —
    the shape that (pre-dilation) produced foci-outside-the-drawn-outline
    reports against real data: a real-data audit across every filmstrip in a
    full run (~3.1M observed + randomized foci centroids) found 875 (0.03%,
    in 227/264 nuclei) landing a fraction of a pixel outside the traced
    polygon despite EVERY one being placed strictly inside the true mask by
    pipeline.randomization._valid_origins (see that function's own
    exhaustive brute-force-cross-checked test, test_case_c/g in
    tests/test_randomization.py). All were marching-squares boundary-
    placement edge cases at the outermost rows/columns or narrow necks, not
    real escapes.
    """
    from skimage.draw import disk

    mask = np.zeros((n, n), dtype=bool)
    rr, cc = disk((n // 2, n // 2), n // 2 - 1, shape=mask.shape)
    mask[rr, cc] = True
    mask[2 : n // 3, n // 2 - 2 : n // 2 + 2] = False  # concave notch from one edge
    return mask


def test_dilated_outline_encloses_every_mask_pixel_center():
    # Every True pixel's own center must land strictly inside the traced
    # polygon — not just touching it — for any point later placed on that
    # pixel (a focus's centroid) to render inside the drawn line. This is the
    # property the pre-dilation tracer violated for ~0.03% of real foci.
    from matplotlib.path import Path as MplPath

    mask = _notched_disk_mask(41)
    polygon, ok = s3r._polygon_from_mask(mask)
    assert ok is True
    assert len(polygon) > 0
    path = MplPath(polygon)
    ys, xs = np.nonzero(mask)
    points = np.column_stack([xs, ys]).astype(float)
    inside = path.contains_points(points)
    assert inside.all(), f"{(~inside).sum()}/{len(points)} mask-pixel centers fell outside the traced outline"
    print(f"test_dilated_outline_encloses_every_mask_pixel_center: PASS ({len(points)} pixel centers checked)")


def test_frames_inside_outline_detects_a_real_escape():
    polygon = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0], [0.0, 0.0]]
    observed = [[5.0, 5.0]]
    frames = [[[5.0, 5.0], [1.0, 1.0]], [[50.0, 50.0]]]  # second frame has a point far outside
    assert s3r._frames_inside_outline(polygon, observed, frames) is False
    print("test_frames_inside_outline_detects_a_real_escape: PASS")


def test_frames_inside_outline_passes_when_everything_is_confined():
    polygon = [[0.0, 0.0], [10.0, 0.0], [10.0, 10.0], [0.0, 10.0], [0.0, 0.0]]
    observed = [[5.0, 5.0]]
    frames = [[[5.0, 5.0], [1.0, 1.0]], [[9.0, 9.0]]]
    assert s3r._frames_inside_outline(polygon, observed, frames) is True
    print("test_frames_inside_outline_passes_when_everything_is_confined: PASS")


def test_frames_inside_outline_fails_closed_on_empty_polygon():
    # An empty outline (tracing already failed) must never be reported as
    # "foci confirmed inside" — that would silently hide a broken outline
    # behind a falsely-reassuring confinement flag.
    assert s3r._frames_inside_outline([], [[1.0, 1.0]], []) is False
    print("test_frames_inside_outline_fails_closed_on_empty_polygon: PASS")


# ─────────────────────────────────────────────────────────────────────────────
# Exact foci shapes (dilate=False path + _focus_local_shape) — added for the
# Randomization page's true-footprint foci rendering. Real detected foci can
# be tiny (min_focus_area_um2 in foci_params.yaml), so the closing step that
# fixes marching-squares fragmentation has to actually WORK at that size —
# scipy's binary_closing default border_value=0 treats out-of-array as
# background during the erosion half, which erases any foreground shape
# smaller than the 3x3 structuring element entirely (confirmed: a lone 1x1
# True pixel, and a 2x2 diagonal-touch pair, both closed to all-False).
# border_value=1 fixes this — these tests are the regression coverage.
# ─────────────────────────────────────────────────────────────────────────────


def test_single_pixel_mask_not_erased_by_closing():
    # Regression test: scipy's binary_closing, applied directly to a mask
    # that touches its own array edge (region.image always does), erases any
    # foreground shape smaller than the 3x3 structuring element entirely —
    # confirmed on exactly this mask before padding-before-closing was added.
    mask = np.array([[True]])
    polygon, ok = s3r._polygon_from_mask(mask, dilate=False)
    assert ok is True
    assert len(polygon) > 0, "a lone foreground pixel must not close away to nothing"
    print("test_single_pixel_mask_not_erased_by_closing: PASS")


def test_focus_local_shape_single_pixel():
    from skimage import measure

    mask = np.zeros((3, 3), dtype=bool)
    mask[1, 1] = True
    region = measure.regionprops(mask.astype(int))[0]
    shape = s3r._focus_local_shape(region)
    assert len(shape) > 0
    # A single pixel's own boundary is a 1x1 square centred on its centroid —
    # every point sits within 0.5 (half a pixel) of the origin in both axes.
    assert all(abs(x) <= 0.51 and abs(y) <= 0.51 for x, y in shape)
    print("test_focus_local_shape_single_pixel: PASS")


def test_focus_local_shape_is_centroid_relative():
    from skimage import measure

    # An off-centre round blob within its own bbox — a genuine confinement
    # test that the returned shape is re-centred on the region's OWN
    # centroid, not left in raw local-mask coordinates.
    yy, xx = np.mgrid[0:20, 0:20]
    mask = ((yy - 12) ** 2 + (xx - 6) ** 2) <= 16  # off-centre disk, radius 4
    region = measure.regionprops(mask.astype(int))[0]
    shape = s3r._focus_local_shape(region)
    assert len(shape) > 0
    xs = [p[0] for p in shape]
    ys = [p[1] for p in shape]
    # centroid-relative: roughly symmetric about (0, 0) for a symmetric disk
    assert abs((min(xs) + max(xs)) / 2) < 0.6
    assert abs((min(ys) + max(ys)) / 2) < 0.6
    print("test_focus_local_shape_is_centroid_relative: PASS")


def test_focus_local_shape_preserves_true_area_no_dilation():
    # dilate=False must NOT visibly inflate a focus the way the nucleus
    # outline's dilate=True deliberately does — the traced polygon's area
    # should stay close to the true pixel count, not balloon outward.
    from skimage import measure

    yy, xx = np.mgrid[0:20, 0:20]
    mask = ((yy - 10) ** 2 + (xx - 10) ** 2) <= 16  # radius-4 disk, area 49px
    region = measure.regionprops(mask.astype(int))[0]
    shape = s3r._focus_local_shape(region)

    def poly_area(pts):
        a = 0.0
        n = len(pts)
        for i in range(n):
            x1, y1 = pts[i]
            x2, y2 = pts[(i + 1) % n]
            a += x1 * y2 - x2 * y1
        return abs(a) / 2

    true_area = int(mask.sum())
    area = poly_area(shape)
    # marching-squares traces the half-pixel boundary, so a modest (<15%)
    # undershoot from the raw pixel count is expected and fine; a dilated
    # trace of this same disk would instead OVERSHOOT by roughly its
    # perimeter (~25px, >50%) — the two are easily distinguished.
    assert 0.85 * true_area <= area <= 1.05 * true_area, (area, true_area)
    print(f"test_focus_local_shape_preserves_true_area_no_dilation: PASS (area={area:.1f} vs true={true_area})")


if __name__ == "__main__":
    test_border_touching_mask_yields_one_complete_outline()
    test_solid_rectangle_still_works()
    test_empty_mask_flagged_not_silently_drawn()
    test_placement_mask_unaffected_by_outline_padding()
    test_dilated_outline_encloses_every_mask_pixel_center()
    test_frames_inside_outline_detects_a_real_escape()
    test_frames_inside_outline_passes_when_everything_is_confined()
    test_frames_inside_outline_fails_closed_on_empty_polygon()
    test_single_pixel_mask_not_erased_by_closing()
    test_focus_local_shape_single_pixel()
    test_focus_local_shape_is_centroid_relative()
    test_focus_local_shape_preserves_true_area_no_dilation()
    print("\nAll filmstrip-outline sanity tests passed.")
