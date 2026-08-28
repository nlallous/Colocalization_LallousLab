#!/usr/bin/env python3
"""Sanity tests for pipeline/foci_detect.py's own-foci detector, on synthetic
crops with a known answer (real puncta placed at known locations, at known
counts, some deliberately outside the nucleus mask or below threshold).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_foci_detect.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import foci_detect  # noqa: E402

PARAMS = {
    "tophat_radius_px": 4,
    "adaptive_block_size_px": 15,
    "adaptive_offset": 50.0,
    "intensity_floor": 1000.0,
    "min_focus_area_um2": 0.005,
    "max_focus_area_um2": 2.0,
    "min_circularity": 0.5,
    "min_prominence": 200.0,
    "min_distance_px": 3,
}
PIXEL_SIZE_UM = 0.0788
FAILURES: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        FAILURES.append(message)
        print(f"FAIL: {message}")
    else:
        print(f"ok: {message}")


def _blank_crop(size: int = 80, background: float = 500.0) -> np.ndarray:
    rng = np.random.default_rng(0)
    return background + rng.normal(0, 15, size=(size, size)).clip(min=0)


def _draw_dot(img: np.ndarray, cy: int, cx: int, radius: int, peak: float) -> None:
    yy, xx = np.mgrid[0 : img.shape[0], 0 : img.shape[1]]
    dist2 = (yy - cy) ** 2 + (xx - cx) ** 2
    sigma2 = (radius / 1.5) ** 2
    img += peak * np.exp(-dist2 / (2 * sigma2))


def _circle_mask(size: int, cy: int, cx: int, radius: int) -> np.ndarray:
    yy, xx = np.mgrid[0:size, 0:size]
    return ((yy - cy) ** 2 + (xx - cx) ** 2) <= radius**2


def test_finds_distinct_dots_inside_nucleus():
    img = _blank_crop()
    nucleus = _circle_mask(80, 40, 40, 35)
    dots = [(25, 25), (55, 25), (40, 55)]
    for cy, cx in dots:
        _draw_dot(img, cy, cx, radius=4, peak=3000)

    labels = foci_detect.detect_foci_in_nucleus(img, nucleus, PARAMS, PIXEL_SIZE_UM)
    n_found = int(labels.max())
    check(n_found == len(dots), f"finds all {len(dots)} distinct dots (found {n_found})")

    for cy, cx in dots:
        check(labels[cy, cx] > 0, f"a focus label covers the dot centered at ({cy},{cx})")
    print("test_finds_distinct_dots_inside_nucleus: PASS" if n_found == len(dots) else "test_finds_distinct_dots_inside_nucleus: SEE FAILURES ABOVE")


def test_drops_dot_outside_nucleus_mask():
    img = _blank_crop()
    nucleus = _circle_mask(80, 40, 40, 25)
    _draw_dot(img, 40, 40, radius=4, peak=3000)  # inside
    _draw_dot(img, 5, 5, radius=4, peak=3000)  # well outside the nucleus

    labels = foci_detect.detect_foci_in_nucleus(img, nucleus, PARAMS, PIXEL_SIZE_UM)
    check(int(labels.max()) == 1, f"only the in-nucleus dot survives (found {int(labels.max())})")
    check(labels[40, 40] > 0, "the in-nucleus dot is labeled")
    check(labels[5, 5] == 0, "the outside-nucleus dot is dropped, not labeled")
    check(bool((labels[~nucleus] > 0).sum() == 0), "no labeled pixel falls outside the nucleus mask at all")


def test_below_intensity_floor_is_rejected():
    img = _blank_crop()
    nucleus = _circle_mask(80, 40, 40, 30)
    # A faint bump that never clears intensity_floor (background ~500 + small bump).
    _draw_dot(img, 40, 40, radius=4, peak=50)

    labels = foci_detect.detect_foci_in_nucleus(img, nucleus, PARAMS, PIXEL_SIZE_UM)
    check(int(labels.max()) == 0, "a too-faint bump below intensity_floor is rejected")


def test_splits_two_touching_dots_via_watershed():
    img = _blank_crop()
    nucleus = _circle_mask(80, 40, 40, 35)
    _draw_dot(img, 38, 40, radius=4, peak=3000)
    _draw_dot(img, 47, 40, radius=4, peak=3000)  # ~9px away, touching footprints

    labels = foci_detect.detect_foci_in_nucleus(img, nucleus, PARAMS, PIXEL_SIZE_UM)
    n_found = int(labels.max())
    check(n_found == 2, f"two close-but-distinct dots stay split, not merged (found {n_found})")


def test_empty_crop_returns_all_zero():
    img = _blank_crop()
    nucleus = _circle_mask(80, 40, 40, 30)
    labels = foci_detect.detect_foci_in_nucleus(img, nucleus, PARAMS, PIXEL_SIZE_UM)
    check(int(labels.max()) == 0, "a crop with no real signal detects zero foci")
    check(labels.shape == img.shape, "output shape matches input crop shape")


def main() -> None:
    test_finds_distinct_dots_inside_nucleus()
    test_drops_dot_outside_nucleus_mask()
    test_below_intensity_floor_is_rejected()
    test_splits_two_touching_dots_via_watershed()
    test_empty_crop_returns_all_zero()
    if FAILURES:
        print(f"\n{len(FAILURES)} failure(s)")
        sys.exit(1)
    print("\nAll foci_detect sanity tests passed.")


if __name__ == "__main__":
    main()
