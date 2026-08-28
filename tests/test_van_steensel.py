#!/usr/bin/env python3
"""Sanity test for pipeline/van_steensel.py's cross-correlation function.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_van_steensel.py
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import van_steensel  # noqa: E402

SIZE = 40


def _shared_pattern() -> np.ndarray:
    cols = np.arange(SIZE).reshape(1, -1)
    return (50 + 40 * np.sin(cols / 3.0)) * np.ones((SIZE, 1))


def test_ccf_recovers_a_known_shift():
    """GFP built from the red pattern rolled +5px should peak at shift = +5,
    not 0 or -5 — this pins down the sign convention (GFP shift relative to
    fixed red), not just "a peak exists somewhere".
    """
    pattern = _shared_pattern()
    nucleus_mask = np.ones((SIZE, SIZE), dtype=bool)
    rng = np.random.default_rng(0)
    red = pattern + rng.normal(0, 3, size=(SIZE, SIZE))
    green = np.roll(pattern, 5, axis=1) + rng.normal(0, 3, size=(SIZE, SIZE))

    result = van_steensel.compute_ccf(green, red, nucleus_mask, shift_range_px=15)
    assert result.peak_shift_px == 5, result.peak_shift_px
    assert result.pearson_r[list(result.shifts_px).index(5)] > 0.95
    print(f"test_ccf_recovers_a_known_shift: PASS (peak_shift_px={result.peak_shift_px})")


def test_ccf_peaks_at_zero_when_aligned():
    pattern = _shared_pattern()
    nucleus_mask = np.ones((SIZE, SIZE), dtype=bool)
    rng = np.random.default_rng(0)
    red = pattern + rng.normal(0, 3, size=(SIZE, SIZE))
    green = pattern + rng.normal(0, 3, size=(SIZE, SIZE))

    result = van_steensel.compute_ccf(green, red, nucleus_mask, shift_range_px=15)
    assert result.peak_shift_px == 0, result.peak_shift_px
    print("test_ccf_peaks_at_zero_when_aligned: PASS")


if __name__ == "__main__":
    test_ccf_recovers_a_known_shift()
    test_ccf_peaks_at_zero_when_aligned()
    print("\nAll Van Steensel CCF sanity tests passed.")
