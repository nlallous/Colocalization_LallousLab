#!/usr/bin/env python3
"""Sanity test for pipeline/colocalization.py's core geometry, on a synthetic image
with a hand-worked known answer.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_colocalization_geometry.py

Layout (20x20 grid, all coordinates [row_start:row_end, col_start:col_end)):
  GFP focus A:      rows 0:4,  cols 0:4    (4x4 = 16 px)   intensity 100
  GFP focus B:      rows 0:4,  cols 10:13  (4x3 = 12 px)   intensity 50
  partner focus X:  rows 0:4,  cols 2:6    (4x4 = 16 px)   intensity 200
  partner focus Y:  rows 10:13, cols 10:13 (3x3 = 9 px)    intensity 80

A and X overlap at rows 0:4, cols 2:4 -> 4 rows x 2 cols = 8 px. B and Y do not overlap
anything. This is deliberately simple enough to check by direct enumeration rather than
trusting the module under test. "partner" stands in for whichever red-channel assay
(MED1/RNAPOLII/PLA) a given run is analyzing — the geometry/math is identical for all
three.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import colocalization  # noqa: E402

SIZE = 20


def build_synthetic():
    gfp_labels = np.zeros((SIZE, SIZE), dtype=np.int32)
    gfp_labels[0:4, 0:4] = 1  # A
    gfp_labels[0:4, 10:13] = 2  # B

    partner_labels = np.zeros((SIZE, SIZE), dtype=np.int32)
    partner_labels[0:4, 2:6] = 1  # X
    partner_labels[10:13, 10:13] = 2  # Y

    gfp_intensity = np.zeros((SIZE, SIZE), dtype=np.float64)
    gfp_intensity[gfp_labels == 1] = 100.0
    gfp_intensity[gfp_labels == 2] = 50.0

    partner_intensity = np.zeros((SIZE, SIZE), dtype=np.float64)
    partner_intensity[partner_labels == 1] = 200.0
    partner_intensity[partner_labels == 2] = 80.0

    return gfp_labels, partner_labels, gfp_intensity, partner_intensity


def test_object_based_overlap():
    gfp_labels, partner_labels, _, _ = build_synthetic()
    result = colocalization.object_based_overlap(gfp_labels, partner_labels, overlap_fraction_threshold=0.3)

    assert result.n_gfp_foci == 2
    assert result.n_partner_foci == 2
    # A: 8/16=0.5 >= 0.3 -> colocalized. B: 0/12=0.0 -> not.
    assert result.n_gfp_overlapping == 1, result
    assert abs(result.fraction_gfp_overlapping - 0.5) < 1e-9
    # X: 8/16=0.5 >= 0.3 -> colocalized. Y: 0/9=0.0 -> not.
    assert result.n_partner_overlapping == 1, result
    assert abs(result.fraction_partner_overlapping - 0.5) < 1e-9

    assert result.total_overlap_area_px == 8
    assert result.total_gfp_area_px == 16 + 12
    assert result.total_partner_area_px == 16 + 9
    assert abs(result.area_overlap_fraction_of_gfp - 8 / 28) < 1e-9
    assert abs(result.area_overlap_fraction_of_partner - 8 / 25) < 1e-9
    print("test_object_based_overlap: PASS")


def test_object_based_overlap_threshold_boundary():
    """At a threshold above the true overlap fraction (0.5), nothing should pass."""
    gfp_labels, partner_labels, _, _ = build_synthetic()
    result = colocalization.object_based_overlap(gfp_labels, partner_labels, overlap_fraction_threshold=0.6)
    assert result.n_gfp_overlapping == 0, result
    assert result.n_partner_overlapping == 0, result
    print("test_object_based_overlap_threshold_boundary: PASS")


def test_masked_pixel_manders_pearson():
    gfp_labels, partner_labels, gfp_intensity, partner_intensity = build_synthetic()
    result = colocalization.masked_pixel_manders_pearson(
        gfp_labels, partner_labels, gfp_intensity, partner_intensity
    )

    # M1 = GFP intensity in (GFP-foci AND partner-foci) / GFP intensity in GFP-foci
    #    = (8 px @ 100, the A-X overlap) / (16 px @ 100 [A] + 12 px @ 50 [B])
    #    = 800 / 2200
    expected_m1 = 800.0 / 2200.0
    assert abs(result.M1 - expected_m1) < 1e-9, (result.M1, expected_m1)

    # M2 = partner intensity in (partner-foci AND GFP-foci) / partner intensity in partner-foci
    #    = (8 px @ 200, the A-X overlap) / (16 px @ 200 [X] + 9 px @ 80 [Y])
    #    = 1600 / 3920
    expected_m2 = 1600.0 / 3920.0
    assert abs(result.M2 - expected_m2) < 1e-9, (result.M2, expected_m2)

    # Pearson's r over union(A,B,X,Y), enumerated independently of the module under
    # test as five pixel groups by (gfp_value, partner_value):
    #   8 px in A only            (not X): (100,   0)
    #   8 px in A ∩ X:                     (100, 200)
    #   12 px in B (no partner overlap):   ( 50,   0)
    #   8 px in X only            (not A): (  0, 200)
    #   9 px in Y:                         (  0,  80)
    gfp_vals = np.array([100] * 8 + [100] * 8 + [50] * 12 + [0] * 8 + [0] * 9, dtype=np.float64)
    partner_vals = np.array([0] * 8 + [200] * 8 + [0] * 12 + [200] * 8 + [80] * 9, dtype=np.float64)
    assert len(gfp_vals) == result.n_mask_union_px == 45
    expected_r = float(np.corrcoef(gfp_vals, partner_vals)[0, 1])
    assert abs(result.pearson_r - expected_r) < 1e-9, (result.pearson_r, expected_r)

    # MOC = sum(Gi*Ri) / sqrt(sum(Gi^2) * sum(Ri^2)), no mean subtraction.
    expected_moc = float(
        np.sum(gfp_vals * partner_vals) / np.sqrt(np.sum(gfp_vals**2) * np.sum(partner_vals**2))
    )
    assert abs(result.moc - expected_moc) < 1e-9, (result.moc, expected_moc)
    print(
        f"test_masked_pixel_manders_pearson: PASS (M1={result.M1:.4f} M2={result.M2:.4f} r={result.pearson_r:.4f})"
    )


def test_empty_channel_is_nan_not_crash():
    """A nucleus with zero foci in one channel must produce NaN, not a divide-by-zero crash."""
    empty = np.zeros((10, 10), dtype=np.int32)
    one_focus = np.zeros((10, 10), dtype=np.int32)
    one_focus[2:5, 2:5] = 1
    intensity_zero = np.zeros((10, 10), dtype=np.float64)
    intensity_one = np.ones((10, 10), dtype=np.float64) * 50.0

    overlap = colocalization.object_based_overlap(empty, one_focus, overlap_fraction_threshold=0.3)
    assert overlap.n_gfp_foci == 0
    assert np.isnan(overlap.fraction_gfp_overlapping)
    assert np.isnan(overlap.area_overlap_fraction_of_gfp)

    masked = colocalization.masked_pixel_manders_pearson(empty, one_focus, intensity_zero, intensity_one)
    assert np.isnan(masked.M1)
    assert np.isnan(masked.moc)  # zero GFP signal in the mask union -> zero MOC denominator
    print("test_empty_channel_is_nan_not_crash: PASS")


if __name__ == "__main__":
    test_object_based_overlap()
    test_object_based_overlap_threshold_boundary()
    test_masked_pixel_manders_pearson()
    test_empty_channel_is_nan_not_crash()
    print("\nAll colocalization geometry sanity tests passed.")
