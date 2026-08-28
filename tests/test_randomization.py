#!/usr/bin/env python3
"""Synthetic validation for pipeline/randomization.py's Monte Carlo null test.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_randomization.py

Three cases, matching the validation plan agreed with the analyst:
  (a) GFP foci placed ON the red foci -> high enrichment, tiny empirical p.
  (b) GFP foci placed well away from red, at a position drawn from the exact
      same random-valid-placement mechanism as the null itself -> observed is
      by construction exchangeable with the null population, so p should NOT
      be tiny and enrichment should sit near 1.
  (c) Object-mode placement geometry (_valid_origins) is cross-checked against
      a brute-force reference on an irregular (non-convex) nucleus mask and a
      non-rectangular (L-tromino) focus shape: every returned origin keeps the
      translated focus's exact pixel count fully inside the nucleus mask, and
      nothing valid is missed.
  (e) reject_object_overlap, easy case: a few small foci in a nucleus large
      enough that non-overlap is trivially achievable -> across many draws, no
      two placed foci ever share a pixel, and n_forced_overlaps == 0.
  (f) reject_object_overlap, overcrowded case: enough foci that total area
      approaches the nucleus area -> forced overlaps are counted and reported
      (not silently dropped/ignored), and every focus is still placed
      (n_objects pixel groups present in every draw).
  (g) End-to-end confinement self-check: many draws (both reject_object_overlap
      settings) on an irregular, multi-object nucleus -> every placed focus's
      PIXELS, not just its centroid, land inside the true nucleus mask, every
      time.
"""

from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
from skimage.draw import disk

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import randomization  # noqa: E402

SIZE = 60
CENTER = (30, 30)
RADIUS = 27
N_RANDOMIZATIONS = 800
SEED = 0


def _make_nucleus_mask() -> np.ndarray:
    mask = np.zeros((SIZE, SIZE), dtype=bool)
    rr, cc = disk(CENTER, RADIUS, shape=mask.shape)
    mask[rr, cc] = True
    return mask


def _square_labels(centers: list[tuple[int, int]], half: int) -> np.ndarray:
    labels = np.zeros((SIZE, SIZE), dtype=np.int32)
    for i, (r, c) in enumerate(centers, start=1):
        labels[r - half : r + half, c - half : c + half] = i
    return labels


def test_case_a_gfp_on_red_is_highly_enriched():
    nucleus_mask = _make_nucleus_mask()
    red_centers = [(18, 18), (42, 42)]
    partner_labels = _square_labels(red_centers, half=3)  # 6x6 squares
    gfp_labels = partner_labels.copy()  # exact same footprint -> full overlap

    partner_intensity = np.full((SIZE, SIZE), 5.0)
    partner_intensity[partner_labels > 0] = 200.0
    gfp_intensity = np.full((SIZE, SIZE), 5.0)
    gfp_intensity[gfp_labels > 0] = 150.0

    result = randomization.run_nucleus_randomization(
        gfp_labels,
        partner_labels,
        gfp_intensity,
        partner_intensity,
        nucleus_mask,
        pixel_size_um=1.0,
        overlap_fraction_threshold=0.3,
        n_randomizations=N_RANDOMIZATIONS,
        seed=SEED,
        nn_threshold_um=5.0,
        mode="object",
    )

    assert result.object_overlap.observed == 1.0, result.object_overlap
    assert result.object_overlap.enrichment > 5, result.object_overlap
    assert result.object_overlap.p_value < 0.05, result.object_overlap

    assert abs(result.moc.observed - 1.0) < 1e-9, result.moc
    assert result.moc.enrichment > 2, result.moc
    assert result.moc.p_value < 0.05, result.moc

    # Object-translation null for M1/M2: same exact-overlap footprint, so both
    # are observed at 1.0 (all GFP intensity sits in a partner focus and vice
    # versa) and highly enriched vs. chance placement of the same foci.
    assert abs(result.m1.observed - 1.0) < 1e-9, result.m1
    assert result.m1.enrichment > 2, result.m1
    assert result.m1.p_value < 0.05, result.m1
    assert abs(result.m2.observed - 1.0) < 1e-9, result.m2
    assert result.m2.enrichment > 2, result.m2
    assert result.m2.p_value < 0.05, result.m2

    # Red->green NN: observed distance is 0 (foci coincide); chance placement
    # is almost always farther away, so enrichment (null_mean/observed) should
    # not even be finite here -> just check the null itself is far from zero
    # and z is very negative (closer than chance).
    assert result.nn_mean_um.observed == 0.0, result.nn_mean_um
    assert result.nn_mean_um.null_mean > 5.0, result.nn_mean_um
    assert result.nn_mean_um.z_score < -2, result.nn_mean_um
    print(
        "test_case_a_gfp_on_red_is_highly_enriched: PASS "
        f"(object_overlap enrichment={result.object_overlap.enrichment:.1f}x p={result.object_overlap.p_value:.4f}, "
        f"moc enrichment={result.moc.enrichment:.1f}x p={result.moc.p_value:.4f}, "
        f"m1 enrichment={result.m1.enrichment:.1f}x p={result.m1.p_value:.4f}, "
        f"m2 enrichment={result.m2.enrichment:.1f}x p={result.m2.p_value:.4f})"
    )


def test_case_b_gfp_away_from_red_is_not_significant():
    """ "Away from red" here means an observed configuration with no special
    relationship to red at all — drawn from the exact same random-valid-
    placement mechanism the null itself samples from, so it is exchangeable
    with the null population by construction (not merely "far away", which
    would just test a different, equally special, alternative hypothesis).
    """
    nucleus_mask = _make_nucleus_mask()
    red_centers = [(15, 30), (30, 15), (30, 45), (45, 30)]
    partner_labels = _square_labels(red_centers, half=3)

    object_mask = np.ones((6, 6), dtype=bool)
    valid_origins = randomization._valid_origins(object_mask, nucleus_mask)
    draw_rng = np.random.default_rng(0)
    picked = valid_origins[draw_rng.choice(len(valid_origins), size=5, replace=False)]
    gfp_labels = np.zeros((SIZE, SIZE), dtype=np.int32)
    for i, (r0, c0) in enumerate(picked, start=1):
        gfp_labels[r0 : r0 + 6, c0 : c0 + 6] = i

    partner_intensity = np.full((SIZE, SIZE), 5.0)
    partner_intensity[partner_labels > 0] = 200.0
    gfp_intensity = np.full((SIZE, SIZE), 5.0)
    gfp_intensity[gfp_labels > 0] = 150.0

    result = randomization.run_nucleus_randomization(
        gfp_labels,
        partner_labels,
        gfp_intensity,
        partner_intensity,
        nucleus_mask,
        pixel_size_um=1.0,
        overlap_fraction_threshold=0.3,
        n_randomizations=N_RANDOMIZATIONS,
        seed=SEED,
        nn_threshold_um=5.0,
        mode="object",
    )

    # Object overlap is rare (0 or 1 objects colocalized out of 5) both observed
    # and by chance for foci this small relative to the nucleus — not a
    # meaningful signal either way, just "not significant".
    assert result.object_overlap.p_value > 0.3, result.object_overlap
    assert result.moc.p_value > 0.3, result.moc
    assert result.m1.p_value > 0.3, result.m1
    assert result.m2.p_value > 0.3, result.m2

    # NN mean distance is the well-behaved continuous readout for "no real
    # spatial relationship": observed should land within the bulk of the null
    # distribution, not out in a significance tail, and enrichment near 1.
    assert 0.05 < result.nn_mean_um.p_value < 0.95, result.nn_mean_um
    assert 0.5 < result.nn_mean_um.enrichment < 2.0, result.nn_mean_um
    print(
        "test_case_b_gfp_away_from_red_is_not_significant: PASS "
        f"(object_overlap p={result.object_overlap.p_value:.4f}, moc p={result.moc.p_value:.4f}, "
        f"nn_mean enrichment={result.nn_mean_um.enrichment:.3f} p={result.nn_mean_um.p_value:.4f})"
    )


def _brute_force_valid_origins(object_mask: np.ndarray, nucleus_mask: np.ndarray) -> set[tuple[int, int]]:
    oh, ow = object_mask.shape
    nh, nw = nucleus_mask.shape
    valid = set()
    for i in range(nh - oh + 1):
        for j in range(nw - ow + 1):
            window = nucleus_mask[i : i + oh, j : j + ow]
            if np.array_equal(window & object_mask, object_mask):
                valid.add((i, j))
    return valid


def test_case_c_object_mode_placement_geometry():
    # Irregular (non-convex) nucleus: a disk with a notch carved out of one edge.
    nucleus_mask = np.zeros((12, 12), dtype=bool)
    rr, cc = disk((6, 6), 5, shape=nucleus_mask.shape)
    nucleus_mask[rr, cc] = True
    nucleus_mask[2:5, 8:10] = False

    # Non-rectangular focus shape (L-tromino, 3px): X X / X .
    object_mask = np.array([[True, True], [True, False]])
    object_area = int(object_mask.sum())

    valid = randomization._valid_origins(object_mask, nucleus_mask)
    valid_set = {tuple(v) for v in valid}
    expected = _brute_force_valid_origins(object_mask, nucleus_mask)
    assert valid_set == expected, (valid_set ^ expected, "FFT-correlation result disagrees with brute force")
    assert len(valid_set) > 0, "test fixture must have at least one valid placement"

    local_coords = np.argwhere(object_mask)
    for origin in valid:
        translated = local_coords + origin
        assert len(translated) == object_area  # shape/area preserved by construction
        assert np.all(translated[:, 0] < nucleus_mask.shape[0])
        assert np.all(translated[:, 1] < nucleus_mask.shape[1])
        assert nucleus_mask[
            translated[:, 0], translated[:, 1]
        ].all(), "a translated placement landed outside the nucleus mask"

    # The object's own original (in-bounds, fully-contained) position must be
    # among the valid set — the algorithm should not miss genuinely valid spots.
    original_origin = (3, 3)
    original_translated = local_coords + original_origin
    if nucleus_mask[original_translated[:, 0], original_translated[:, 1]].all():
        assert original_origin in valid_set

    print(f"test_case_c_object_mode_placement_geometry: PASS ({len(valid_set)} valid placements found)")


def test_case_d_costes_block_scramble():
    """A GFP/red pair sharing a smooth, coarse-scale intensity pattern (wavelength
    well above block_px) should show real correlation that block-scrambling
    destroys: Costes' p should sit at the significant end (>= 0.95) for both
    Pearson's r and M1. Also checks the scramble conserves total intensity
    exactly — a block permutation must never gain or lose signal.
    """
    size = 30
    nucleus_mask = np.ones((size, size), dtype=bool)
    rows = np.arange(size).reshape(-1, 1)
    cols = np.arange(size).reshape(1, -1)
    base_pattern = 50 + 40 * np.sin(rows / 4.0) * np.cos(cols / 5.0)
    # Extra GFP signal concentrated in the top half, where the partner focus sits
    # below — real spatial correspondence a coarse (>block_px) scramble should erase.
    concentration = np.where(rows < size // 2, 80.0, 0.0) * np.ones((1, size))
    rng = np.random.default_rng(0)
    gfp_intensity = base_pattern + concentration + rng.normal(0, 5, size=(size, size))
    partner_intensity = base_pattern + rng.normal(0, 5, size=(size, size))
    gfp_labels = np.ones((size, size), dtype=np.int32)  # one focus, the whole mask
    partner_labels = np.zeros((size, size), dtype=np.int32)
    partner_labels[: size // 2, :] = 1  # top half only

    result = randomization.run_costes_randomization(
        gfp_labels,
        partner_labels,
        gfp_intensity,
        partner_intensity,
        nucleus_mask,
        block_px=3,
        n_randomizations=N_RANDOMIZATIONS,
        seed=0,
    )

    assert result.pearson_r.costes_p >= 0.95, result.pearson_r
    assert result.pearson_r.significant
    # M1's null should regress toward the AREA fraction (0.5, top half of the
    # mask) once scrambling erases the top-half signal concentration.
    assert result.M1.costes_p >= 0.95, result.M1
    assert 0.45 < result.M1.null_mean < 0.55, result.M1
    # M2 is trivially 1.0 (partner_mask is a strict subset of gfp_mask by
    # construction here) both observed and under every scramble — a degenerate
    # but legitimate case, not a bug: just confirm it doesn't crash.
    assert result.M2.observed == 1.0 and result.M2.null_mean == 1.0

    scrambled = randomization._block_scramble(gfp_intensity, nucleus_mask, 3, np.random.default_rng(1))
    assert abs(np.sum(gfp_intensity[nucleus_mask]) - np.sum(scrambled[nucleus_mask])) < 1e-6

    print(
        "test_case_d_costes_block_scramble: PASS "
        f"(pearson costes_p={result.pearson_r.costes_p:.3f}, M1 costes_p={result.M1.costes_p:.3f}, "
        f"M1 null_mean={result.M1.null_mean:.3f})"
    )


def test_case_e_reject_overlap_easy_no_pixel_sharing():
    """A handful of small foci in a nucleus with plenty of room -- non-overlap
    is trivially achievable, so across many draws no two placed foci should
    ever share a pixel, and forced overlaps should never happen.
    """
    nucleus_mask = _make_nucleus_mask()  # disk r=27 in 60x60, area ~2290px
    centers = [(15, 15), (15, 45), (45, 15), (45, 45), (30, 15), (30, 45)]
    gfp_labels = _square_labels(centers, half=2)  # 4x4 = 16px each, 96px total
    gfp_intensity = np.full((SIZE, SIZE), 5.0)
    gfp_intensity[gfp_labels > 0] = 150.0

    green_objects, n_excluded = randomization.prepare_green_objects(
        gfp_labels, gfp_intensity, nucleus_mask, log_fn=None
    )
    assert n_excluded == 0
    assert len(green_objects) == len(centers)

    rng = np.random.default_rng(SEED)
    n_draws = 500
    total_forced = 0
    for _ in range(n_draws):
        coords_by_index, n_forced_this_draw = randomization.place_objects_one_draw(
            green_objects, nucleus_mask.shape, rng, reject_object_overlap=True, max_overlap_retries=50
        )
        total_forced += n_forced_this_draw
        occupied = np.zeros(nucleus_mask.shape, dtype=bool)
        for coords in coords_by_index:
            assert not occupied[coords[:, 0], coords[:, 1]].any(), (
                "two foci shared a pixel in an easy (plenty of room) draw"
            )
            occupied[coords[:, 0], coords[:, 1]] = True

    assert total_forced == 0, f"expected zero forced overlaps in the easy case, got {total_forced}"
    print(f"test_case_e_reject_overlap_easy_no_pixel_sharing: PASS (0 forced overlaps across {n_draws} draws)")


def test_case_f_reject_overlap_overcrowded_forced_and_reported():
    """Total foci area exceeds the nucleus area, so a fully non-overlapping
    arrangement is mathematically impossible (pigeonhole) -- every draw must
    report at least one forced overlap, and every focus must still be placed
    (never silently dropped from the draw).
    """
    small_size = 24
    small_mask = np.zeros((small_size, small_size), dtype=bool)
    rr, cc = disk((12, 12), 8, shape=small_mask.shape)
    small_mask[rr, cc] = True
    nucleus_area = int(small_mask.sum())

    centers = [(4, 4), (4, 12), (4, 20), (20, 4), (20, 12), (20, 20), (12, 4), (12, 20)]
    gfp_labels = np.zeros((small_size, small_size), dtype=np.int32)
    half = 3  # 6x6 = 36px per focus, before clamping to array bounds
    for i, (r, c) in enumerate(centers, start=1):
        r0, r1 = max(0, r - half), min(small_size, r + half)
        c0, c1 = max(0, c - half), min(small_size, c + half)
        gfp_labels[r0:r1, c0:c1] = i

    gfp_intensity = np.full((small_size, small_size), 5.0)
    gfp_intensity[gfp_labels > 0] = 150.0

    green_objects, n_excluded = randomization.prepare_green_objects(
        gfp_labels, gfp_intensity, small_mask, log_fn=None
    )
    assert n_excluded == 0, "every 6x6 square should fit somewhere in a radius-10 disk on its own"
    n_objects = len(green_objects)
    total_included_area = sum(len(obj.local_coords) for obj in green_objects)
    assert total_included_area > nucleus_area, (
        f"test fixture must genuinely overcrowd the nucleus: {total_included_area}px of foci "
        f"vs {nucleus_area}px of nucleus"
    )

    rng = np.random.default_rng(SEED)
    n_draws = 200
    n_draws_with_forced = 0
    total_forced_events = 0
    for _ in range(n_draws):
        coords_by_index, n_forced_this_draw = randomization.place_objects_one_draw(
            green_objects, small_mask.shape, rng, reject_object_overlap=True, max_overlap_retries=50
        )
        assert len(coords_by_index) == n_objects and all(c is not None for c in coords_by_index), (
            "a focus was dropped from the draw instead of forced"
        )
        total_forced_events += n_forced_this_draw
        if n_forced_this_draw > 0:
            n_draws_with_forced += 1

    assert n_draws_with_forced == n_draws, (
        f"total foci area ({total_included_area}px) exceeds nucleus area ({nucleus_area}px), so every "
        f"draw must need >=1 forced overlap by pigeonhole, but only {n_draws_with_forced}/{n_draws} did"
    )
    assert total_forced_events > 0
    print(
        "test_case_f_reject_overlap_overcrowded_forced_and_reported: PASS "
        f"({n_draws_with_forced}/{n_draws} draws forced, {total_forced_events} total forced events, "
        f"nucleus_area={nucleus_area}px, total_foci_area={total_included_area}px)"
    )


def test_case_g_every_placed_pixel_stays_inside_nucleus_mask_across_many_draws():
    """End-to-end confinement self-check, requested explicitly after a bug
    report claimed randomized foci were rendering outside the nucleus in the
    viewer (real-data audit: 0/3.1M placement pixels violated the true mask
    across every filmstrip in a full run — the report's root cause turned out
    to be a rendering-only outline-tracing gap, see
    step3_randomization.py::_polygon_from_mask and
    tests/test_filmstrip_outline.py). `test_case_c` already exhaustively
    checks `_valid_origins`' candidate set against a brute-force reference;
    this instead drives `place_objects_one_draw` (the actual per-draw sampler
    `run_object_mode_draws` uses, including the reject_object_overlap
    fast/exhaustive-fallback paths) for many draws on an irregular, multi-
    object nucleus and asserts every placed PIXEL — not just a centroid — of
    every focus, in every draw, lands on a True nucleus_mask pixel. A future
    change to the sampling logic that let a placement slip outside the mask
    would fail this test immediately.
    """
    size = 40
    nucleus_mask = np.zeros((size, size), dtype=bool)
    rr, cc = disk((20, 20), 17, shape=nucleus_mask.shape)
    nucleus_mask[rr, cc] = True
    # Carve two notches so the mask is genuinely non-convex — the shape most
    # likely to expose a confinement bug, since a convex mask can't produce
    # the "translated centroid lands in a concavity" edge case at all.
    nucleus_mask[2:10, 15:25] = False
    nucleus_mask[30:38, 5:15] = False

    gfp_labels = np.zeros((size, size), dtype=np.int32)
    shapes = [
        np.ones((2, 2), dtype=bool),
        np.array([[True, True, True]]),
        np.array([[True, True], [True, False]]),  # L-tromino
        np.ones((1, 1), dtype=bool),
    ]
    next_id = 1
    for i, shp in enumerate(shapes):
        oh, ow = shp.shape
        r0, c0 = 3 + i, 3 + 2 * i
        gfp_labels[r0 : r0 + oh, c0 : c0 + ow][shp] = next_id
        next_id += 1
    gfp_intensity = np.full((size, size), 5.0)
    gfp_intensity[gfp_labels > 0] = 150.0

    green_objects, n_excluded = randomization.prepare_green_objects(
        gfp_labels, gfp_intensity, nucleus_mask, log_fn=None
    )
    assert n_excluded == 0
    assert len(green_objects) == len(shapes)

    rng = np.random.default_rng(SEED)
    n_draws = 500
    n_pixels_checked = 0
    for _ in range(n_draws):
        for reject_overlap in (False, True):
            coords_by_index, _ = randomization.place_objects_one_draw(
                green_objects, nucleus_mask.shape, rng, reject_object_overlap=reject_overlap, max_overlap_retries=50
            )
            for coords in coords_by_index:
                assert nucleus_mask[coords[:, 0], coords[:, 1]].all(), (
                    "a placed focus's pixels landed outside the true nucleus mask — "
                    "confinement violated"
                )
                n_pixels_checked += len(coords)

    assert n_pixels_checked > 0
    print(
        "test_case_g_every_placed_pixel_stays_inside_nucleus_mask_across_many_draws: PASS "
        f"({n_draws * 2} draws x {len(green_objects)} foci, {n_pixels_checked} placed pixels checked, 0 violations)"
    )


if __name__ == "__main__":
    test_case_a_gfp_on_red_is_highly_enriched()
    test_case_b_gfp_away_from_red_is_not_significant()
    test_case_c_object_mode_placement_geometry()
    test_case_d_costes_block_scramble()
    test_case_e_reject_overlap_easy_no_pixel_sharing()
    test_case_f_reject_overlap_overcrowded_forced_and_reported()
    test_case_g_every_placed_pixel_stays_inside_nucleus_mask_across_many_draws()
    print("\nAll randomization synthetic validation tests passed.")
