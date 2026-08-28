"""Monte Carlo randomization null test for GFP/red-channel-partner colocalization.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Raw overlap (M1/M2/object overlap) does not say whether the observed overlap
exceeds what chance alone would produce, especially when one channel's foci vastly
outnumber the other's. This module builds a per-nucleus null distribution of
"chance" colocalization by repeatedly re-randomizing the GFP foci's positions
within that nucleus while the red-channel-partner foci are held fixed, then
compares the true (observed) value against that distribution: a z-score, an
empirical p-value, and an enrichment ratio.

Two fixed, non-negotiable constraints (both modes):
  1. Red-channel-partner foci are NEVER moved — they are the fixed reference.
  2. GFP foci keep their observed size/shape (object mode) or count (centroid
     mode); randomization changes only WHERE they sit within the nucleus mask.

Two placement modes:
  object   (default) — each GFP focus is translated as a rigid whole (same pixel
           footprint, same shape/area) to a new position fully inside the nucleus
           mask. Recommended for finite-size condensates whose area varies (see
           randomization-foci-colocalization.pdf, "For AR condensates"), since a
           point/centroid model would discard that size information.
  centroid — faster, treats each GFP focus as a single point resampled from the
           nucleus mask's pixels (scipy.spatial.cKDTree-based, following the PDF's
           own worked example almost verbatim). Has no notion of a focus's shape
           or intensity, so it drives only the centroid_overlap and NN null tests,
           not object_overlap or MOC.

Efficiency (object mode): for a given (GFP focus, nucleus) pair, the set of fully-
valid placements — origins where translating that focus's own footprint keeps
every one of its pixels inside the nucleus mask — does not depend on the
randomization draw, only on the two fixed shapes. It is computed ONCE per focus
via FFT cross-correlation (_valid_origins), and every one of the N draws then
samples uniformly from that precomputed set — so cost scales with N only in the
(cheap) per-draw metric bookkeeping, not in re-solving the placement geometry.

One randomization pass, three metrics: each draw's random GFP placement is scored
for object overlap, the Manders' Overlap Coefficient (MOC, carrying each moved
focus's own raw-TIFF intensity to its new location), and the red-to-green
nearest-neighbour readout — all from the SAME set of N draws, rather than three
independent (3x slower) randomization loops.

Directionality: for a metric where a LARGER value means MORE colocalization
(object overlap, MOC, centroid overlap, NN-within-threshold fraction), the
empirical p-value counts null draws >= observed, and enrichment = observed /
null_mean. For the red->green NN MEAN DISTANCE, where a SMALLER value means more
colocalization, this flips: p counts null draws <= observed, and enrichment =
null_mean / observed (so > 1 still reads as "more colocalized than chance" in
both cases). See NullStats / _null_stats.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import spatial
from scipy.signal import fftconvolve
from skimage import measure

from pipeline import colocalization


@dataclass
class NullStats:
    """One null-tested quantity: the observed value, its chance (null)
    distribution's mean/SD, and the derived z-score / empirical p-value /
    enrichment ratio. See module docstring for the two directionality
    conventions this can be built with.
    """

    observed: float
    null_mean: float
    null_sd: float
    z_score: float
    p_value: float
    enrichment: float
    n_randomizations: int


def _null_stats(observed: float, null_values: np.ndarray, higher_is_more_colocalized: bool) -> NullStats:
    n = len(null_values)
    valid = null_values[~np.isnan(null_values)]
    n_valid = len(valid)
    if n_valid == 0 or (isinstance(observed, float) and np.isnan(observed)):
        return NullStats(
            observed=float(observed),
            null_mean=float("nan"),
            null_sd=float("nan"),
            z_score=float("nan"),
            p_value=float("nan"),
            enrichment=float("nan"),
            n_randomizations=n,
        )

    null_mean = float(valid.mean())
    null_sd = float(valid.std(ddof=1)) if n_valid > 1 else float("nan")
    z_score = (observed - null_mean) / null_sd if null_sd and not np.isnan(null_sd) else float("nan")

    if higher_is_more_colocalized:
        p_value = (int(np.sum(valid >= observed)) + 1) / (n_valid + 1)
        enrichment = observed / null_mean if null_mean != 0 else float("nan")
    else:
        p_value = (int(np.sum(valid <= observed)) + 1) / (n_valid + 1)
        enrichment = null_mean / observed if observed != 0 else float("nan")

    return NullStats(
        observed=float(observed),
        null_mean=null_mean,
        null_sd=null_sd,
        z_score=float(z_score),
        p_value=float(p_value),
        enrichment=float(enrichment),
        n_randomizations=n,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Object mode — rigid-translation placement geometry
# ─────────────────────────────────────────────────────────────────────────────


def _valid_origins(object_mask: np.ndarray, nucleus_mask: np.ndarray) -> np.ndarray:
    """(row0, col0) origins where translating `object_mask` (its own local (0,0)
    landing at that position, in `nucleus_mask`'s coordinate frame) keeps every
    one of its foreground pixels inside `nucleus_mask`. Solved once via FFT
    cross-correlation rather than per-draw rejection sampling: at a candidate
    origin (i, j), sum_{u,v} nucleus_mask[i+u, j+v] * object_mask[u, v] equals
    object_mask's own pixel count exactly when every foreground pixel of the
    (translated) object lands on a foreground nucleus-mask pixel. Returns an
    empty array if the object cannot fit anywhere (e.g. larger than the nucleus
    along some axis) — the caller excludes that focus from randomization.
    """
    oh, ow = object_mask.shape
    nh, nw = nucleus_mask.shape
    obj_area = int(object_mask.sum())
    if oh > nh or ow > nw or obj_area == 0:
        return np.empty((0, 2), dtype=np.int64)

    overlap_count = fftconvolve(
        nucleus_mask.astype(np.float64), object_mask[::-1, ::-1].astype(np.float64), mode="valid"
    )
    overlap_count = np.rint(overlap_count).astype(np.int64)
    return np.argwhere(overlap_count == obj_area)


@dataclass
class GreenObject:
    label: int
    local_coords: np.ndarray  # (n_px, 2) int, foreground pixel offsets from the object's own bbox origin
    intensity_values: np.ndarray  # raw GFP intensity at those pixels (float64), carried along on every move
    valid_origins: np.ndarray  # (n_valid, 2) int — candidate new origins, precomputed once


def prepare_green_objects(
    gfp_labels: np.ndarray, gfp_intensity: np.ndarray, nucleus_mask: np.ndarray, log_fn=None
) -> tuple[list[GreenObject], int]:
    """One GreenObject per labeled GFP focus, each with its own precomputed valid-
    placement set. A focus with no valid placement anywhere in the nucleus mask
    (larger than the nucleus along some axis) is excluded and logged; returns
    (objects, n_excluded).
    """
    objects: list[GreenObject] = []
    n_excluded = 0
    for region in measure.regionprops(gfp_labels):
        object_mask = region.image
        y0, x0 = region.bbox[0], region.bbox[1]
        valid_origins = _valid_origins(object_mask, nucleus_mask)
        if len(valid_origins) == 0:
            n_excluded += 1
            if log_fn is not None:
                log_fn(
                    f"  GFP focus {region.label}: no valid in-mask placement "
                    f"(area={region.area}px) — excluded from randomization"
                )
            continue
        local_coords = np.argwhere(object_mask)
        crop = gfp_intensity[y0 : y0 + object_mask.shape[0], x0 : x0 + object_mask.shape[1]]
        intensity_values = crop[object_mask].astype(np.float64)
        objects.append(
            GreenObject(
                label=int(region.label),
                local_coords=local_coords,
                intensity_values=intensity_values,
                valid_origins=valid_origins,
            )
        )
    return objects, n_excluded


@dataclass
class FilmstripFrame:
    """One sampled draw's green-focus positions + per-focus overlap flags,
    captured from the SAME per-draw loop that computes the null distribution
    (run_object_mode_draws) — so a frame's positions and its own
    object_overlap value are guaranteed to correspond exactly to each other
    and to the matching entry in the full null array. Powers the viewer's
    randomization animation; not used by the stats themselves.
    """

    draw_index: int
    object_overlap: float
    centroids: np.ndarray  # (n_objects, 2) float — row/col pixel coords, same object order as green_labels
    overlapped: np.ndarray  # (n_objects,) bool — this object's own overlap-with-partner flag, this draw


@dataclass
class RandomizationDraws:
    object_overlap: np.ndarray  # (N,) fraction of GFP foci colocalized with red, per draw — object mode only
    moc: np.ndarray  # (N,) Manders' Overlap Coefficient, per draw — object mode only
    centroid_overlap: (
        np.ndarray
    )  # (N,) fraction of red foci within distance_threshold of nearest green — centroid mode only
    nn_mean_px: np.ndarray  # (N,) mean red->green nearest-neighbour distance, pixels
    nn_within_frac: np.ndarray  # (N,) fraction of red foci within nn_threshold of nearest green
    n_forced_overlaps: int  # object mode + reject_object_overlap only: total forced-overlap EVENTS across all draws (a draw with 3 foci that couldn't be placed free counts 3)
    n_draws_with_forced_overlap: int  # object mode + reject_object_overlap only: number of DRAWS (out of n_randomizations) that had >=1 forced overlap
    m1: np.ndarray  # (N,) Manders' M1 (moved-GFP-referenced), per draw — object mode only; NaN-filled in centroid mode
    m2: np.ndarray  # (N,) Manders' M2 (red-referenced against moved GFP), per draw — object mode only; NaN-filled in centroid mode
    filmstrip_frames: list[FilmstripFrame] | None = None  # object mode + frame_stride only — sampled draws, for the viewer's animation
    green_labels: list[int] | None = None  # object mode + frame_stride only — GreenObject.label in the index order every frame's centroids/overlapped use


def _free_origins(obj: "GreenObject", occupied: np.ndarray) -> np.ndarray:
    """Every one of `obj`'s precomputed valid_origins whose candidate placement
    doesn't touch any currently-occupied pixel — an exhaustive (not sampled)
    check, used as the fallback once a few random guesses fail to find a free
    spot by chance (see run_object_mode_draws).
    """
    ys = obj.valid_origins[:, 0:1] + obj.local_coords[None, :, 0]  # (n_valid, n_pixels)
    xs = obj.valid_origins[:, 1:2] + obj.local_coords[None, :, 1]  # (n_valid, n_pixels)
    occ_at_each = occupied[ys, xs]  # (n_valid, n_pixels)
    free_mask = ~occ_at_each.any(axis=1)
    return obj.valid_origins[free_mask]


def place_objects_one_draw(
    green_objects: list[GreenObject],
    nucleus_shape: tuple[int, int],
    rng: np.random.Generator,
    reject_object_overlap: bool = False,
    max_overlap_retries: int = 50,
) -> tuple[list[np.ndarray], int]:
    """Places every green object once (one randomization draw), in a random
    per-object order so no object index is favored. Returns
    (coords_by_object_index, n_forced_overlaps_this_draw) —
    coords_by_object_index[i] is the (n_pixels, 2) placed-pixel array for
    green_objects[i]; n_forced_overlaps_this_draw is how many of those objects
    could not be placed without overlapping an already-placed one.

    `reject_object_overlap=True` forbids a placement from overlapping any
    already-placed object in this same draw: first tries up to
    `max_overlap_retries` random valid origins (cheap — most placements are
    free when the nucleus isn't crowded), then falls back to an exhaustive
    scan of every remaining valid origin for one that's actually free
    (`_free_origins`) — guaranteeing a legal spot is found whenever one
    exists, rather than the fast path's retry limit occasionally missing a
    rare free spot by chance. An object is placed on top of another (counted
    in n_forced_overlaps_this_draw, never dropped) only when the exhaustive
    scan finds nothing free — a genuine "too crowded to fit everyone without
    overlap" case.

    Split out from run_object_mode_draws so placement correctness (no two
    objects sharing a pixel, forced overlaps only when genuinely unavoidable)
    can be exercised directly in tests, independent of the downstream object
    overlap/MOC/NN scoring.
    """
    n_objects = len(green_objects)
    occupied = np.zeros(nucleus_shape, dtype=bool) if reject_object_overlap else None
    coords_by_index: list[np.ndarray | None] = [None] * n_objects
    n_forced_overlaps_this_draw = 0

    order = rng.permutation(n_objects) if reject_object_overlap else np.arange(n_objects)
    for oi in order:
        obj = green_objects[oi]
        coords = None
        if reject_object_overlap:
            for _attempt in range(max_overlap_retries):
                origin = obj.valid_origins[rng.integers(len(obj.valid_origins))]
                candidate = obj.local_coords + origin
                if not occupied[candidate[:, 0], candidate[:, 1]].any():
                    coords = candidate
                    break
            if coords is None:
                free = _free_origins(obj, occupied)
                if len(free):
                    origin = free[rng.integers(len(free))]
                    coords = obj.local_coords + origin
                else:
                    origin = obj.valid_origins[rng.integers(len(obj.valid_origins))]
                    coords = obj.local_coords + origin
                    n_forced_overlaps_this_draw += 1
            occupied[coords[:, 0], coords[:, 1]] = True
        else:
            origin = obj.valid_origins[rng.integers(len(obj.valid_origins))]
            coords = obj.local_coords + origin
        coords_by_index[oi] = coords

    return coords_by_index, n_forced_overlaps_this_draw


def run_object_mode_draws(
    green_objects: list[GreenObject],
    nucleus_shape: tuple[int, int],
    partner_mask_union: np.ndarray,
    partner_intensity: np.ndarray,
    red_centroids_px: np.ndarray,
    n_randomizations: int,
    rng: np.random.Generator,
    overlap_fraction_threshold: float,
    nn_threshold_px: float,
    reject_object_overlap: bool = False,
    max_overlap_retries: int = 50,
    frame_stride: int | None = None,
) -> RandomizationDraws:
    """N draws of "translate every GFP focus to an independent random valid
    position, red fixed" — scoring object overlap, MOC, and the red->green NN
    readout from each draw. `reject_object_overlap` additionally forbids a
    placement from overlapping an already-placed focus within the same draw:
    AR/MED1 condensates don't stack on the same spot, so the null should
    reflect that (on by default — see config.yaml's randomization block).
    See place_objects_one_draw for the placement algorithm itself.

    `frame_stride`, when given, additionally captures every `frame_stride`-th
    draw's green-object centroids and per-object overlap flags as a
    FilmstripFrame (see that dataclass) — for the viewer's randomization
    animation. This adds a small amount of bookkeeping to draws that are
    already being scored, not a second pass: a captured frame's
    `object_overlap` is read directly from the value this same iteration just
    computed, so a frame's positions and its metric are guaranteed to
    correspond exactly. `None` (the default) skips this entirely — zero
    overhead, unchanged output, for every caller that doesn't need it.

    Also scores Manders' M1/M2 on the same moved-GFP arrangement (`g_prime`/
    `green_covered` against the fixed `partner_mask_union`/`partner_intensity`),
    using the exact same mask-referenced ratios as
    `colocalization.masked_pixel_manders_pearson` — M1 against the moved-GFP
    mask, M2 against the (fixed) red mask.
    """
    n_objects = len(green_objects)
    object_overlap = np.full(n_randomizations, np.nan)
    moc = np.full(n_randomizations, np.nan)
    m1 = np.full(n_randomizations, np.nan)
    m2 = np.full(n_randomizations, np.nan)
    nn_mean_px = np.full(n_randomizations, np.nan)
    nn_within_frac = np.full(n_randomizations, np.nan)
    n_forced_overlaps = 0
    n_draws_with_forced_overlap = 0
    filmstrip_frames: list[FilmstripFrame] | None = [] if frame_stride else None

    if n_objects == 0:
        return RandomizationDraws(
            object_overlap,
            moc,
            np.full(n_randomizations, np.nan),
            nn_mean_px,
            nn_within_frac,
            0,
            0,
            m1,
            m2,
        )

    has_red = len(red_centroids_px) > 0
    # Fixed (red never moves), so this denominator is the same for every draw —
    # computed once rather than re-summed n_randomizations times.
    partner_in_partner_mask_sum = float(partner_intensity[partner_mask_union].sum())
    for k in range(n_randomizations):
        green_covered = np.zeros(nucleus_shape, dtype=bool)
        g_prime = np.zeros(nucleus_shape, dtype=np.float64)
        centroids = np.empty((n_objects, 2), dtype=np.float64)
        overlapped = np.zeros(n_objects, dtype=bool)
        n_coloc = 0

        coords_by_index, n_forced_this_draw = place_objects_one_draw(
            green_objects, nucleus_shape, rng, reject_object_overlap, max_overlap_retries
        )
        n_forced_overlaps += n_forced_this_draw
        if n_forced_this_draw > 0:
            n_draws_with_forced_overlap += 1
        for oi, coords in enumerate(coords_by_index):
            own_area = len(coords)
            shared_area = int(partner_mask_union[coords[:, 0], coords[:, 1]].sum())
            if own_area > 0 and (shared_area / own_area) >= overlap_fraction_threshold:
                n_coloc += 1
                overlapped[oi] = True
            g_prime[coords[:, 0], coords[:, 1]] = green_objects[oi].intensity_values
            green_covered[coords[:, 0], coords[:, 1]] = True
            centroids[oi] = coords.mean(axis=0)

        object_overlap[k] = n_coloc / n_objects

        domain_mask = green_covered | partner_mask_union
        g_vals = g_prime[domain_mask]
        r_vals = partner_intensity[domain_mask].astype(np.float64)
        moc_denom = np.sqrt(np.sum(g_vals**2) * np.sum(r_vals**2))
        moc[k] = float(np.sum(g_vals * r_vals) / moc_denom) if moc_denom > 0 else float("nan")

        gfp_in_moved_mask_sum = float(g_prime[green_covered].sum())
        m1[k] = (
            float(g_prime[green_covered & partner_mask_union].sum() / gfp_in_moved_mask_sum)
            if gfp_in_moved_mask_sum > 0
            else float("nan")
        )
        m2[k] = (
            float(partner_intensity[partner_mask_union & green_covered].sum() / partner_in_partner_mask_sum)
            if partner_in_partner_mask_sum > 0
            else float("nan")
        )

        if has_red:
            diff = centroids[:, None, :] - red_centroids_px[None, :, :]
            dist_to_nearest_green = np.sqrt((diff**2).sum(axis=2)).min(axis=0)
            nn_mean_px[k] = float(dist_to_nearest_green.mean())
            nn_within_frac[k] = float(np.mean(dist_to_nearest_green < nn_threshold_px))

        if frame_stride and k % frame_stride == 0:
            filmstrip_frames.append(
                FilmstripFrame(
                    draw_index=k,
                    object_overlap=float(object_overlap[k]),
                    centroids=centroids.copy(),
                    overlapped=overlapped.copy(),
                )
            )

    return RandomizationDraws(
        object_overlap,
        moc,
        np.full(n_randomizations, np.nan),
        nn_mean_px,
        nn_within_frac,
        n_forced_overlaps,
        n_draws_with_forced_overlap,
        m1,
        m2,
        filmstrip_frames=filmstrip_frames,
        green_labels=[o.label for o in green_objects] if frame_stride else None,
    )


# ─────────────────────────────────────────────────────────────────────────────
# Centroid mode — point resampling (faster, no shape/intensity carried)
# ─────────────────────────────────────────────────────────────────────────────


def run_centroid_mode_draws(
    n_green: int,
    nucleus_mask: np.ndarray,
    red_centroids_px: np.ndarray,
    n_randomizations: int,
    rng: np.random.Generator,
    distance_threshold_px: float,
    nn_threshold_px: float,
    log_fn=None,
) -> RandomizationDraws:
    """N draws of "resample `n_green` random pixels from the nucleus mask as
    point foci, red fixed" (randomization-foci-colocalization.pdf's own worked
    example). No focus shape or intensity exists in this model, so only
    centroid_overlap (distance_threshold-based, matching the PDF exactly) and
    the NN readout (nn_threshold-based) are produced — object_overlap, moc,
    and M1/M2 are not meaningful here (no shape/intensity is carried by a
    resampled point) and are left all-NaN.
    """
    centroid_overlap = np.full(n_randomizations, np.nan)
    nn_mean_px = np.full(n_randomizations, np.nan)
    nn_within_frac = np.full(n_randomizations, np.nan)

    if n_green == 0 or len(red_centroids_px) == 0:
        return RandomizationDraws(
            np.full(n_randomizations, np.nan),
            np.full(n_randomizations, np.nan),
            centroid_overlap,
            nn_mean_px,
            nn_within_frac,
            0,
            0,
            np.full(n_randomizations, np.nan),
            np.full(n_randomizations, np.nan),
        )

    valid_pixels = np.argwhere(nucleus_mask).astype(np.float64)
    n_valid = len(valid_pixels)
    n_sample = n_green
    if n_sample > n_valid:
        if log_fn is not None:
            log_fn(
                f"  centroid mode: nucleus mask has only {n_valid}px but {n_green} GFP foci — "
                f"sampling with replacement this once (unusual: nucleus smaller than its own focus count)"
            )
        n_sample = n_valid

    for k in range(n_randomizations):
        idx = rng.choice(n_valid, size=n_sample, replace=(n_sample >= n_valid))
        random_green = valid_pixels[idx]
        diff = random_green[:, None, :] - red_centroids_px[None, :, :]
        dist_to_nearest_green = np.sqrt((diff**2).sum(axis=2)).min(axis=0)
        centroid_overlap[k] = float(np.mean(dist_to_nearest_green < distance_threshold_px))
        nn_mean_px[k] = float(dist_to_nearest_green.mean())
        nn_within_frac[k] = float(np.mean(dist_to_nearest_green < nn_threshold_px))

    return RandomizationDraws(
        np.full(n_randomizations, np.nan),
        np.full(n_randomizations, np.nan),
        centroid_overlap,
        nn_mean_px,
        nn_within_frac,
        0,
        0,
        np.full(n_randomizations, np.nan),
        np.full(n_randomizations, np.nan),
    )


# ─────────────────────────────────────────────────────────────────────────────
# Descriptive (non-null) nearest-neighbour distances
# ─────────────────────────────────────────────────────────────────────────────


def _nn_mean_distance_um(query_points: np.ndarray, ref_points: np.ndarray, pixel_size_um: float) -> float:
    if len(query_points) == 0 or len(ref_points) == 0:
        return float("nan")
    tree = spatial.cKDTree(ref_points)
    dist_px, _ = tree.query(query_points)
    return float(np.mean(dist_px) * pixel_size_um)


def _nn_self_mean_distance_um(points: np.ndarray, pixel_size_um: float) -> float:
    """Mean nearest-OTHER-neighbour spacing within one point set (excludes self)."""
    if len(points) < 2:
        return float("nan")
    tree = spatial.cKDTree(points)
    dist_px, _ = tree.query(points, k=2)
    return float(np.mean(dist_px[:, 1]) * pixel_size_um)


# ─────────────────────────────────────────────────────────────────────────────
# Per-nucleus orchestration
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class NucleusRandomizationResult:
    mode: str
    n_randomizations: int
    seed: int
    n_green_foci: int
    n_partner_foci: int
    n_green_objects_excluded: int  # object mode only
    n_forced_overlaps: int  # object mode + reject_object_overlap only: total forced-overlap EVENTS across all draws
    n_draws_with_forced_overlap: int  # object mode + reject_object_overlap only: DRAWS (out of n_randomizations) with >=1 forced overlap
    M1: float
    M2: float
    moc_observed: float
    pearson_r: float
    object_overlap: NullStats | None  # object mode only
    moc: NullStats | None  # object mode only
    m1: NullStats | None  # object-translation null for Manders' M1 — object mode only (distinct from Costes' intensity-scramble M1 null in CostesNullResult)
    m2: NullStats | None  # object-translation null for Manders' M2 — object mode only
    centroid_overlap: NullStats | None  # centroid mode only
    nn_mean_um: NullStats
    nn_within_threshold_fraction: NullStats
    nn_green_to_red_mean_um: float  # descriptive only, no null
    nn_red_to_red_mean_um: float  # descriptive only, no null
    draws: RandomizationDraws  # the raw per-draw null values behind every NullStats above, for histogram plotting


def run_nucleus_randomization(
    gfp_labels: np.ndarray,
    partner_labels: np.ndarray,
    gfp_intensity: np.ndarray,
    partner_intensity: np.ndarray,
    nucleus_mask: np.ndarray,
    pixel_size_um: float,
    overlap_fraction_threshold: float,
    n_randomizations: int,
    seed: int,
    nn_threshold_um: float,
    mode: str = "object",
    distance_threshold_px: float = 3.0,
    reject_object_overlap: bool = False,
    max_overlap_retries: int = 50,
    frame_stride: int | None = None,
    log_fn=None,
) -> NucleusRandomizationResult:
    """Full randomization null test for one nucleus: observed M1/M2/MOC/Pearson
    (recomputed here via pipeline.colocalization, so this function is self-
    contained), the red->green NN descriptive/observed values, and — per `mode`
    — the object- or centroid-mode null draws and their derived NullStats.

    `frame_stride` (object mode only) additionally captures a filmstrip of
    sampled draws for the viewer's randomization animation — see
    run_object_mode_draws. `None` (the default) costs nothing extra.
    """
    if mode not in ("object", "centroid"):
        raise ValueError(f"mode must be 'object' or 'centroid', got {mode!r}")

    overlap_obs = colocalization.object_based_overlap(gfp_labels, partner_labels, overlap_fraction_threshold)
    masked_obs = colocalization.masked_pixel_manders_pearson(
        gfp_labels, partner_labels, gfp_intensity, partner_intensity
    )

    green_regions = measure.regionprops(gfp_labels)
    red_regions = measure.regionprops(partner_labels)
    green_centroids_px = np.array([r.centroid for r in green_regions]) if green_regions else np.empty((0, 2))
    red_centroids_px = np.array([r.centroid for r in red_regions]) if red_regions else np.empty((0, 2))

    nn_threshold_px = nn_threshold_um / pixel_size_um
    nn_green_to_red_mean_um = _nn_mean_distance_um(green_centroids_px, red_centroids_px, pixel_size_um)
    nn_red_to_red_mean_um = _nn_self_mean_distance_um(red_centroids_px, pixel_size_um)

    if len(green_centroids_px) and len(red_centroids_px):
        tree = spatial.cKDTree(green_centroids_px)
        dist_px_obs, _ = tree.query(red_centroids_px)
        nn_mean_um_obs = float(dist_px_obs.mean() * pixel_size_um)
        nn_within_frac_obs = float(np.mean(dist_px_obs < nn_threshold_px))
    else:
        nn_mean_um_obs = float("nan")
        nn_within_frac_obs = float("nan")

    rng = np.random.default_rng(seed)
    partner_mask_union = partner_labels > 0

    object_overlap_stats = moc_stats = centroid_overlap_stats = None
    m1_stats = m2_stats = None
    n_excluded = 0
    n_forced_overlaps = 0
    n_draws_with_forced_overlap = 0

    if mode == "object":
        green_objects, n_excluded = prepare_green_objects(gfp_labels, gfp_intensity, nucleus_mask, log_fn)
        draws = run_object_mode_draws(
            green_objects,
            nucleus_mask.shape,
            partner_mask_union,
            partner_intensity,
            red_centroids_px,
            n_randomizations,
            rng,
            overlap_fraction_threshold,
            nn_threshold_px,
            reject_object_overlap,
            max_overlap_retries,
            frame_stride,
        )
        n_forced_overlaps = draws.n_forced_overlaps
        n_draws_with_forced_overlap = draws.n_draws_with_forced_overlap
        object_overlap_stats = _null_stats(
            overlap_obs.fraction_gfp_overlapping, draws.object_overlap, higher_is_more_colocalized=True
        )
        moc_stats = _null_stats(masked_obs.moc, draws.moc, higher_is_more_colocalized=True)
        m1_stats = _null_stats(masked_obs.M1, draws.m1, higher_is_more_colocalized=True)
        m2_stats = _null_stats(masked_obs.M2, draws.m2, higher_is_more_colocalized=True)
    else:
        draws = run_centroid_mode_draws(
            len(green_centroids_px),
            nucleus_mask,
            red_centroids_px,
            n_randomizations,
            rng,
            distance_threshold_px,
            nn_threshold_px,
            log_fn,
        )
        centroid_observed = (
            float(np.mean(_pairwise_min_dist(green_centroids_px, red_centroids_px) < distance_threshold_px))
            if len(green_centroids_px) and len(red_centroids_px)
            else float("nan")
        )
        centroid_overlap_stats = _null_stats(
            centroid_observed, draws.centroid_overlap, higher_is_more_colocalized=True
        )

    nn_mean_stats = _null_stats(
        nn_mean_um_obs, draws.nn_mean_px * pixel_size_um, higher_is_more_colocalized=False
    )
    nn_within_frac_stats = _null_stats(
        nn_within_frac_obs, draws.nn_within_frac, higher_is_more_colocalized=True
    )

    return NucleusRandomizationResult(
        mode=mode,
        n_randomizations=n_randomizations,
        seed=seed,
        n_green_foci=overlap_obs.n_gfp_foci,
        n_partner_foci=overlap_obs.n_partner_foci,
        n_green_objects_excluded=n_excluded,
        n_forced_overlaps=n_forced_overlaps,
        n_draws_with_forced_overlap=n_draws_with_forced_overlap,
        M1=masked_obs.M1,
        M2=masked_obs.M2,
        moc_observed=masked_obs.moc,
        pearson_r=masked_obs.pearson_r,
        object_overlap=object_overlap_stats,
        moc=moc_stats,
        m1=m1_stats,
        m2=m2_stats,
        centroid_overlap=centroid_overlap_stats,
        nn_mean_um=nn_mean_stats,
        nn_within_threshold_fraction=nn_within_frac_stats,
        nn_green_to_red_mean_um=nn_green_to_red_mean_um,
        nn_red_to_red_mean_um=nn_red_to_red_mean_um,
        draws=draws,
    )


def _pairwise_min_dist(query_points: np.ndarray, ref_points: np.ndarray) -> np.ndarray:
    """For each ref point, the distance (px) to its nearest query point — used
    for the one-off observed centroid_overlap value (draws use the same
    computation inline for speed).
    """
    tree = spatial.cKDTree(query_points)
    dist, _ = tree.query(ref_points)
    return dist


# ─────────────────────────────────────────────────────────────────────────────
# Costes' randomization — block-scramble null for the intensity metrics
# ─────────────────────────────────────────────────────────────────────────────
#
# Complementary to the object-translation null above: that test asks "is GFP
# FOCI geometry closer to red foci than chance", scored on the fixed foci masks.
# Costes' test instead asks "is the GFP<->red INTENSITY correlation (Pearson's r,
# M1, M2) higher than chance", by leaving the foci masks exactly where they are
# and instead spatially scrambling the raw GFP intensity field in blocks roughly
# the size of the optical PSF (preserving local intensity structure, destroying
# large-scale spatial correspondence between the two channels) — the standard
# defense against "this correlation is just because GFP is everywhere" when GFP
# is much denser than the red-channel partner.
#
# Costes' own significance convention is the OPPOSITE of the empirical p-value
# used above: costes_p = fraction of scrambled draws whose PCC/M1/M2 falls BELOW
# the observed value, so a LARGE costes_p (>= 0.95, i.e. observed exceeds ~95%
# of scrambled draws) — not a small one — signals a significant excess over
# chance. Keeping this in its own CostesResult (rather than reusing NullStats)
# avoids silently mixing the two conventions.


@dataclass
class CostesResult:
    observed: float
    null_mean: float
    null_sd: float
    z_score: float
    costes_p: float  # fraction of scrambled draws BELOW observed; >= 0.95 is significant
    significant: bool
    n_randomizations: int


def _costes_stats(observed: float, null_values: np.ndarray) -> CostesResult:
    valid = null_values[~np.isnan(null_values)]
    n_valid = len(valid)
    if n_valid == 0 or np.isnan(observed):
        return CostesResult(
            observed=float(observed),
            null_mean=float("nan"),
            null_sd=float("nan"),
            z_score=float("nan"),
            costes_p=float("nan"),
            significant=False,
            n_randomizations=len(null_values),
        )
    null_mean = float(valid.mean())
    null_sd = float(valid.std(ddof=1)) if n_valid > 1 else float("nan")
    z_score = (observed - null_mean) / null_sd if null_sd and not np.isnan(null_sd) else float("nan")
    costes_p = float(np.mean(valid < observed))
    return CostesResult(
        observed=float(observed),
        null_mean=null_mean,
        null_sd=null_sd,
        z_score=float(z_score),
        costes_p=costes_p,
        significant=costes_p >= 0.95,
        n_randomizations=len(null_values),
    )


def _block_scramble(intensity: np.ndarray, nucleus_mask: np.ndarray, block_px: int, rng) -> np.ndarray:
    """Permute block_px x block_px tiles of `intensity` among each other, restricted
    to tiles that intersect the nucleus mask (tiles entirely outside it are left
    untouched — irrelevant downstream anyway, since every consumer restricts to
    the nucleus/foci masks). Each block keeps its own internal pixel arrangement
    (local PSF-scale intensity structure); only which position each block's
    content ends up at is randomized. Edge tiles are naturally smaller than
    `block_px`; blocks are grouped by their exact shape and permuted only within
    their own shape group, so a swap never has to reshape a block's content.
    """
    h, w = intensity.shape
    scrambled = intensity.copy()

    by_shape: dict[tuple[int, int], list[tuple[int, int, int, int]]] = {}
    for r0 in range(0, h, block_px):
        r1 = min(r0 + block_px, h)
        for c0 in range(0, w, block_px):
            c1 = min(c0 + block_px, w)
            if nucleus_mask[r0:r1, c0:c1].any():
                by_shape.setdefault((r1 - r0, c1 - c0), []).append((r0, r1, c0, c1))

    for positions in by_shape.values():
        contents = [intensity[r0:r1, c0:c1].copy() for (r0, r1, c0, c1) in positions]
        order = rng.permutation(len(positions))
        for dst_idx, src_idx in enumerate(order):
            r0, r1, c0, c1 = positions[dst_idx]
            scrambled[r0:r1, c0:c1] = contents[src_idx]
    return scrambled


@dataclass
class CostesNullResult:
    block_px: int
    n_randomizations: int
    pearson_r: CostesResult
    M1: CostesResult
    # M2 is included for completeness/transparency but is NOT a meaningful
    # Costes readout here: this pipeline's M2 = sum(partner intensity in
    # partner-foci-AND-gfp-foci) / sum(partner intensity in partner-foci) uses
    # only partner_intensity values at mask positions that never move — GFP's
    # own intensity values don't appear in the formula at all — so scrambling
    # ONLY the GFP intensity field leaves M2 mathematically invariant (its
    # null_sd will sit at floating-point noise, not a real distribution).
    # Pearson's r and M1 are the meaningful Costes-tested quantities.
    M2: CostesResult


def run_costes_randomization(
    gfp_labels: np.ndarray,
    partner_labels: np.ndarray,
    gfp_intensity: np.ndarray,
    partner_intensity: np.ndarray,
    nucleus_mask: np.ndarray,
    block_px: int,
    n_randomizations: int,
    seed: int,
) -> CostesNullResult:
    """Costes' block-scramble null test for Pearson's r and M1 (M2 also
    reported, see CostesNullResult.M2) — the SAME masked-pixel domain and
    formulas as pipeline.colocalization.masked_pixel_manders_pearson (foci
    masks never move), just fed a block-scrambled GFP intensity field on each
    of `n_randomizations` draws instead of the real one.
    """
    observed = colocalization.masked_pixel_manders_pearson(
        gfp_labels, partner_labels, gfp_intensity, partner_intensity
    )

    rng = np.random.default_rng(seed)
    pearson_null = np.full(n_randomizations, np.nan)
    m1_null = np.full(n_randomizations, np.nan)
    m2_null = np.full(n_randomizations, np.nan)
    for k in range(n_randomizations):
        scrambled_gfp = _block_scramble(gfp_intensity, nucleus_mask, block_px, rng)
        draw = colocalization.masked_pixel_manders_pearson(
            gfp_labels, partner_labels, scrambled_gfp, partner_intensity
        )
        pearson_null[k] = draw.pearson_r
        m1_null[k] = draw.M1
        m2_null[k] = draw.M2

    return CostesNullResult(
        block_px=block_px,
        n_randomizations=n_randomizations,
        pearson_r=_costes_stats(observed.pearson_r, pearson_null),
        M1=_costes_stats(observed.M1, m1_null),
        M2=_costes_stats(observed.M2, m2_null),
    )
