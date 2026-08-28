"""Colocalization between detected GFP and red-channel-partner (MED1/RNAPOLII/PLA)
foci — used by Step 3 (step3_colocalization.py).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Colocalization is computed only between the two foci label images for one nucleus —
never across whole channels. Two independent definitions, both directions:

A. Object-based overlap (object_based_overlap): for each focus, what fraction of its
   own area is covered by ANY focus in the other channel; counts as "colocalized" if
   that fraction clears `overlap_fraction_threshold`.
B. Masked-pixel Manders M1/M2, Manders' Overlap Coefficient (MOC), and Pearson's r
   (masked_pixel_manders_pearson): restricted to the union of both channels' foci
   pixels within the nucleus — background and non-foci nucleoplasm are excluded
   entirely.

See pipeline/randomization.py for the Monte Carlo randomization null test built on
top of these observed values (object overlap and MOC are the two metrics that feed
that null; M1/M2/Pearson are reported as observed values only).

Exact formulas are in each function's docstring and in README.md's "Step 4 —
Colocalization" section (kept in sync). See tests/test_colocalization_geometry.py
for a worked synthetic example.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from scipy import stats as sp_stats
from skimage import measure


@dataclass
class ObjectOverlapResult:
    n_gfp_foci: int
    n_partner_foci: int
    n_gfp_overlapping: int
    n_partner_overlapping: int
    fraction_gfp_overlapping: float  # NaN if n_gfp_foci == 0
    fraction_partner_overlapping: float  # NaN if n_partner_foci == 0
    total_overlap_area_px: int
    total_gfp_area_px: int
    total_partner_area_px: int
    area_overlap_fraction_of_gfp: float  # NaN if total_gfp_area_px == 0
    area_overlap_fraction_of_partner: float  # NaN if total_partner_area_px == 0


def object_based_overlap(
    gfp_labels: np.ndarray, partner_labels: np.ndarray, overlap_fraction_threshold: float
) -> ObjectOverlapResult:
    """Object-based colocalization between two aligned label images (same shape).
    `partner_labels` is the assay's red-channel partner (MED1/RNAPOLII/PLA).

    For a GFP focus g: overlap_frac(g) = |mask(g) ∩ union(all partner foci)| /
    |mask(g)|. g counts as colocalized if overlap_frac(g) >=
    overlap_fraction_threshold. Symmetric definition for a partner focus p against
    the union of all GFP foci. Using the union of the *other* channel's foci (not a
    best-single-partner match) means a focus that is jointly covered by two smaller
    foci on the other side is still counted correctly.

    total_overlap_area_px is the pixel-level intersection of the two full foci masks
    (union(GFP) ∩ union(partner)), not a sum over individual pairs — this avoids
    double-counting area where multiple foci overlap the same region on the other side.
    """
    n_gfp = int(gfp_labels.max())
    n_partner = int(partner_labels.max())
    gfp_mask_union = gfp_labels > 0
    partner_mask_union = partner_labels > 0

    n_gfp_overlapping = 0
    for region in measure.regionprops(gfp_labels):
        shared_area = int(((gfp_labels == region.label) & partner_mask_union).sum())
        if region.area > 0 and (shared_area / region.area) >= overlap_fraction_threshold:
            n_gfp_overlapping += 1

    n_partner_overlapping = 0
    for region in measure.regionprops(partner_labels):
        shared_area = int(((partner_labels == region.label) & gfp_mask_union).sum())
        if region.area > 0 and (shared_area / region.area) >= overlap_fraction_threshold:
            n_partner_overlapping += 1

    total_overlap_area_px = int((gfp_mask_union & partner_mask_union).sum())
    total_gfp_area_px = int(gfp_mask_union.sum())
    total_partner_area_px = int(partner_mask_union.sum())

    return ObjectOverlapResult(
        n_gfp_foci=n_gfp,
        n_partner_foci=n_partner,
        n_gfp_overlapping=n_gfp_overlapping,
        n_partner_overlapping=n_partner_overlapping,
        fraction_gfp_overlapping=(n_gfp_overlapping / n_gfp) if n_gfp else float("nan"),
        fraction_partner_overlapping=(n_partner_overlapping / n_partner) if n_partner else float("nan"),
        total_overlap_area_px=total_overlap_area_px,
        total_gfp_area_px=total_gfp_area_px,
        total_partner_area_px=total_partner_area_px,
        area_overlap_fraction_of_gfp=(
            total_overlap_area_px / total_gfp_area_px if total_gfp_area_px else float("nan")
        ),
        area_overlap_fraction_of_partner=(
            total_overlap_area_px / total_partner_area_px if total_partner_area_px else float("nan")
        ),
    )


@dataclass
class MaskedPixelResult:
    n_mask_union_px: int
    M1: float  # NaN if the GFP-foci pixel set is empty or has zero total intensity
    M2: float  # NaN if the partner-foci pixel set is empty or has zero total intensity
    pearson_r: float  # NaN if <2 mask pixels or either channel has zero variance there
    moc: float  # Manders' Overlap Coefficient — NaN if either channel's mask-union sum-of-squares is zero


def masked_pixel_manders_pearson(
    gfp_labels: np.ndarray,
    partner_labels: np.ndarray,
    gfp_intensity: np.ndarray,
    partner_intensity: np.ndarray,
) -> MaskedPixelResult:
    """Manders M1/M2, Pearson's r, and the Manders' Overlap Coefficient (MOC),
    restricted to the union of both channels' foci masks — background and
    non-foci nucleoplasm are excluded entirely. `partner_labels`/`partner_intensity`
    are the assay's red-channel partner (MED1/RNAPOLII/PLA).

    M1 = sum(GFP intensity at pixels in [GFP foci AND partner foci])
         / sum(GFP intensity at pixels in [GFP foci])
       — the fraction of total GFP signal within GFP foci that sits at a location
         also called a partner focus.
    M2 = symmetric, partner-referenced.
    pearson_r = Pearson correlation of (GFP intensity, partner intensity) evaluated
         over every pixel in union(GFP foci, partner foci) — i.e. every pixel
         belonging to a focus in EITHER channel, whether or not the other channel
         also calls it one.
    moc (Manders' Overlap Coefficient) = sum(Gi * Ri) / sqrt(sum(Gi^2) * sum(Ri^2)),
         evaluated over the same mask-union pixel population as pearson_r. Unlike
         pearson_r this has no mean subtraction, so it is a distinct quantity — this
         is the "R = Overlap Coefficient" cellSens itself reports, not a synonym for
         Pearson's r or for M1/M2.
    """
    gfp_mask = gfp_labels > 0
    partner_mask = partner_labels > 0
    mask_union = gfp_mask | partner_mask

    gfp_in_gfp_foci_sum = float(gfp_intensity[gfp_mask].sum())
    m1 = (
        float(gfp_intensity[gfp_mask & partner_mask].sum() / gfp_in_gfp_foci_sum)
        if gfp_in_gfp_foci_sum > 0
        else float("nan")
    )

    partner_in_partner_foci_sum = float(partner_intensity[partner_mask].sum())
    m2 = (
        float(partner_intensity[partner_mask & gfp_mask].sum() / partner_in_partner_foci_sum)
        if partner_in_partner_foci_sum > 0
        else float("nan")
    )

    n_mask_union_px = int(mask_union.sum())
    pearson_r = float("nan")
    moc = float("nan")
    if n_mask_union_px >= 1:
        gfp_vals = gfp_intensity[mask_union].astype(np.float64)
        partner_vals = partner_intensity[mask_union].astype(np.float64)
        moc_denom = np.sqrt(np.sum(gfp_vals**2) * np.sum(partner_vals**2))
        if moc_denom > 0:
            moc = float(np.sum(gfp_vals * partner_vals) / moc_denom)
        if n_mask_union_px >= 2 and gfp_vals.std() > 0 and partner_vals.std() > 0:
            pearson_r = float(sp_stats.pearsonr(gfp_vals, partner_vals)[0])

    return MaskedPixelResult(n_mask_union_px=n_mask_union_px, M1=m1, M2=m2, pearson_r=pearson_r, moc=moc)
