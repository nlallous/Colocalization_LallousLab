"""Van Steensel cross-correlation function (CCF) — a chromatic/registration
sanity check, not a colocalization statistic.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Shifts the GFP channel relative to the fixed red-channel-partner channel across a
range of x-pixel offsets and computes Pearson's r at each shift, over the raw-TIFF
intensities within the nucleus mask. Used once per assay during method validation
(not on every nucleus/every run) to check that the true colocalization peak sits at
zero shift:
  - a peak at zero shift, falling off roughly symmetrically on either side,
    supports genuine spatial colocalization rather than an instrument artifact;
  - a peak offset from zero suggests a chromatic/registration shift between the
    GFP and red-channel-partner channels (e.g. EGFP vs AF561) rather than true
    colocalization;
  - a dip (rather than a peak) at zero suggests spatial exclusion.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import stats as sp_stats

from pipeline import viz


@dataclass
class CCFResult:
    shifts_px: np.ndarray
    pearson_r: np.ndarray  # NaN at a shift with <2 valid overlapping pixels or zero variance
    peak_shift_px: int  # the shift with the highest Pearson's r (NaNs excluded)


def compute_ccf(
    gfp_intensity: np.ndarray,
    partner_intensity: np.ndarray,
    nucleus_mask: np.ndarray,
    shift_range_px: int,
) -> CCFResult:
    """Pearson's r at every integer x-shift in [-shift_range_px, +shift_range_px].
    GFP is shifted; the red-channel partner is the fixed reference (same
    convention as the randomization null test). At each shift, only the columns
    where both the shifted GFP mask and the reference red mask are inside the
    nucleus are compared (a non-circular, valid-overlap window — no wraparound).
    """
    h, w = nucleus_mask.shape
    shifts = np.arange(-shift_range_px, shift_range_px + 1)
    pearson_r = np.full(len(shifts), np.nan)

    for i, dx in enumerate(shifts):
        # dx > 0: gfp(c) is compared against partner(c - dx) — i.e. gfp reads as
        # the partner channel shifted dx pixels to the right (gfp(c) ~ pattern(c
        # - dx) if partner(c) ~ pattern(c)). dx < 0 is the mirror case.
        if dx >= 0:
            gfp_slice = gfp_intensity[:, dx:] if dx > 0 else gfp_intensity
            partner_slice = partner_intensity[:, : w - dx] if dx > 0 else partner_intensity
            mask_gfp_slice = nucleus_mask[:, dx:] if dx > 0 else nucleus_mask
            mask_partner_slice = nucleus_mask[:, : w - dx] if dx > 0 else nucleus_mask
        else:
            adx = -dx
            gfp_slice = gfp_intensity[:, : w - adx]
            partner_slice = partner_intensity[:, adx:]
            mask_gfp_slice = nucleus_mask[:, : w - adx]
            mask_partner_slice = nucleus_mask[:, adx:]

        domain = mask_gfp_slice & mask_partner_slice
        if domain.sum() < 2:
            continue
        g_vals = gfp_slice[domain].astype(np.float64)
        r_vals = partner_slice[domain].astype(np.float64)
        if g_vals.std() > 0 and r_vals.std() > 0:
            pearson_r[i] = sp_stats.pearsonr(g_vals, r_vals)[0]

    finite = np.where(~np.isnan(pearson_r))[0]
    peak_shift_px = int(shifts[finite[np.argmax(pearson_r[finite])]]) if len(finite) else 0
    return CCFResult(shifts_px=shifts, pearson_r=pearson_r, peak_shift_px=peak_shift_px)


def save_ccf_plot(result: CCFResult, pixel_size_um: float, title: str, out_path: Path) -> None:
    """Same dark-surface treatment as step3_randomization.py's null histograms
    (see pipeline.viz) — a direct-labeled, color-coded verdict line up top
    instead of a title packed with the peak-shift number in small font: green
    when the peak sits at zero shift (consistent with genuine colocalization),
    amber when it doesn't (worth a look for a chromatic/registration offset —
    not a failure, just something to check, hence warning rather than the
    histogram's neutral "not significant" muted ink).
    """
    at_zero = result.peak_shift_px == 0
    status_color = viz.STATUS_GOOD if at_zero else viz.STATUS_WARNING

    fig, ax = plt.subplots(figsize=(7.5, 4.5))
    viz.apply_dark_chart_style(fig, ax)

    ax.axvline(0, color=viz.CHART_BASELINE, linewidth=1, linestyle="--", zorder=1)
    ax.plot(
        result.shifts_px,
        result.pearson_r,
        color=viz.CHART_BLUE,
        marker="o",
        markersize=3,
        linewidth=1.6,
        zorder=2,
    )
    ax.axvline(result.peak_shift_px, color=status_color, linewidth=2, zorder=3)
    # Headroom so the verdict text drawn at the top of the axes below never
    # overlaps the curve's own peak.
    ax.set_ylim(top=ax.get_ylim()[1] + 0.22 * (ax.get_ylim()[1] - ax.get_ylim()[0]))

    verdict = "PEAK AT ZERO" if at_zero else f"PEAK AT {result.peak_shift_px:+d}px"
    note = "consistent with genuine colocalization" if at_zero else "check chromatic/registration"
    ax.text(
        0.02,
        0.97,
        f"{verdict}  ·  {note}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=12,
        fontweight="bold",
        color=status_color,
        path_effects=viz.text_halo(),
        zorder=4,
    )
    ax.set_title(f"{title}\nVan Steensel CCF (validation/supplementary)", fontsize=10, color=viz.CHART_INK_PRIMARY)
    ax.set_xlabel(f"GFP shift relative to fixed red channel (px; 1px = {pixel_size_um:.4f} um)", fontsize=10)
    ax.set_ylabel("Pearson's r", fontsize=10)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150, facecolor=viz.CHART_SURFACE)
    plt.close(fig)
