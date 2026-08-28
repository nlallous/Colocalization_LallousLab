"""Shared visualization primitives for validation overlays (used by every step).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import matplotlib.patheffects as patheffects
import numpy as np
from skimage import measure


# Our own foci-outline colours, matching cellSens's own marker convention
# (see pipeline/cellsens_ingest.py's purple_foci_mask/cyan_foci_mask) so our
# rendering reads consistently with cellSens's own exports rather than an
# unrelated lime/red scheme — every step that draws a foci outline (Step 2/3
# overlays, render.py's ROI+foci schematic, validate_cellsens_ingest.py) uses
# these same two constants.
FOCI_GFP_COLOR = "#b026ff"  # purple
FOCI_PARTNER_COLOR = "#00ffff"  # cyan


def hex_to_rgb01(hex_color: str) -> tuple[float, float, float]:
    """`"#rrggbb"` -> (r, g, b) floats in [0, 1], for numpy-array-based blending
    (render.py) that can't take a matplotlib colour string directly."""
    h = hex_color.lstrip("#")
    return tuple(int(h[i : i + 2], 16) / 255.0 for i in (0, 2, 4))


def normalize_for_display(image: np.ndarray, p_low: float = 1.0, p_high: float = 99.5) -> np.ndarray:
    """Percentile-stretch a uint16 image to float [0, 1] for display.

    Raw confocal uint16 data displayed linearly is mostly near-black (a few bright
    puncta dominate the range), so every overlay in this pipeline goes through this
    same stretch for consistency between panels.
    """
    lo, hi = np.percentile(image, [p_low, p_high])
    if hi <= lo:
        hi = lo + 1.0
    stretched = (image.astype(np.float64) - lo) / (hi - lo)
    return np.clip(stretched, 0.0, 1.0)


def draw_label_contours(ax, labels: np.ndarray, color: str, linewidth: float = 1.0) -> None:
    """Draw the outline of every object in a label image onto a matplotlib Axes."""
    for region in measure.regionprops(labels):
        mask = labels == region.label
        contours = measure.find_contours(mask.astype(float), level=0.5)
        for contour in contours:
            ax.plot(contour[:, 1], contour[:, 0], color=color, linewidth=linewidth)


def annotate_label_ids(ax, labels: np.ndarray, color: str, fontsize: float = 6.0) -> None:
    """Print each object's label id at its centroid."""
    for region in measure.regionprops(labels):
        y, x = region.centroid
        ax.text(
            x,
            y,
            str(region.label),
            color=color,
            fontsize=fontsize,
            ha="center",
            va="center",
            fontweight="bold",
        )


# ─────────────────────────────────────────────────────────────────────────────
# Randomization/statistics chart chrome — shared by step3_randomization.py's
# null-distribution histograms and pipeline/van_steensel.py's CCF plot, so both
# match the checkpoint viewer's own dark theme instead of matplotlib's default
# white-background/heavy-box look, and use one shared, deliberately-chosen
# palette instead of each picking its own colors. Status colors (good = green,
# not-significant = muted ink) come from a validated dark-surface palette
# (contrast-checked against CHART_SURFACE, adjacent-hue CVD-checked against
# CHART_BLUE) rather than arbitrary color names — see the dataviz skill's
# reference palette for the source values and validation method.
# ─────────────────────────────────────────────────────────────────────────────
CHART_SURFACE = "#1a1a19"
CHART_INK_PRIMARY = "#ffffff"
CHART_INK_SECONDARY = "#c3c2b7"
CHART_INK_MUTED = "#898781"
CHART_GRIDLINE = "#2c2c2a"
CHART_BASELINE = "#383835"
CHART_BLUE = "#3987e5"  # sequential hue — the null/chance distribution
STATUS_GOOD = "#0ca30c"  # p < alpha; CCF peak at zero shift
STATUS_WARNING = "#fab219"  # CCF peak away from zero — worth a look, not an error
STATUS_NEUTRAL = CHART_INK_MUTED  # not significant — no status color, just muted ink


def apply_dark_chart_style(fig, ax) -> None:
    """Dark chart surface + minimal chrome (no top/right spine, muted axis
    ticks/labels, hairline horizontal gridlines behind the data) — call once
    right after creating the Axes, before plotting data on top of it.
    """
    fig.patch.set_facecolor(CHART_SURFACE)
    ax.set_facecolor(CHART_SURFACE)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color(CHART_BASELINE)
    ax.tick_params(colors=CHART_INK_MUTED, labelsize=9)
    ax.xaxis.label.set_color(CHART_INK_SECONDARY)
    ax.yaxis.label.set_color(CHART_INK_SECONDARY)
    ax.grid(axis="y", color=CHART_GRIDLINE, linewidth=0.8, zorder=0)
    ax.set_axisbelow(True)


def text_halo() -> list:
    """path_effects for ax.text() headline/verdict labels: a surface-colored
    stroke around the glyphs so the text stays crisp even where a reference
    line or a tall bar happens to pass behind it, without needing to compute a
    collision-free position for every possible data range.
    """
    return [patheffects.withStroke(linewidth=3, foreground=CHART_SURFACE)]
