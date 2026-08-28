#!/usr/bin/env python3
"""Step 4 — aggregation, VEH-vs-DHT statistics, Excel workbook, and summary plots.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Reads Step 3's colocalization_per_nucleus.csv and writes:
  - step4_summary/<assay>_colocalization_summary.xlsx: three sheets, in this
    order: MOC random vs observed (the per-nucleus values behind
    graphs/combined_replicates/moc_obs_vs_random_VEH.png and _DHT.png, one table
    for both figures, values only, paste-ready), Raw Data (Per Nucleus, every
    per-nucleus measurement), and VEH vs DHT Stats (n, mean, t statistic, and
    p value per metric). Every cell in every sheet is a plain value, never an
    Excel formula; the workbook used to also carry a README/methods sheet and
    live-formula Per-Image Summary/Per-Group Summary sheets, removed along
    with their own two sheet writers (the workbook no longer carries its own
    provenance, run_log.txt and
    config_used.yaml in the run folder do). The VEH-vs-DHT t-statistic/
    p-value are scipy.stats.ttest_ind values; n/mean come from the exact
    same aggregate.welch_ttest_veh_vs_dht call, all four pasted in as plain
    values, never recomputed by a formula, since a two-sample unequal-
    variance t-test over filtered data isn't expressible as one anyway.
  - step4_summary/per_image_summary.csv, per_group_summary.csv: the same
    aggregates the workbook's own now-removed sheets used to carry, computed
    via plain Python (not Excel formulas), UTF-8 with a BOM
    (encoding="utf-8-sig") so Excel on Windows reads non-ASCII metric labels
    (µm, etc.) correctly rather than as mojibake. Still written; only the
    workbook's own copies of them were removed.
  - graphs/combined_replicates/{metric}.png: this assay's own replicates
    overlaid into just two columns (VEH, DHT). Every nucleus is still its own
    dot, color-coded by which replicate it came from (with a legend), and the
    mean ± SEM bar is computed over that treatment's per-image means POOLED
    across replicates. This is a visualization overlay, not a statistical
    pooling: no new significance test is computed over pooled replicates
    (VEH-vs-DHT stats stay per-replicate, see pipeline/aggregate.py); it
    exists so a metric's overall VEH-vs-DHT pattern can be seen at a glance
    without losing which replicate each dot came from. Never crosses assays,
    each assay gets its own combined-replicate figures from its own data only.
    Default mode writes exactly two such figures, moc_obs_vs_random_VEH.png
    and moc_obs_vs_random_DHT.png, one figure per treatment rather than one
    figure with every treatment on it, each as a 600 dpi PNG and an SVG
    (no separate "_clean" variant), with their own significance line;
    moc.png itself is `--runFull` only. These two default-mode figures are
    built from the line profile exports' own handoff recipe (see
    _build_moc_narrow_figure): ax.set_box_aspect pins the axes box's own
    shape rather than a fixed inch size, every nucleus's own dot sits on
    the bar's own centre x rather than jittered, and neither carries a
    legend of its own at all (see build_moc_legend_figure, called once
    per run rather than once per figure, from
    pipeline.collect_results.collect_results), matching the clean
    reference figures Nicholas supplied rather than this module's own
    wider, jittered, legend-carrying look; that wider look is still what
    `--runFull`'s own copy of these same two filenames uses, unchanged.
    The PNG's own stroke weight matches the line profile panels the
    figure sits beside in the assembled document, 0.84pt on both; the
    SVG is the same figure redrawn at the line profile exports' own
    absolute scale, its canvas landing at 600 units tall to sit beside
    lineprofile_*.svg at the same scale. Both are saved with a
    transparent background (figure and axes alike), since they are
    placed directly over an Illustrator artboard; the two bars' own
    fills (white Random, pale blue Observed) stay opaque, since those
    are the bars' own explicit colours, not the canvas background.
    `--runFull` (run.py's own
    flag; this module's own CLI takes `--run-full`, see main() below)
    additionally writes graphs/per_assay/{metric}.png (the per-replicate
    diagnostic view) and every metric's obs-vs-random overlay, each as .png
    + .svg + a "_clean" (no-brackets) variant of both: the full set this
    pipeline has always produced. No figure carries a title, in either
    mode; MOC, M1, M2, and the overlap fractions (BOUNDED_UNIT_INTERVAL_METRICS)
    additionally use a fixed y axis, 0 to 1, since they are bounded to that
    range by definition, unless a run's own data genuinely exceeds 1.0, in
    which case that one figure autoscales instead and logs why (see
    _finish_axis_and_brackets).

Replicate/treatment groups are discovered from the actual data (not assumed to be
any fixed set), this run's assay can have any number of replicates, and this step
never hard-codes which ones exist.

MOC-only by default (config.yaml's run.full: false, or run.py's own default):
every sheet/plot above is narrowed to just MOC (MOC_ONLY_METRICS /
MOC_ONLY_RANDOMIZATION_METRICS below) instead of the full KEY_METRICS /
RANDOMIZATION_METRICS / RANDOMIZATION_BASE_METRICS sets, and only the MOC
combined-replicate figures are built; every other
plot family is skipped outright, not just hidden. `--run-full` (normally
passed by run.py) restores every metric and every figure exactly as before
this flag existed. pipeline/aggregate.py's own functions are
metric-list-parameterized already, so no statistic is computed any
differently, only which ones get built.
"""

from __future__ import annotations

import argparse
import io
import re
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
# Text as vector outlines, never a live <text> element, matching the line
# profile export handoff's own recipe: matplotlib's own default already, but
# stated explicitly rather than left to that default, since the two default-
# mode MOC figures (_build_moc_narrow_figure) depend on it for their own SVG
# checks (no live text, every glyph a path) to hold regardless of a future
# matplotlib version changing that default.
matplotlib.rcParams["svg.fonttype"] = "path"
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.transforms import Bbox
from openpyxl import Workbook
from openpyxl.styles import Font
from PIL import Image

from pipeline import aggregate, config as config_mod, foci_source, logging_utils

HERE = Path(__file__).resolve().parent

METRIC_LABEL_TEMPLATES = {
    "fraction_gfp_overlapping": "Fraction GFP foci colocalized (object-based)",
    "fraction_partner_overlapping": "Fraction {partner} foci colocalized (object-based)",
    "area_overlap_fraction_of_gfp": "Overlap area / total GFP foci area",
    "area_overlap_fraction_of_partner": "Overlap area / total {partner} foci area",
    "M1": "Manders M1 (masked-pixel)",
    "M2": "Manders M2 (masked-pixel)",
    "moc": "Manders' Overlap Coefficient (MOC, masked-pixel)",
    "pearson_r": "Pearson's r (masked-pixel, union of foci)",
}
FONT_NAME = "Arial"
HEADER_FONT = Font(name=FONT_NAME, bold=True)
BODY_FONT = Font(name=FONT_NAME)

# Chance-corrected readouts from Step 3b's randomization null test
# (step3_randomization.py) — enrichment and z-score, the primary values for
# comparing VEH vs DHT once chance overlap has been accounted for. Plotted
# alongside (never instead of) the raw KEY_METRICS graphs above. Soft
# dependency: run_step4 skips these entirely if Step 3b hasn't been run for
# this assay's run.
RANDOMIZATION_METRIC_LABEL_TEMPLATES = {
    "obj_overlap_enrichment": "Object overlap enrichment vs. chance (observed / null mean)",
    "obj_overlap_z": "Object overlap z-score vs. chance",
    "moc_enrichment": "MOC enrichment vs. chance (observed / null mean)",
    "moc_z": "MOC z-score vs. chance",
    "m1_object_enrichment": "Manders' M1 enrichment vs. chance, object-translation null (observed / null mean)",
    "m1_object_z": "Manders' M1 z-score vs. chance, object-translation null",
    "m2_object_enrichment": "Manders' M2 enrichment vs. chance, object-translation null (observed / null mean)",
    "m2_object_z": "Manders' M2 z-score vs. chance, object-translation null",
    "nn_mean_um_enrichment": "Red->GFP NN distance enrichment vs. chance (null mean / observed)",
    "nn_mean_um_z": "Red->GFP NN distance z-score vs. chance",
    "nn_within_frac_enrichment": "Red->GFP NN-within-threshold fraction enrichment vs. chance",
    "nn_within_frac_z": "Red->GFP NN-within-threshold fraction z-score vs. chance",
}
RANDOMIZATION_METRICS = list(RANDOMIZATION_METRIC_LABEL_TEMPLATES.keys())

# MOC-only mode (config.yaml's run.full: false, or run.py's own default): every
# graph/sheet function below already takes an explicit metrics
# list/dict, so _aggregate_one_variant narrows KEY_METRICS/RANDOMIZATION_METRICS/
# RANDOMIZATION_BASE_METRICS down to just these before calling any of them —
# nothing here changes how a metric is computed, only which ones get built.
MOC_ONLY_METRICS = ["moc"]
MOC_ONLY_RANDOMIZATION_METRICS = ["moc_enrichment", "moc_z"]

# Metrics genuinely bounded to [0, 1] by their own definition: MOC, M1, M2,
# and the overlap fractions (both KEY_METRICS' own names and
# RANDOMIZATION_BASE_METRICS' differently-spelled equivalents, since the two
# dicts use different keys for the same underlying quantity, e.g. "M1" vs
# "m1_object"). build_combined_replicate_plots/build_observed_vs_random_combined_plots
# pin the y axis to this fixed range only for a metric in this set, an
# explicit list rather than a runtime guess, so a metric never picks up the
# fixed axis by accident. Everything else, masked-pixel Pearson's r
# (genuinely negative), the randomization enrichment ratios and z-scores,
# and the raw nearest-neighbour distance, is never bounded to [0, 1] and
# always autoscales.
BOUNDED_UNIT_INTERVAL_METRICS = {
    "moc",
    "M1",
    "M2",
    "m1_object",
    "m2_object",
    "obj_overlap",
    "fraction_gfp_overlapping",
    "fraction_partner_overlapping",
    "area_overlap_fraction_of_gfp",
    "area_overlap_fraction_of_partner",
}

# The same six null-tested quantities as RANDOMIZATION_METRIC_LABEL_TEMPLATES
# above, but pointing at their RAW observed/null-mean value pair (columns
# step3_randomization.py already writes) instead of the derived enrichment
# ratio / z-score — for the observed-vs-randomized overlay plots
# (build_observed_vs_random_plots), which show what the enrichment/z graphs
# summarize numerically as two directly-comparable dot clouds instead.
RANDOMIZATION_BASE_METRICS = {
    "obj_overlap": ("obj_overlap_observed", "obj_overlap_null_mean", "Object overlap (fraction of GFP foci)"),
    "moc": ("moc_observed", "moc_null_mean", "Manders' Overlap Coefficient (MOC)"),
    "m1_object": ("m1_object_observed", "m1_object_null_mean", "Manders' M1 (object-translation null)"),
    "m2_object": ("m2_object_observed", "m2_object_null_mean", "Manders' M2 (object-translation null)"),
    "nn_mean_um": ("nn_mean_um_observed", "nn_mean_um_null_mean", "Red->GFP nearest-neighbour distance (µm)"),
    "nn_within_frac": (
        "nn_within_frac_observed",
        "nn_within_frac_null_mean",
        "Red->GFP NN-within-threshold fraction",
    ),
}


def build_metric_labels(red_label: str) -> dict[str, str]:
    """Metric -> human-readable label, with `red_label` (MED1/RNAPOLII/PLA) filled
    into whichever labels mention the red-channel partner by name.
    """
    return {k: v.format(partner=red_label) for k, v in METRIC_LABEL_TEMPLATES.items()}


def build_group_order(nucleus_df: pd.DataFrame) -> list[tuple[int, str]]:
    """Every (replicate, treatment) pair actually present in the data, sorted by
    replicate then VEH-before-DHT — the sheet/plot layout order. Never assumes a
    fixed set of replicates or treatments.
    """
    treatment_rank = {"VEH": 0, "DHT": 1}
    pairs = {(int(r), t) for r, t in nucleus_df[["replicate", "treatment"]].itertuples(index=False)}
    return sorted(pairs, key=lambda rt: (rt[0], treatment_rank.get(rt[1], 99)))


def build_treatment_order(nucleus_df: pd.DataFrame) -> list[str]:
    """Every treatment actually present in the data, VEH-before-DHT — the
    combined-replicate plot's x-axis (just 2 columns, replicates overlaid
    within each). Never assumes VEH/DHT are the only possible values.
    """
    treatment_rank = {"VEH": 0, "DHT": 1}
    treatments = {t for t in nucleus_df["treatment"].dropna().unique()}
    return sorted(treatments, key=lambda t: treatment_rank.get(t, 99))


# Qualitative, colorblind-distinguishable palette (Paul Tol's "bright" set) for
# color-coding dots by replicate in the combined-replicate plots — cycles if an
# assay somehow has more replicates than colors, rather than erroring.
REPLICATE_COLORS = ["#4477AA", "#EE6677", "#228833", "#CCBB44", "#AA3377", "#66CCEE"]

# Two dot-series colours for the observed-vs-randomized overlay plots — kept
# distinct from REPLICATE_COLORS (which color-code by REPLICATE elsewhere) and
# from the plain "steelblue" build_summary_plots/build_combined_replicate_plots
# use for their single series, since here the same axes carry two.
OBSERVED_COLOR = "steelblue"
RANDOM_COLOR = "#999999"  # deliberately muted/greyed — "this is the chance reference, not data"

# GraphPad/thesis-style grouped bar chart: control/first bar open (white fill,
# black outline), second bar the pale Prism blue, every nucleus a plain black
# dot (uniform, not colour-coded — REPLICATE_COLORS is opt-in for this look
# via `color_dots_by_replicate`, see build_combined_replicate_plots/
# build_observed_vs_random_combined_plots), mean +/- SEM error bars, thin
# black axes, no gridlines, sans-serif type — matching the published/thesis
# figure style these two "combined" plot families were restyled to. Used
# ONLY by those two functions; build_summary_plots/build_observed_vs_random_plots
# (the per-replicate diagnostic views) keep their own existing look.
THESIS_CONTROL_FACE = "white"
THESIS_CONTROL_EDGE = "black"
THESIS_TREATMENT_FACE = "#AED1E6"  # pale GraphPad Prism blue
THESIS_TREATMENT_EDGE = "black"
THESIS_DOT_COLOR = "black"
THESIS_ERROR_COLOR = "black"
THESIS_BRACKET_COLOR = "black"
THESIS_FONT_FAMILY = ["Arial", "Helvetica", "DejaVu Sans"]  # DejaVu Sans: matplotlib's bundled fallback


def _thesis_style_axes(ax) -> None:
    """Only the left/bottom axes drawn (black, thin), no gridlines — the
    "clean L-shaped axes" half of the thesis look. Shared by both plot
    families this style applies to.
    """
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_color("black")
    ax.spines["bottom"].set_color("black")
    ax.spines["left"].set_linewidth(1.0)
    ax.spines["bottom"].set_linewidth(1.0)
    ax.tick_params(colors="black")
    ax.grid(False)


def _thesis_y_start_at_zero(ax) -> None:
    """Y starts at 0 with clean ticks — but only when every real data point
    plotted is itself >= 0 (redrawing the axis to start at 0 would otherwise
    clip real negative values off-screen, e.g. masked-pixel Pearson's r,
    which is mechanically pulled negative when true overlap is low — see
    repo README.md's own interpretive note on this). Call AFTER all bars/
    dots/error bars are drawn so autoscale already reflects the real data.

    Deliberately does not call ax.relim() first: matplotlib's relim() only
    considers patches and lines, not collections, so it silently drops
    every scatter (every nucleus's own dot) from the recomputed bounds and
    would shrink the axis back down to the bar/error-bar extent alone,
    clipping the very dots this whole figure exists to show. Matplotlib
    already tracks the correct bounds, dots included, as each artist is
    added; autoscale_view() alone reads that directly.
    """
    ax.autoscale_view()
    y0, _y1 = ax.get_ylim()
    if y0 >= -1e-9:
        ax.set_ylim(bottom=0)


def _draw_thesis_bar_with_dots(
    ax,
    rng,
    x0: float,
    nuc_vals,
    img_vals,
    role: str,
    width: float = 0.6,
    dot_colors=None,
) -> None:
    """One thesis-style column: an open (white/black-outline) bar for
    role="control" or a pale-blue bar for role="treatment", mean +/- SEM
    error bar (thin black, small caps), and every nucleus's own value as a
    jittered dot on top. `dot_colors` is either None (every dot plain black,
    the default look) or a per-value array of colors the same length as
    `nuc_vals` (the opt-in color-dots-by-replicate look).
    """
    face = THESIS_CONTROL_FACE if role == "control" else THESIS_TREATMENT_FACE
    edge = THESIS_CONTROL_EDGE if role == "control" else THESIS_TREATMENT_EDGE
    if len(img_vals) > 0:
        mean = float(img_vals.mean())
        sem = float(img_vals.std(ddof=1) / np.sqrt(len(img_vals))) if len(img_vals) > 1 else 0.0
        ax.bar(x0, mean, width=width, facecolor=face, edgecolor=edge, linewidth=1.0, zorder=1)
        ax.errorbar(
            [x0], [mean], yerr=[sem], fmt="none", ecolor=THESIS_ERROR_COLOR, capsize=4, elinewidth=1.1, zorder=2
        )
    if len(nuc_vals) > 0:
        jitter = rng.uniform(-width * 0.32, width * 0.32, size=len(nuc_vals))
        dots = dot_colors if dot_colors is not None else THESIS_DOT_COLOR
        ax.scatter(x0 + jitter, nuc_vals, s=13, color=dots, alpha=0.85, zorder=3, edgecolor="none")


def _max_plotted_value(nuc_vals, img_vals) -> float:
    """The true maximum value about to be plotted for one bar-and-dots
    column, dots included, not just the bar top: the tallest individual
    nucleus dot, or the bar's own mean+SEM error-bar tip if that somehow
    reaches higher, whichever is greater. 0.0 if nothing is plotted at all.
    Used to decide whether a BOUNDED_UNIT_INTERVAL_METRICS figure can keep
    its fixed [0, 1] axis without clipping anything (see
    _finish_axis_and_brackets), and where to place its significance line
    if so.
    """
    candidates = []
    if len(nuc_vals) > 0:
        candidates.append(float(np.max(nuc_vals)))
    if len(img_vals) > 0:
        mean = float(np.mean(img_vals))
        sem = float(np.std(img_vals, ddof=1) / np.sqrt(len(img_vals))) if len(img_vals) > 1 else 0.0
        candidates.append(mean + sem)
    return max(candidates, default=0.0)


def _add_significance_brackets(
    ax, brackets: list[tuple[float, float, str, str]], end_ticks: bool = True,
    linewidth: float = 1.1, fontsize: float = 10,
):
    """Draws a horizontal comparison bracket + significance-star label for
    each (x1, x2, stars, color) quadruple — stars only (e.g. "****"/"ns"),
    never the test name/n, so labels stay short enough not to collide
    horizontally even with many groups. `end_ticks` (default True, every
    existing caller unchanged) draws the usual bracket shape, a horizontal
    line with a short vertical tick dropping to each bar centre; the two
    default-mode MOC figures pass False for the reference-figure look, a
    bare horizontal line with no ticks. Brackets are packed into the fewest
    possible stacked rows by a
    greedy first-fit: sorted narrowest-first, each dropped into the lowest
    row whose already-placed brackets it doesn't x-overlap — two brackets
    over disjoint groups (e.g. Rep1's and Rep2's own observed-vs-random
    brackets) share one row instead of always stacking sequentially, which
    wasted a full row per bracket regardless of overlap and pushed a 6+
    column plot's brackets off the top of the figure. Returns (artists,
    original_ylim) so the caller can strip every bracket back off (and
    restore the pre-bracket ylim) to get the "clean, no stats" companion
    image from the SAME already-plotted data — see `_save_stats_variants`.

    Deliberately does not call ax.relim() before reading the current bounds:
    see _thesis_y_start_at_zero's own docstring for why relim() is wrong
    here (it silently drops every scatter dot from the recomputed bounds,
    which would place this exact bracket right on top of the tallest dot
    instead of above it).

    `linewidth`/`fontsize` default to every existing caller's own values.
    """
    if not brackets:
        return [], None
    ax.autoscale_view()
    y0, y1 = ax.get_ylim()
    span = (y1 - y0) or 1.0
    step = span * 0.075
    tick = span * 0.014
    ordered = sorted(brackets, key=lambda b: abs(b[1] - b[0]))

    rows: list[list[tuple[float, float]]] = []
    row_of = []
    pad = span * 0.0  # x is in data/group-index units, not y-span units — no pad needed, groups are >=1 apart
    for x1, x2, _stars, _color in ordered:
        lo, hi = min(x1, x2), max(x1, x2)
        placed = None
        for ri, row in enumerate(rows):
            if all(hi <= rlo - 0.3 or lo >= rhi + 0.3 for rlo, rhi in row):
                placed = ri
                break
        if placed is None:
            placed = len(rows)
            rows.append([])
        rows[placed].append((lo, hi))
        row_of.append(placed)

    artists = []
    for (x1, x2, stars, color), ri in zip(ordered, row_of):
        y = y1 + step * 0.5 + ri * step
        if end_ticks:
            (line,) = ax.plot([x1, x1, x2, x2], [y, y + tick, y + tick, y], lw=linewidth, color=color)
        else:
            (line,) = ax.plot([x1, x2], [y + tick, y + tick], lw=linewidth, color=color)
        text = ax.text((x1 + x2) / 2, y + tick, stars, ha="center", va="bottom", fontsize=fontsize, color=color)
        artists.extend([line, text])
    ax.set_ylim(y0, y1 + step * 0.5 + len(rows) * step + tick + span * 0.04)
    return artists, (y0, y1)


def _add_significance_brackets_fixed_top(
    ax, brackets: list[tuple[float, float, str, str, float]], top: float = 1.0, end_ticks: bool = True,
    linewidth: float = 1.1, fontsize: float = 10,
) -> list:
    """Significance brackets for a figure whose y axis is pinned to a fixed
    ceiling (see BOUNDED_UNIT_INTERVAL_METRICS) rather than autoscaled to
    make room. Each (x1, x2, stars, color, tallest) quintuple places its own
    line just above `tallest`, the tallest dot or bar actually plotted in
    that pair, or at `top - 0.06` (rating just under `top`) when there is
    not enough headroom below `top`, so the line and its rating are never
    clipped at the axis edge. Unlike `_add_significance_brackets`, brackets
    here never stack into rows against each other: with the axis already
    fixed there is no shared "expand the ylim" step to coordinate through,
    and every bracket this is called with sits over its own, non-overlapping
    treatment pair, so each is positioned purely from its own data.

    `linewidth`/`fontsize` default to every existing caller's own values;
    only the two default-mode MOC narrow figures (_build_moc_narrow_figure)
    pass their own heavier/larger values, matching the line-profile exports.
    """
    artists = []
    for x1, x2, stars, color, tallest in brackets:
        y = min(tallest + 0.03, top - 0.06)
        if end_ticks:
            tick = 0.015
            (line,) = ax.plot([x1, x1, x2, x2], [y, y + tick, y + tick, y], lw=linewidth, color=color)
            text_y = y + tick
        else:
            (line,) = ax.plot([x1, x2], [y, y], lw=linewidth, color=color)
            text_y = y
        text = ax.text((x1 + x2) / 2, text_y, stars, ha="center", va="bottom", fontsize=fontsize, color=color)
        artists.extend([line, text])
    return artists


def _finish_axis_and_brackets(
    ax, metric: str, overall_max: float, brackets_with_tallest, end_ticks: bool, figure_name: str, log_path,
    linewidth: float = 1.1, fontsize: float = 10,
):
    """After every bar/dot/error bar for one figure is drawn: pins the y
    axis to [0, 1] with ticks every 0.2 for a metric in
    BOUNDED_UNIT_INTERVAL_METRICS (MOC, M1, M2, the overlap fractions), or
    autoscales from 0 for everything else (enrichment ratios and z-scores
    included, never bounded to begin with). Never clips a real datapoint to
    force the fixed range: `overall_max` is the true plotted maximum, dots
    included, not just bar tops, computed by the caller before this runs; a
    bounded metric whose own data exceeds 1.0 autoscales instead, exactly
    like an unbounded one, and this logs a warning naming `figure_name`,
    the metric, and the offending value rather than silently cutting the
    datapoint off the top of a pinned axis.

    `brackets_with_tallest` is a list of (x1, x2, stars, color, tallest)
    quintuples, `tallest` being the tallest value plotted within that one
    bracket's own pair (used only if the axis ends up fixed). Returns
    (artists, orig_ylim) in the same shape `_add_significance_brackets`
    does, for `_save_stats_variants` to strip back off for the clean
    variant.

    `linewidth`/`fontsize` default to every existing caller's own bracket
    style; only the two default-mode MOC narrow figures pass their own
    heavier/larger values through to the bracket drawn here.
    """
    if metric in BOUNDED_UNIT_INTERVAL_METRICS and overall_max <= 1.0:
        ax.set_ylim(0, 1)
        ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
        artists = _add_significance_brackets_fixed_top(
            ax, brackets_with_tallest, top=1.0, end_ticks=end_ticks, linewidth=linewidth, fontsize=fontsize
        )
        return artists, (0.0, 1.0)

    if metric in BOUNDED_UNIT_INTERVAL_METRICS:
        logging_utils.append_log_line(
            log_path,
            f"{figure_name}: {metric} has a plotted value of {overall_max:.4f}, above 1.0; "
            "using an autoscaled y axis instead of the usual fixed [0, 1] for this figure only, "
            "rather than clipping it off",
        )
    _thesis_y_start_at_zero(ax)
    plain_brackets = [(x1, x2, stars, color) for (x1, x2, stars, color, _tallest) in brackets_with_tallest]
    return _add_significance_brackets(ax, plain_brackets, end_ticks=end_ticks, linewidth=linewidth, fontsize=fontsize)


# Bracket colours: distinguishes the two comparison types at a glance without
# needing the full test name repeated on every bracket.
VEH_DHT_BRACKET_COLOR = "#222222"  # near-black — matches the reference-figure bracket style
OBS_RANDOM_BRACKET_COLOR = "#4d7ea8"  # a darker shade of OBSERVED_COLOR


def _draw_bar_with_dots(
    ax,
    rng,
    x0: float,
    nuc_vals,
    img_vals,
    color: str,
    width: float = 0.6,
    dot_color: "str | None" = None,
) -> None:
    """One column: a solid bar at the per-image mean (zorder 1) with its SEM
    whisker on top (zorder 2), and every nucleus's own value as a jittered dot
    scattered across the bar's own width (zorder 3, on top) — the reference
    publication-figure style (bar + overlaid dots + error whisker), replacing
    this module's older "floating mean±SEM dash next to an off-to-the-side
    scatter cloud" look. `dot_color` defaults to `color` (same hue, dots at
    higher opacity/no fill-alpha so they stay legible against the bar).
    """
    dot_color = dot_color or color
    if len(img_vals) > 0:
        mean = float(img_vals.mean())
        sem = float(img_vals.std(ddof=1) / np.sqrt(len(img_vals))) if len(img_vals) > 1 else 0.0
        ax.bar(x0, mean, width=width, color=color, alpha=0.55, edgecolor="#333333", linewidth=0.9, zorder=1)
        ax.errorbar([x0], [mean], yerr=[sem], fmt="none", ecolor="#222222", capsize=4, elinewidth=1.3, zorder=2)
    if len(nuc_vals) > 0:
        jitter = rng.uniform(-width * 0.32, width * 0.32, size=len(nuc_vals))
        ax.scatter(x0 + jitter, nuc_vals, s=13, color=dot_color, alpha=0.8, zorder=3, edgecolor="none")


def _save_stats_variants(
    fig, ax, artists, orig_ylim, out_dir: Path, stem: str, png_only: bool = False,
) -> None:
    """Saves the current figure (WITH whatever bracket artists are already
    drawn on `ax`) as "<stem>.png"/".svg", then strips those artists back off
    and re-saves the identical underlying plot as "<stem>_clean.png"/".svg" —
    two files from one render, so the viewer's Stats toggle (and a plain
    config-driven default — see config.yaml's stats.show_on_plots) always has
    both available regardless of which one starts visible. A metric with no
    brackets at all (e.g. only one replicate, nothing to compare) writes the
    same image to both names — never a broken/missing "_clean" file.

    No figure carries a title (see each builder above), so there is nothing
    to restore for the clean variant beyond removing the bracket artists
    themselves and, if brackets shifted it, the y-limit.

    `png_only` (default False, so every existing caller/--runFull is
    untouched): writes just "<stem>.png", WITH its brackets, the annotated
    variant, never the clean one, and returns immediately, skipping the
    artist-removal/title-restoration work above entirely, since that work
    exists only to build the "_clean" companion this mode doesn't write.
    Used by MOC-only mode's single default figure, which is never viewed
    through the HTML viewer's Stats toggle (--runFull only, see run.py) and
    so has no use for a "_clean" companion.
    """
    fig.tight_layout()
    fig.savefig(out_dir / f"{stem}.png", dpi=300)
    if png_only:
        return
    fig.savefig(out_dir / f"{stem}.svg")
    if artists:
        for a in artists:
            a.remove()
        if orig_ylim is not None:
            ax.set_ylim(*orig_ylim)
        fig.tight_layout()
    fig.savefig(out_dir / f"{stem}_clean.png", dpi=300)
    fig.savefig(out_dir / f"{stem}_clean.svg")


def _apply_font(ws, font=BODY_FONT):
    for row in ws.iter_rows():
        for cell in row:
            cell.font = font


def write_moc_rand_vs_observed_sheet(
    wb: Workbook,
    columns: "dict[str, np.ndarray] | None",
    missing_message: "str | None",
) -> None:
    """First sheet in the workbook: the exact per-nucleus values
    graphs/combined_replicates/moc_obs_vs_random_VEH.png and _DHT.png
    scatter as dots, as a plain four-column table (VEH random, VEH
    observed, DHT random, DHT observed), one table for both figures.
    `columns` comes from _moc_rand_vs_observed_sheet_columns,
    which reads through the same _paired_observed_vs_random_nucleus_rows
    the figure itself uses, so row i of a treatment's random/observed pair
    is always the same nucleus and this sheet cannot drift from the figure.
    A shorter column ends in genuinely empty cells (never 0, never ""), and
    every cell is a plain value, never a formula.

    `columns` is None when randomization did not run for this condition
    (see _aggregate_one_variant); the sheet is still written, still first,
    with `missing_message` as its only content, in A1.
    """
    ws = wb.active
    ws.title = "MOC random vs observed"
    if columns is None:
        ws.cell(
            row=1,
            column=1,
            value=missing_message or "Randomization data was not available when this workbook was built.",
        )
        ws.column_dimensions["A"].width = 110
        _apply_font(ws)
        return

    headers = ["VEH random", "VEH observed", "DHT random", "DHT observed"]
    for j, h in enumerate(headers, start=1):
        ws.cell(row=1, column=j, value=h)
    for j, h in enumerate(headers, start=1):
        for i, v in enumerate(columns[h], start=2):
            ws.cell(row=i, column=j, value=float(v))
    _apply_font(ws)
    for j in range(1, len(headers) + 1):
        ws.cell(row=1, column=j).font = HEADER_FONT
    for col in "ABCD":
        ws.column_dimensions[col].width = 14


def write_raw_data_sheet(wb: Workbook, nucleus_df: pd.DataFrame, metrics: list[str]) -> None:
    ws = wb.create_sheet("Raw Data (Per Nucleus)")
    # n_gfp_foci/n_partner_foci/n_gfp_overlapping/n_partner_overlapping only
    # exist in nucleus_df when Step 3's compute_object_based ran (MOC-only
    # mode force-disables it) — intersect against nucleus_df.columns instead
    # of hard-coding them, so this sheet never shows a header for a column
    # that's blank in every row.
    candidate_base_cols = [
        "sample_id",
        "replicate",
        "treatment",
        "image_num",
        "nucleus_id",
        "n_gfp_foci",
        "n_partner_foci",
        "n_gfp_overlapping",
        "n_partner_overlapping",
    ]
    base_cols = [c for c in candidate_base_cols if c in nucleus_df.columns]
    all_value_cols = base_cols + metrics + ["n_mask_union_px"]
    for j, name in enumerate(all_value_cols, start=1):
        ws.cell(row=1, column=j, value=name).font = HEADER_FONT

    for i, (_, row) in enumerate(nucleus_df.iterrows(), start=2):
        for j, name in enumerate(all_value_cols, start=1):
            val = row.get(name)
            if val is None or (isinstance(val, float) and np.isnan(val)):
                val = None
            elif isinstance(val, (np.integer,)):
                val = int(val)
            elif isinstance(val, (np.floating,)):
                val = float(val)
            ws.cell(row=i, column=j, value=val)

    ws.freeze_panes = "A2"
    _apply_font(ws)


def write_stats_sheet(wb: Workbook, test_results: list[aggregate.VehDhtTestResult]) -> None:
    """VEH vs DHT Stats, entirely values, no formulas: veh_n/dht_n/veh_mean/
    dht_mean and t_statistic/p_value all come straight off the same
    aggregate.VehDhtTestResult (one aggregate.welch_ttest_veh_vs_dht call
    per replicate produces every column here together). There used to be a
    Per-Image Summary sheet these first four columns pointed COUNTIFS/
    AVERAGEIFS at; now that it is gone this sheet has nothing left to point
    at, and pandas/scipy already computed these exact same numbers to run
    the test in the first place, so there is nothing to recompute.
    """
    ws = wb.create_sheet("VEH vs DHT Stats")
    headers = [
        "replicate",
        "metric",
        "veh_n",
        "dht_n",
        "veh_mean",
        "dht_mean",
        "t_statistic (Python)",
        "p_value (Python)",
        "test",
    ]
    for j, h in enumerate(headers, start=1):
        ws.cell(row=1, column=j, value=h).font = HEADER_FONT

    for i, res in enumerate(test_results, start=2):
        ws.cell(row=i, column=1, value=res.replicate)
        ws.cell(row=i, column=2, value=res.metric)
        ws.cell(row=i, column=3, value=res.n_veh)
        ws.cell(row=i, column=4, value=res.n_dht)
        ws.cell(row=i, column=5, value=round(res.mean_veh, 6) if not np.isnan(res.mean_veh) else None)
        ws.cell(row=i, column=6, value=round(res.mean_dht, 6) if not np.isnan(res.mean_dht) else None)
        ws.cell(row=i, column=7, value=round(res.t_statistic, 6) if not np.isnan(res.t_statistic) else None)
        ws.cell(row=i, column=8, value=round(res.p_value, 6) if not np.isnan(res.p_value) else None)
        ws.cell(row=i, column=9, value="Welch's t-test (scipy.stats.ttest_ind, equal_var=False)")

    note_row = len(test_results) + 3
    ws.cell(
        row=note_row,
        column=1,
        value=(
            "Every column here, veh_n/dht_n/veh_mean/dht_mean included, is a plain Python-computed "
            "(pandas/scipy) value pasted in, not an Excel formula, all from the same "
            "aggregate.welch_ttest_veh_vs_dht call per replicate."
        ),
    )
    ws.column_dimensions["A"].width = 12
    for col in "BCDEFGHI":
        ws.column_dimensions[col].width = 16
    for row in ws.iter_rows(min_row=2, max_row=len(test_results) + 1, min_col=5, max_col=8):
        for cell in row:
            cell.number_format = "0.0000"
    _apply_font(ws)


def build_workbook(
    nucleus_df: pd.DataFrame,
    test_results: list[aggregate.VehDhtTestResult],
    out_path: Path,
    metrics: list[str] = aggregate.KEY_METRICS,
    rand_sheet_columns: "dict[str, np.ndarray] | None" = None,
    rand_sheet_missing_message: "str | None" = None,
) -> None:
    """Three sheets, in this order: MOC random vs observed, Raw Data (Per
    Nucleus), VEH vs DHT Stats. `config`, `image_df`, `seed`, `red_label`,
    and `group_order` used to be parameters here too, but every one of them
    was only ever passed down to feed the README sheet (dropped along with
    Per-Image Summary and Per-Group Summary); nothing left
    in this function needs any of them.
    """
    wb = Workbook()
    write_moc_rand_vs_observed_sheet(wb, rand_sheet_columns, rand_sheet_missing_message)
    write_raw_data_sheet(wb, nucleus_df, metrics)
    write_stats_sheet(wb, test_results)
    # No formula cells remain anywhere in this workbook, so fullCalcOnLoad
    # has nothing to recompute, but we still set it: harmless today, and a
    # safety net if a formula is ever reintroduced here without anyone
    # remembering to set this again.
    wb.calculation.fullCalcOnLoad = True
    wb.save(out_path)


def build_summary_plots(
    nucleus_df: pd.DataFrame,
    image_df: pd.DataFrame,
    metrics: list[str],
    metric_labels: dict[str, str],
    group_order: list[tuple[int, str]],
    out_dir: Path,
    veh_dht_tests: "list[aggregate.VehDhtTestResult] | None" = None,
) -> None:
    """`veh_dht_tests` (pipeline.aggregate.welch_ttest_veh_vs_dht's own output)
    adds a VEH-vs-DHT significance bracket over each replicate's own VEH/DHT
    pair of columns, when both are present — every plot is written in two
    variants regardless (see `_save_stats_variants`), so this only controls
    whether there's anything for the "with stats" variant to show.
    """
    rng = np.random.default_rng(0)
    group_labels = [f"Rep{r}\n{t}" for r, t in group_order]
    x_positions = {g: i for i, g in enumerate(group_order)}
    # Width scales with the number of (replicate, treatment) columns — at the
    # original 2-3 replicates (4-6 columns) a fixed 7" was already generous,
    # but a fixed width crowds/overlaps the two-line "RepN\nTREATMENT" tick
    # labels and jittered per-nucleus scatter clouds once an assay has enough
    # replicates to reach 8-10+ columns (e.g. 5 replicates x 2 treatments).
    fig_width = max(7.0, 0.9 * len(group_order) + 1.0)
    test_by_rep_metric = {(t.replicate, t.metric): t for t in (veh_dht_tests or [])}

    for metric in metrics:
        fig, ax = plt.subplots(figsize=(fig_width, 5.5))
        for replicate, treatment in group_order:
            x0 = x_positions[(replicate, treatment)]
            nuc_vals = nucleus_df[
                (nucleus_df["replicate"] == replicate) & (nucleus_df["treatment"] == treatment)
            ][metric].dropna()
            img_vals = image_df[(image_df["replicate"] == replicate) & (image_df["treatment"] == treatment)][
                metric
            ].dropna()
            _draw_bar_with_dots(ax, rng, x0, nuc_vals, img_vals, OBSERVED_COLOR, width=0.6, dot_color="#111111")
        ax.set_xticks(range(len(group_order)))
        ax.set_xticklabels(group_labels)
        ax.set_ylabel(metric_labels[metric])

        brackets = []
        for replicate in {r for r, _ in group_order}:
            if (replicate, "VEH") not in x_positions or (replicate, "DHT") not in x_positions:
                continue
            test = test_by_rep_metric.get((replicate, metric))
            if test is None:
                continue
            brackets.append(
                (
                    x_positions[(replicate, "VEH")],
                    x_positions[(replicate, "DHT")],
                    aggregate.p_to_stars(test.p_value),
                    VEH_DHT_BRACKET_COLOR,
                )
            )
        artists, orig_ylim = _add_significance_brackets(ax, brackets)
        _save_stats_variants(fig, ax, artists, orig_ylim, out_dir, metric)
        plt.close(fig)


# Display-only relabelling for the three default MOC figures' treatment tick
# labels (moc.png, moc_obs_vs_random_VEH.png, moc_obs_vs_random_DHT.png): VEH
# reads as -DHT, DHT reads as +DHT, the paper convention. Nothing stored
# (data, CSVs, the workbook, build_treatment_order) ever uses these strings;
# a value that is neither VEH nor DHT falls back to its own raw name
# unchanged.
_PAPER_TREATMENT_DISPLAY = {"VEH": "-DHT", "DHT": "+DHT"}


def build_combined_replicate_plots(
    nucleus_df: pd.DataFrame,
    image_df: pd.DataFrame,
    metrics: list[str],
    metric_labels: dict[str, str],
    out_dir: Path,
    log_path,
    veh_dht_tests_pooled: "list[aggregate.VehDhtTestResult] | None" = None,
    color_dots_by_replicate: bool = False,
    png_only: bool = False,
    seed: int = 0,
) -> None:
    """This assay's own replicates overlaid into two columns (first treatment
    in VEH-before-DHT order = control/open/white bar, second = the pale
    Prism-blue treatment bar — the GraphPad/thesis grouped-bar look), mean +/-
    SEM bar computed over that treatment's images POOLED across replicates.
    Every nucleus is still its own dot: plain black by default (matching the
    thesis figures), or colour-coded by replicate with its own legend when
    `color_dots_by_replicate` is set (config.yaml's plots.color_dots_by_replicate;
    the pipeline's older diagnostic look). A visualization overlay, not a
    statistical pooling of the per-replicate result: the significance bracket
    drawn here (from `veh_dht_tests_pooled` —
    pipeline.aggregate.welch_ttest_veh_vs_dht_pooled, its OWN separate test
    over every replicate's images pooled together) never feeds back into or
    replaces the strictly-per-replicate VEH-vs-DHT testing shown on
    build_summary_plots's own figures or the XLSX stats sheet — those stay
    exactly as pipeline.aggregate.welch_ttest_veh_vs_dht reports them,
    unaffected by this function. Never crosses assays: `nucleus_df`/`image_df`
    are always one assay's own data, exactly as build_summary_plots receives.
    `png_only` is forwarded as-is to `_save_stats_variants`. MOC-only mode's
    call passes True (a single annotated PNG per metric, no SVG/_clean);
    --runFull passes False (the full four-file-per-metric set, unchanged).
    `seed` (config.yaml's own `seed`, not a literal 0) makes the per-nucleus
    dot jitter reproducible run to run, so a re-run's PNG is byte-identical.

    The "moc" metric specifically (moc.png, the metric this function always
    draws in default mode and one of several under --runFull) additionally
    gets the published-figure treatment this whole function otherwise
    already provides for every metric, minus a few details reserved for
    "moc" alone so every other --runFull metric's own look does not change:
    no legend (its two bars are already named by the x tick labels), a
    bare significance line with no end ticks, and VEH/DHT tick labels shown
    as -DHT/+DHT (display only, see _PAPER_TREATMENT_DISPLAY).

    `log_path` is where a metric in BOUNDED_UNIT_INTERVAL_METRICS gets a
    warning line if its own data forces it off the usual fixed [0, 1] axis
    (see _finish_axis_and_brackets); every other metric never touches it.
    """
    rng = np.random.default_rng(seed)
    treatments = build_treatment_order(nucleus_df)
    replicates = sorted(int(r) for r in nucleus_df["replicate"].dropna().unique())
    replicate_color = {r: REPLICATE_COLORS[i % len(REPLICATE_COLORS)] for i, r in enumerate(replicates)}
    x_positions = {t: i for i, t in enumerate(treatments)}
    role_by_treatment = {t: ("control" if i == 0 else "treatment") for i, t in enumerate(treatments)}
    test_by_metric = {t.metric: t for t in (veh_dht_tests_pooled or [])}

    out_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.family": "sans-serif", "font.sans-serif": THESIS_FONT_FAMILY}):
        for metric in metrics:
            is_moc = metric == "moc"
            fig, ax = plt.subplots(figsize=(7.5, 5.5))
            max_val_by_treatment: dict[str, float] = {}
            for treatment in treatments:
                x0 = x_positions[treatment]
                img_vals = image_df.loc[image_df["treatment"] == treatment, metric].dropna()
                nuc_vals = nucleus_df.loc[nucleus_df["treatment"] == treatment, metric].dropna()
                max_val_by_treatment[treatment] = _max_plotted_value(nuc_vals, img_vals)
                dot_colors = None
                if color_dots_by_replicate:
                    # nuc_vals.index guarantees exact row alignment (same
                    # source rows nuc_vals itself kept after its own dropna).
                    dot_colors = [replicate_color[r] for r in nucleus_df.loc[nuc_vals.index, "replicate"]]
                _draw_thesis_bar_with_dots(
                    ax, rng, x0, nuc_vals, img_vals, role_by_treatment[treatment], width=0.6, dot_colors=dot_colors
                )
                if color_dots_by_replicate:
                    # Proxy scatter per replicate, invisible (dots already
                    # drawn above), purely to seed one legend entry each.
                    for replicate in replicates:
                        rsel = (nucleus_df["replicate"] == replicate) & (nucleus_df["treatment"] == treatment)
                        if nucleus_df.loc[rsel, metric].notna().any():
                            ax.scatter([], [], color=replicate_color[replicate], label=f"Rep{replicate}")

            if color_dots_by_replicate:
                # One legend entry per replicate — placed BELOW the axes
                # (bbox_to_anchor y<0), not "best" — "best" picks whatever
                # empty corner it finds INSIDE the plot, usually right on
                # top of the low-value dots.
                handles, labels_ = ax.get_legend_handles_labels()
                by_label = dict(zip(labels_, handles))
                ax.legend(
                    by_label.values(), by_label.keys(), loc="upper center", bbox_to_anchor=(0.5, -0.14),
                    ncol=max(len(by_label), 1), fontsize=8, title="Replicate", title_fontsize=8, frameon=False,
                )
            elif not is_moc:
                legend_handles = [
                    plt.Rectangle(
                        (0, 0), 1, 1, facecolor=THESIS_CONTROL_FACE, edgecolor=THESIS_CONTROL_EDGE, label=treatments[0]
                    ),
                ]
                if len(treatments) > 1:
                    legend_handles.append(
                        plt.Rectangle(
                            (0, 0), 1, 1, facecolor=THESIS_TREATMENT_FACE, edgecolor=THESIS_TREATMENT_EDGE,
                            label=treatments[1],
                        )
                    )
                ax.legend(handles=legend_handles, fontsize=9, loc="best", frameon=False)
            # is_moc and not color_dots_by_replicate: no legend at all, its
            # two bars are already named by the x tick labels below.

            ax.set_xticks(range(len(treatments)))
            ax.set_xticklabels([_PAPER_TREATMENT_DISPLAY.get(t, t) for t in treatments] if is_moc else treatments)
            ax.set_ylabel("Manders Overlap Coefficient (MOC)" if is_moc else metric_labels[metric])

            overall_max = max(max_val_by_treatment.values(), default=0.0)
            brackets_with_tallest = []
            if "VEH" in x_positions and "DHT" in x_positions:
                test = test_by_metric.get(metric)
                if test is not None:
                    brackets_with_tallest.append(
                        (
                            x_positions["VEH"], x_positions["DHT"], aggregate.p_to_stars(test.p_value),
                            THESIS_BRACKET_COLOR, overall_max,
                        )
                    )
            _thesis_style_axes(ax)
            artists, orig_ylim = _finish_axis_and_brackets(
                ax, metric, overall_max, brackets_with_tallest, end_ticks=not is_moc,
                figure_name=str(out_dir / f"{metric}.png"), log_path=log_path,
            )
            _save_stats_variants(fig, ax, artists, orig_ylim, out_dir, metric, png_only=png_only)
            plt.close(fig)


# Half-column x-offset for the observed/randomized dot clouds within one
# (replicate, treatment) group — shared by both observed-vs-random plot
# builders below so their brackets and their _combined counterpart line up
# on the same convention.
_OBS_RAND_OFFSET = 0.18


def build_observed_vs_random_plots(
    rand_nucleus_df: pd.DataFrame,
    rand_image_df: pd.DataFrame,
    base_metrics: dict[str, tuple[str, str, str]],
    group_order: list[tuple[int, str]],
    out_dir: Path,
    obs_rand_tests: "list[aggregate.ObservedVsRandomTestResult] | None" = None,
) -> None:
    """One dot/jitter plot per null-tested metric (`base_metrics`: {name:
    (observed_col, null_col, label)}), showing the RANDOMIZED/chance
    null-mean and the OBSERVED value as two directly comparable series in
    the SAME group column — randomized (chance) slightly left-of-centre
    (muted grey — "this is the reference, not data"), observed slightly
    right-of-centre (steelblue, matching every other Step 4 plot's
    single-series colour) — control/chance-reference always drawn FIRST
    (left), observed second (right), per lab convention. The gap between
    them at a glance IS the "above random" signal. One significance
    bracket per group, spanning observed-vs-random within that same group
    (`obs_rand_tests` — pipeline.aggregate.paired_ttest_observed_vs_random,
    a PAIRED test since both values come from the same nucleus) — the
    bracket span is symmetric around each group's center so it stays
    correct regardless of which series is left/right. No VEH-vs-DHT
    comparison is drawn on these plots — that treatment comparison lives
    on build_summary_plots/build_combined_replicate_plots instead.
    """
    rng = np.random.default_rng(0)
    group_labels = [f"Rep{r}\n{t}" for r, t in group_order]
    x_positions = {g: i for i, g in enumerate(group_order)}
    fig_width = max(7.5, 1.1 * len(group_order) + 1.0)
    obs_rand_by_group_metric = {(t.replicate, t.treatment, t.metric): t for t in (obs_rand_tests or [])}

    out_dir.mkdir(parents=True, exist_ok=True)
    for base_name, (observed_col, null_col, label) in base_metrics.items():
        fig, ax = plt.subplots(figsize=(fig_width, 5.5))
        for replicate, treatment in group_order:
            x0 = x_positions[(replicate, treatment)]
            sel = (rand_nucleus_df["replicate"] == replicate) & (rand_nucleus_df["treatment"] == treatment)
            for col, offset, color, series_label in (
                (null_col, -_OBS_RAND_OFFSET, RANDOM_COLOR, "Randomized (chance)"),
                (observed_col, _OBS_RAND_OFFSET, OBSERVED_COLOR, "Observed"),
            ):
                vals = rand_nucleus_df.loc[sel, col].dropna()
                img_vals = rand_image_df[
                    (rand_image_df["replicate"] == replicate) & (rand_image_df["treatment"] == treatment)
                ][col].dropna()
                _draw_bar_with_dots(ax, rng, x0 + offset, vals, img_vals, color, width=2 * _OBS_RAND_OFFSET - 0.03)
        # Legend entries come from the bar patches (one per series, first
        # group only) rather than the scatter calls — _draw_bar_with_dots
        # doesn't take a `label`, so build proxy handles directly instead of
        # de-duplicating get_legend_handles_labels() as the other functions do.
        # Order matches the plot's left-to-right reading order (random first).
        legend_handles = [
            plt.Rectangle((0, 0), 1, 1, color=RANDOM_COLOR, alpha=0.55, label="Randomized (chance)"),
            plt.Rectangle((0, 0), 1, 1, color=OBSERVED_COLOR, alpha=0.55, label="Observed"),
        ]
        ax.legend(handles=legend_handles, fontsize=8, loc="best")

        ax.set_xticks(range(len(group_order)))
        ax.set_xticklabels(group_labels)
        ax.set_ylabel(label)

        brackets = []
        for replicate, treatment in group_order:
            x0 = x_positions[(replicate, treatment)]
            test = obs_rand_by_group_metric.get((replicate, treatment, base_name))
            if test is not None:
                brackets.append(
                    (x0 - _OBS_RAND_OFFSET, x0 + _OBS_RAND_OFFSET, aggregate.p_to_stars(test.p_value), OBS_RANDOM_BRACKET_COLOR)
                )
        artists, orig_ylim = _add_significance_brackets(ax, brackets)
        _save_stats_variants(fig, ax, artists, orig_ylim, out_dir, f"{base_name}_obs_vs_random")
        plt.close(fig)


def _paired_observed_vs_random_nucleus_rows(
    rand_nucleus_df: pd.DataFrame, observed_col: str, null_col: str, treatment: str
) -> pd.DataFrame:
    """One treatment's rows where both `observed_col` and `null_col` have a
    value, sorted by (replicate, image_num, nucleus_id) and re-indexed from
    0: row i's `observed_col` and row i's `null_col` are the same nucleus,
    by construction, every time this is called with the same inputs. A
    nucleus missing either value is dropped from both columns, never just
    one, so the two never end up different lengths for the same reason.

    build_observed_vs_random_combined_plots reads its per-nucleus dots
    through this, and so does _moc_rand_vs_observed_sheet_columns (the
    workbook's own "MOC random vs observed" sheet): one function, so the
    sheet can never drift from what the figure it mirrors actually plots.
    """
    sub = rand_nucleus_df.loc[rand_nucleus_df["treatment"] == treatment].dropna(subset=[observed_col, null_col])
    return sub.sort_values(["replicate", "image_num", "nucleus_id"], kind="stable").reset_index(drop=True)


def _draw_obs_vs_random_bar_pair(
    ax, rng, x0, rand_nucleus_df, rand_image_df, observed_col, null_col, treatment,
    color_dots_by_replicate, replicate_color, is_moc,
) -> float:
    """Draws one treatment's random+observed bar pair (white/pale-blue,
    black dots, SEM caps) at `x0`: the drawing
    build_observed_vs_random_combined_plots always did per treatment group,
    shared between its single multi-treatment figure (every metric but
    "moc") and moc's own one-figure-per-treatment split. Returns the
    tallest value actually plotted for this one pair, dots included (see
    _max_plotted_value), so the caller can decide the y axis and place the
    significance line without re-deriving it.
    """
    paired_rows = _paired_observed_vs_random_nucleus_rows(rand_nucleus_df, observed_col, null_col, treatment)
    tallest = 0.0
    for col, offset, marker, role, series_label in (
        (null_col, -_OBS_RAND_OFFSET, "^", "control", "Random"),
        (observed_col, _OBS_RAND_OFFSET, "o", "treatment", "Observed"),
    ):
        face = THESIS_CONTROL_FACE if role == "control" else THESIS_TREATMENT_FACE
        edge = THESIS_CONTROL_EDGE if role == "control" else THESIS_TREATMENT_EDGE
        img_vals = rand_image_df.loc[rand_image_df["treatment"] == treatment, col].dropna()
        vals = paired_rows[col].to_numpy(dtype=float)
        tallest = max(tallest, _max_plotted_value(vals, img_vals))
        if len(img_vals) > 0:
            mean = float(img_vals.mean())
            sem = float(img_vals.std(ddof=1) / np.sqrt(len(img_vals))) if len(img_vals) > 1 else 0.0
            ax.bar(
                x0 + offset, mean, width=2 * _OBS_RAND_OFFSET - 0.03, facecolor=face, edgecolor=edge,
                linewidth=1.0, zorder=1,
            )
            ax.errorbar(
                [x0 + offset], [mean], yerr=[sem], fmt="none", ecolor=THESIS_ERROR_COLOR, capsize=4,
                elinewidth=1.1, zorder=2,
            )
        if len(vals) == 0:
            continue
        jitter = rng.uniform(-0.1, 0.1, size=len(vals))
        if color_dots_by_replicate:
            dot_colors = [replicate_color[r] for r in paired_rows["replicate"]]
            ax.scatter(
                x0 + offset + jitter, vals, s=12, alpha=0.7, color=dot_colors, marker=marker, zorder=3,
            )
        else:
            # Plain circles for "moc": the bar/position already
            # distinguishes random from observed, a second cue (marker
            # shape) is redundant on the reference figure. Every other
            # metric keeps its own triangle=random/circle=observed split.
            dot_marker = "o" if is_moc else marker
            ax.scatter(
                x0 + offset + jitter, vals, s=13, alpha=0.85, color=THESIS_DOT_COLOR, marker=dot_marker,
                zorder=3, edgecolor="none",
            )
    return tallest


# The two default-mode MOC random-vs-observed figures
# (moc_obs_vs_random_VEH.png, _DHT.png) are built from the line profile
# exports' own handoff recipe now, the document those exports were
# actually built from, rather than from numbers reverse-engineered off
# the finished files (every earlier pass, fixed inches, fixed margins,
# a single SVG/PNG scale factor, was a measurement of the *result*, not
# the recipe itself, and each one only ever got closer, never exact).
# The axes box is no longer a fixed inch size at all: ax.set_box_aspect
# pins its own height-to-width ratio, and the figure is never
# tight_layout()'d, so nothing here reserves margins by guessing at
# label sizes in advance. Bar geometry moves from inches to a fraction
# of the axes width for the same reason, the axes' own physical size no
# longer being a fixed quantity: these are exactly what the previous
# pass's inch values (0.470in bars, a 0.220in gap, 0.315in end pads,
# out of a 1.79in axes) already worked out to, so the bars keep the
# same shape.
_MOC_BASE_FIG_W_IN = 3.2
_MOC_BASE_FIG_H_IN = 3.0
_MOC_BOX_ASPECT = 1.30

_MOC_BAR_W_FRAC = 0.2626
_MOC_BAR_GAP_FRAC = 0.1229
_MOC_END_PAD_FRAC = 0.1760

# Every stroke, font, and tick size below is its own literal, the
# absolute value on a 600-unit-tall canvas, taken directly from the
# handoff rather than solved fresh against our own content. The
# handoff expresses each of these as a base value times a scale factor
# S it solves so a panel's own canvas comes out 600 tall; the line
# profile exports themselves solve to S_ref = 3.0947, and that is what
# is held fixed here, not recomputed for us. Solving S fresh against
# our own content gives a different, larger number, because our y-axis
# label is longer than the line profiles' own "AU": doing so measured
# out to S = 3.3187, a stroke of 2.655, about 7 per cent heavier than
# the line profiles' own 2.47576 and the exact mismatch this recipe is
# meant to fix. The handoff's own 5.0 "data mark" stroke is for the
# coloured intensity traces the line profiles plot; it does not apply
# here, a bar chart's bar edges being structure, not a trace, and 5.0
# reads twice as heavy as the panel beside it.
_MOC_SVG_LINEWIDTH = 2.47576  # spines, y ticks, bar edges, sig line, legend swatch edges
_MOC_SVG_ERRORBAR_LINEWIDTH = 2.038861  # error bars, capthick
_MOC_SVG_LABEL_SIZE = 26.305  # y axis label, significance rating
_MOC_SVG_TICKLABEL_SIZE = 23.210
_MOC_SVG_LEGEND_TEXT_SIZE = 20.116
_MOC_SVG_TICK_LEN_PAD = 10.831  # y tick length, y tick pad, x tick pad: one shared value
_MOC_SVG_CAPSIZE = 2.6
_MOC_SVG_DOT_SIZE = 82.3  # matplotlib scatter `s`, points^2

# The PNG sibling is the same recipe rendered small, at the scale the
# line profile PNG exports themselves use: 1654px at 600dpi on a
# 198.48pt canvas (1654 * 72 / 600 = 198.48), so _MOC_U here plays the
# same role the line profiles' own recipe calls U, the ratio between
# their PNG and SVG canvas heights, not anything derived from our own
# solved figure size. Every point-valued quantity divides by 600 and
# multiplies by this ratio to move from the SVG's own scale to the
# PNG's; scatter dot size (an area) is squared. Written as a division
# from the SVG literal above rather than its own literal, so the two
# can never drift apart.
_MOC_U = 198.48 / 600.0
_MOC_LINEWIDTH = _MOC_SVG_LINEWIDTH * _MOC_U
_MOC_ERRORBAR_LINEWIDTH = _MOC_SVG_ERRORBAR_LINEWIDTH * _MOC_U
_MOC_LABEL_SIZE = _MOC_SVG_LABEL_SIZE * _MOC_U
_MOC_TICKLABEL_SIZE = _MOC_SVG_TICKLABEL_SIZE * _MOC_U
_MOC_TICK_LEN_PAD = _MOC_SVG_TICK_LEN_PAD * _MOC_U
_MOC_CAPSIZE = _MOC_SVG_CAPSIZE * _MOC_U
_MOC_DOT_SIZE = _MOC_SVG_DOT_SIZE * _MOC_U**2

_MOC_SVG_PAD_IN = 0.02
_MOC_PNG_PAD_IN = _MOC_SVG_PAD_IN * _MOC_U
_MOC_DPI = 600

# Where the x axis lands within the final saved frame, as a fraction
# down from the top: 0.8591, measured directly off the line profile
# exports themselves. A plain bbox_inches="tight" crops to the ink
# alone, and our own x axis carries only a short tick label, not the
# "Distance (pixel)" line the line profiles carry under theirs, so a
# tight crop puts our axis noticeably higher up the frame than theirs.
# _moc_framed_bbox takes the tight crop and extends its own bottom edge
# until the axes' own bottom lands at this fraction instead, so the two
# families' x axes line up once placed at the same height on the page.
_MOC_AXIS_FRAC = 0.8591

# The figure's own physical size (a multiple of _MOC_BASE_FIG_W_IN/H_IN,
# never any per-element point size, which all stay fixed throughout) is
# solved iteratively rather than computed in closed form: render, crop,
# read the actual saved canvas height back, and rescale until it lands
# within this many points of 600. It converges in two passes.
_MOC_SCALE_TOL_PT = 0.15

# The Random/Observed legend the two figures used to carry directly now
# lives in its own shared file (see build_moc_legend_figure): identical
# across MED1/RNAPOLII/PLA, so writing it once for the whole run rather
# than once per condition means there is never a chance of the wrong
# condition's copy ending up in an assembled figure. Same stroke and
# text sizes as the two figures above, tight-cropped to its own content
# with no frame extension, since it carries no axis of its own to align.
_MOC_LEGEND_HANDLELENGTH = 1.4
_MOC_LEGEND_HANDLEHEIGHT = 1.1


def _moc_framed_bbox(fig, ax, pad: float) -> Bbox:
    """The tight bbox around everything actually drawn, extended
    downward so the axes' own bottom edge lands at _MOC_AXIS_FRAC of
    the final frame height rather than wherever the tight crop's own
    bottom happens to fall. `pad` is in inches, the same pad_inches
    passed to savefig; `min(y0, bb.y0)` only ever extends the frame,
    never shrinks it below the tight crop itself, in case a given
    figure's own content already reaches further down than the target
    fraction would ask for.
    """
    fig.canvas.draw()
    bb = fig.get_tightbbox(fig.canvas.get_renderer()).padded(pad)
    ax_y0 = ax.get_window_extent().y0 / fig.dpi
    top = bb.y1
    y0 = top - (top - ax_y0) / _MOC_AXIS_FRAC
    return Bbox([[bb.x0, min(y0, bb.y0)], [bb.x1, bb.y1]])


def _build_moc_narrow_figure(
    rand_nucleus_df,
    rand_image_df,
    observed_col: str,
    null_col: str,
    treatment: str,
    out_dir: Path,
    stem: str,
    test,
    color_dots_by_replicate: bool,
    replicate_color: dict,
    log_path,
) -> "tuple[Path, tuple[int, int]]":
    """One of the two default-mode MOC random-vs-observed figures, built
    from the line profile exports' own handoff recipe: ax.set_box_aspect
    pins the axes box to a 1.30 height-to-width ratio rather than a
    fixed inch size, every stroke/font/tick constant below is its own
    literal rather than derived from any margin arithmetic of ours, and
    the figure is saved cropped tightly to whatever was actually drawn
    (see _moc_framed_bbox), never to a fixed canvas. There is nothing
    left here that a longer y-axis label or a wider tick label could
    overflow: the frame simply grows to fit it, unlike the fixed-inch
    canvas earlier passes used, which needed its own explicit overflow
    guard for exactly that reason.

    Every nucleus's own dot sits on the bar's own centre x, not jittered
    across the bar the way every other dot/bar figure in this module
    draws them: several nuclei sharing a similar value overlap into a
    solid stack of ink at that column, which is the intended reading of
    the reference figure, not a defect. There is no randomness left in
    this figure at all as a result, so it no longer takes an `rng`.

    No legend of its own at all (see build_moc_legend_figure, its
    shared, standalone replacement), matching the clean reference
    figures Nicholas supplied rather than _build_one_obs_vs_random_figure's
    own wider, thinner-lined, legend-inside look. Called only for "moc"
    with `png_only=True`, i.e. default mode; --runFull's own copy of
    moc_obs_vs_random_VEH.png/_DHT.png (and every other metric's own
    observed-vs-random figure) still goes through
    _build_one_obs_vs_random_figure exactly as before this function
    existed, so this look is default-mode only, never --runFull's.

    Writes "<stem>.png" (600 dpi) and "<stem>.svg", the same figure
    redrawn from scratch at the line profile PNG exports' own scale
    ratio (_MOC_U) rather than the SVG's own literal sizes, so the two
    files read as the same figure at two different physical scales, the
    SVG's own canvas landing at 600 units tall to sit beside
    lineprofile_*.svg at the same scale in the assembled document. No
    separate "_clean" variant, unlike --runFull's own figures.

    Both are saved transparent (figure and axes background alike),
    since these are placed directly over an Illustrator artboard, not
    viewed on their own white canvas. The two bars' own fills stay
    opaque regardless, since those come from THESIS_CONTROL_FACE and
    THESIS_TREATMENT_FACE, explicit colours on the bar artists
    themselves, not the background transparent=True clears.

    Returns (png_path, (width_px, height_px)) so the caller
    (build_observed_vs_random_combined_plots) can assert both treatments'
    own figures came out with identical pixel dimensions, since the two
    are meant to be read side by side. Confirmed empirically that this
    still holds under a tight-bbox crop: the y-axis label, always the
    widest element by a wide margin, is identical between VEH and DHT,
    so the crop's own width never actually moves with which tick label
    or how many significance stars a given treatment happens to draw.
    """
    paired_rows = _paired_observed_vs_random_nucleus_rows(rand_nucleus_df, observed_col, null_col, treatment)
    random_x0 = _MOC_END_PAD_FRAC + _MOC_BAR_W_FRAC / 2
    observed_x0 = _MOC_END_PAD_FRAC + _MOC_BAR_W_FRAC + _MOC_BAR_GAP_FRAC + _MOC_BAR_W_FRAC / 2

    def draw(unit_scale: float, fig_scale: float):
        """Draw the whole figure. `unit_scale` picks which absolute
        constants apply, 1.0 for the SVG's own literal values or _MOC_U
        for the PNG's; `fig_scale` is a multiple of _MOC_BASE_FIG_W_IN/H_IN,
        solved separately (see _moc_solve_fig_scale) and unrelated to
        unit_scale, since every stroke/font here stays a fixed absolute
        size throughout that solve, only the canvas around it growing.
        """
        lw = _MOC_SVG_LINEWIDTH * unit_scale
        eb_lw = _MOC_SVG_ERRORBAR_LINEWIDTH * unit_scale
        label_size = _MOC_SVG_LABEL_SIZE * unit_scale
        ticklabel_size = _MOC_SVG_TICKLABEL_SIZE * unit_scale
        tick_len_pad = _MOC_SVG_TICK_LEN_PAD * unit_scale
        capsize = _MOC_SVG_CAPSIZE * unit_scale
        dot_size = _MOC_SVG_DOT_SIZE * unit_scale**2

        fig = plt.figure(figsize=(_MOC_BASE_FIG_W_IN * fig_scale, _MOC_BASE_FIG_H_IN * fig_scale))
        ax = fig.add_subplot(111)
        ax.set_box_aspect(_MOC_BOX_ASPECT)

        tallest = 0.0
        for col, x0, role in ((null_col, random_x0, "control"), (observed_col, observed_x0, "treatment")):
            face = THESIS_CONTROL_FACE if role == "control" else THESIS_TREATMENT_FACE
            edge = THESIS_CONTROL_EDGE if role == "control" else THESIS_TREATMENT_EDGE
            img_vals = rand_image_df.loc[rand_image_df["treatment"] == treatment, col].dropna()
            vals = paired_rows[col].to_numpy(dtype=float)
            tallest = max(tallest, _max_plotted_value(vals, img_vals))
            if len(img_vals) > 0:
                mean = float(img_vals.mean())
                sem = float(img_vals.std(ddof=1) / np.sqrt(len(img_vals))) if len(img_vals) > 1 else 0.0
                ax.bar(
                    x0, mean, width=_MOC_BAR_W_FRAC, facecolor=face, edgecolor=edge, linewidth=lw, zorder=1,
                )
                ax.errorbar(
                    [x0], [mean], yerr=[sem], fmt="none", ecolor=THESIS_ERROR_COLOR,
                    capsize=capsize, elinewidth=eb_lw, capthick=eb_lw, zorder=2,
                )
            if len(vals) > 0:
                if color_dots_by_replicate:
                    dots = [replicate_color[r] for r in paired_rows["replicate"]]
                else:
                    dots = THESIS_DOT_COLOR
                ax.scatter(
                    np.full(len(vals), x0), vals, s=dot_size, alpha=0.85, color=dots,
                    marker="o", zorder=3, edgecolor="none",
                )

        ax.set_xlim(0.0, 1.0)

        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.spines["left"].set_color("black")
        ax.spines["bottom"].set_color("black")
        ax.spines["left"].set_linewidth(lw)
        ax.spines["bottom"].set_linewidth(lw)
        ax.tick_params(
            axis="y", colors="black", width=lw, length=tick_len_pad, pad=tick_len_pad,
            direction="out", labelsize=ticklabel_size,
        )
        ax.tick_params(axis="x", length=0, labelsize=ticklabel_size, pad=tick_len_pad)
        ax.grid(False)

        ax.set_xticks([(random_x0 + observed_x0) / 2])
        ax.set_xticklabels([_PAPER_TREATMENT_DISPLAY.get(treatment, treatment)])
        ax.set_ylabel("Manders Overlap Coefficient (MOC)", fontsize=label_size)

        stars = aggregate.p_to_stars(test.p_value) if test is not None else None
        brackets = [(random_x0, observed_x0, stars, THESIS_BRACKET_COLOR, tallest)] if stars is not None else []
        _finish_axis_and_brackets(
            ax, "moc", tallest, brackets, end_ticks=False, figure_name=str(out_dir / f"{stem}.png"),
            log_path=log_path, linewidth=lw, fontsize=label_size,
        )

        # The standard Random/Observed legend these two figures used to
        # carry directly now lives in its own shared file
        # (build_moc_legend_figure), written once for the whole run
        # rather than once per condition, so nothing is drawn here for
        # that case anymore. color_dots_by_replicate is a different,
        # config-opt-in legend (one entry per replicate, a count that
        # can genuinely differ run to run), so it keeps its own inline
        # legend rather than moving to the shared file.
        if color_dots_by_replicate:
            replicates_present = sorted(paired_rows["replicate"].unique())
            legend_handles = [
                plt.Line2D(
                    [], [], marker="o", linestyle="none", markerfacecolor=replicate_color[r],
                    markeredgecolor="none", markersize=(dot_size**0.5), label=f"Rep{r}",
                )
                for r in replicates_present
            ]
            ax.legend(handles=legend_handles, fontsize=ticklabel_size, frameon=False, loc="upper left")

        return fig, ax

    def solve_fig_scale() -> float:
        """The figure's own physical size, iterated until the saved SVG
        canvas comes out within _MOC_SCALE_TOL_PT of 600 units tall (see
        _MOC_SCALE_TOL_PT's own comment for why this has to be solved
        rather than computed directly). Renders to an in-memory buffer,
        never to disk, since only the very last iteration's own output
        is the one actually kept.
        """
        fig_scale = 3.0
        for _ in range(10):
            fig, ax = draw(1.0, fig_scale)
            buf = io.BytesIO()
            fig.savefig(
                buf, format="svg", bbox_inches=_moc_framed_bbox(fig, ax, _MOC_SVG_PAD_IN),
                pad_inches=0, transparent=True,
            )
            plt.close(fig)
            height = float(re.search(r'height="([\d.]+)pt"', buf.getvalue().decode()).group(1))
            if abs(height - 600.0) < _MOC_SCALE_TOL_PT:
                break
            fig_scale *= 600.0 / height
        return fig_scale

    fig_scale = solve_fig_scale()

    svg_fig, svg_ax = draw(1.0, fig_scale)
    svg_fig.savefig(
        out_dir / f"{stem}.svg", bbox_inches=_moc_framed_bbox(svg_fig, svg_ax, _MOC_SVG_PAD_IN),
        pad_inches=0, transparent=True,
    )
    plt.close(svg_fig)

    png_fig_scale = fig_scale * _MOC_U
    png_fig, png_ax = draw(_MOC_U, png_fig_scale)
    out_path = out_dir / f"{stem}.png"
    png_fig.savefig(
        out_path, dpi=_MOC_DPI, bbox_inches=_moc_framed_bbox(png_fig, png_ax, _MOC_PNG_PAD_IN),
        pad_inches=0, transparent=True,
    )
    plt.close(png_fig)
    with Image.open(out_path) as saved:
        size = saved.size

    return out_path, size


def build_moc_legend_figure(out_dir: Path, stem: str = "MOC legend") -> None:
    """The Random/Observed legend the two default-mode MOC figures
    (_build_moc_narrow_figure) used to carry directly, now its own small
    standalone figure instead: a bare canvas, no axes, just the legend
    itself, centered. Written once for the whole run (see
    pipeline.collect_results.collect_results, the only caller), not once
    per condition: the legend is identical for MED1, RNAPOLII, and PLA,
    so three identical copies under three different partner names would
    only invite the wrong one being placed when the figure is assembled.

    Same absolute stroke (_MOC_SVG_LINEWIDTH) and text (_MOC_SVG_LEGEND_TEXT_SIZE)
    sizes the two figures use, at the same PNG/SVG scale relationship
    (see _MOC_U), so the assembled figure reads exactly as it did when
    each figure carried its own copy of this legend. Unlike those two,
    this needs no frame extension: it carries no axis of its own to
    align to the line profile exports' own row, so a plain
    bbox_inches="tight" crop is already correct. Writes "<stem>.png"
    (600 dpi) and "<stem>.svg", both transparent, same as those two
    figures and for the same reason (placed over an Illustrator
    artboard); the swatches' own fills stay opaque regardless.
    """
    with plt.rc_context({"font.family": "sans-serif", "font.sans-serif": THESIS_FONT_FAMILY}):

        def render(unit_scale: float):
            fig = plt.figure(figsize=(3.0, 1.0))
            legend_handles = [
                plt.Rectangle(
                    (0, 0), 1, 1, facecolor=THESIS_CONTROL_FACE, edgecolor=THESIS_CONTROL_EDGE,
                    linewidth=_MOC_SVG_LINEWIDTH * unit_scale, label="Random",
                ),
                plt.Rectangle(
                    (0, 0), 1, 1, facecolor=THESIS_TREATMENT_FACE, edgecolor=THESIS_TREATMENT_EDGE,
                    linewidth=_MOC_SVG_LINEWIDTH * unit_scale, label="Observed",
                ),
            ]
            fig.legend(
                handles=legend_handles, loc="center", frameon=False,
                fontsize=_MOC_SVG_LEGEND_TEXT_SIZE * unit_scale,
                handlelength=_MOC_LEGEND_HANDLELENGTH, handleheight=_MOC_LEGEND_HANDLEHEIGHT,
            )
            return fig

        svg_fig = render(1.0)
        svg_fig.savefig(
            out_dir / f"{stem}.svg", bbox_inches="tight", pad_inches=_MOC_SVG_PAD_IN, transparent=True,
        )
        plt.close(svg_fig)

        png_fig = render(_MOC_U)
        png_fig.savefig(
            out_dir / f"{stem}.png", dpi=_MOC_DPI, bbox_inches="tight", pad_inches=_MOC_PNG_PAD_IN,
            transparent=True,
        )
        plt.close(png_fig)


def _build_one_obs_vs_random_figure(
    rand_nucleus_df, rand_image_df, figure_treatments, observed_col, null_col, label, base_name, is_moc,
    out_dir, stem, obs_rand_by_treatment, color_dots_by_replicate, replicate_color, replicates, rng,
    png_only, log_path,
) -> None:
    """One observed-vs-randomized figure: every treatment as its own group
    on a shared axes (every metric but "moc", `figure_treatments` is the
    full treatment list, unchanged from before this split existed), or
    exactly one treatment (moc's own split, one call per treatment from
    build_observed_vs_random_combined_plots, `figure_treatments` a
    single-item list). Everything from the bars/dots through the saved
    file is otherwise identical either way.
    """
    x_positions = {t: i for i, t in enumerate(figure_treatments)}
    fig, ax = plt.subplots(figsize=(8.0, 5.5) if len(figure_treatments) > 1 else (7.5, 5.5))
    max_val_by_treatment: dict[str, float] = {}
    for treatment in figure_treatments:
        x0 = x_positions[treatment]
        max_val_by_treatment[treatment] = _draw_obs_vs_random_bar_pair(
            ax, rng, x0, rand_nucleus_df, rand_image_df, observed_col, null_col, treatment,
            color_dots_by_replicate, replicate_color, is_moc,
        )

    if color_dots_by_replicate:
        # Rebuild replicate legend handles explicitly (per-point scatter
        # labels above aren't reliable for de-duplication): one proxy
        # circle marker per replicate that actually has data.
        for replicate in replicates:
            if (rand_nucleus_df["replicate"] == replicate).any():
                ax.scatter([], [], color=replicate_color[replicate], marker="o", label=f"Rep{replicate}")
        handles, labels_ = ax.get_legend_handles_labels()
        by_label = dict(zip(labels_, handles))
        ax.legend(
            by_label.values(), by_label.keys(), loc="upper center", bbox_to_anchor=(0.5, -0.14),
            ncol=max(len(by_label), 1), fontsize=8, title="Replicate (○ observed, △ randomized)",
            title_fontsize=7.5, frameon=False,
        )
    else:
        legend_handles = [
            plt.Rectangle((0, 0), 1, 1, facecolor=THESIS_CONTROL_FACE, edgecolor=THESIS_CONTROL_EDGE, label="Random"),
            plt.Rectangle((0, 0), 1, 1, facecolor=THESIS_TREATMENT_FACE, edgecolor=THESIS_TREATMENT_EDGE, label="Observed"),
        ]
        # Only "moc" moves the legend inside the axes at the upper left;
        # every other metric keeps its current "best" placement.
        ax.legend(handles=legend_handles, fontsize=9, loc="upper left" if is_moc else "best", frameon=False)

    ax.set_xticks(range(len(figure_treatments)))
    ax.set_xticklabels(
        [_PAPER_TREATMENT_DISPLAY.get(t, t) for t in figure_treatments] if is_moc else figure_treatments
    )
    ax.set_ylabel("Manders Overlap Coefficient (MOC)" if is_moc else label)

    overall_max = max(max_val_by_treatment.values(), default=0.0)
    brackets_with_tallest = []
    for treatment in figure_treatments:
        x0 = x_positions[treatment]
        test = obs_rand_by_treatment.get((treatment, base_name))
        if test is not None:
            brackets_with_tallest.append(
                (
                    x0 - _OBS_RAND_OFFSET, x0 + _OBS_RAND_OFFSET, aggregate.p_to_stars(test.p_value),
                    THESIS_BRACKET_COLOR, max_val_by_treatment[treatment],
                )
            )
    _thesis_style_axes(ax)
    artists, orig_ylim = _finish_axis_and_brackets(
        ax, base_name, overall_max, brackets_with_tallest, end_ticks=not is_moc,
        figure_name=str(out_dir / f"{stem}.png"), log_path=log_path,
    )
    _save_stats_variants(fig, ax, artists, orig_ylim, out_dir, stem, png_only=png_only)
    plt.close(fig)


def build_observed_vs_random_combined_plots(
    rand_nucleus_df: pd.DataFrame,
    rand_image_df: pd.DataFrame,
    base_metrics: dict[str, tuple[str, str, str]],
    out_dir: Path,
    log_path,
    obs_rand_tests_pooled: "list[aggregate.ObservedVsRandomTestResult] | None" = None,
    color_dots_by_replicate: bool = False,
    png_only: bool = False,
    seed: int = 0,
) -> None:
    """Same observed-vs-randomized overlay as build_observed_vs_random_plots,
    but this assay's own replicates pooled into one VEH/DHT pair of columns —
    the combined-replicate counterpart, matching build_combined_replicate_plots'
    own GraphPad/thesis grouped-bar look: randomized (chance) always the
    left/control/open bar, observed always the right/pale-blue bar. Every
    nucleus is still its own dot: plain black circles by default (matching
    the thesis figures; left/right position alone then distinguishes random
    vs. observed, same as the bars), or colour-coded by replicate (with
    triangle=randomized/circle=observed markers to keep both cues readable)
    when `color_dots_by_replicate` is set (config.yaml's
    plots.color_dots_by_replicate; the pipeline's older diagnostic look).
    `obs_rand_tests_pooled` (pipeline.aggregate.paired_ttest_observed_vs_random(...,
    pooled=True)) is this function's own separate pooled test — never a
    re-display of the per-replicate results build_observed_vs_random_plots
    shows. No VEH-vs-DHT comparison is drawn on these plots — that treatment
    comparison lives on build_summary_plots/build_combined_replicate_plots
    instead. `png_only` is forwarded as-is to `_save_stats_variants` for
    every metric but "moc" (see below for moc's own, different handling
    of this same flag); --runFull passes False, so those figures still
    get their own PNG/SVG/"_clean" set. `seed` (config.yaml's
    own `seed`, not a literal 0) makes the per-nucleus dot jitter
    reproducible run to run for every figure but the two default-mode
    MOC ones, which no longer jitter at all (see _build_moc_narrow_figure).
    `log_path` is where a metric in
    BOUNDED_UNIT_INTERVAL_METRICS gets a warning line if its own data
    forces it off the usual fixed [0, 1] axis (see
    _finish_axis_and_brackets).

    The "moc" metric is split into one figure per treatment,
    `<out_dir>/moc_obs_vs_random_<treatment>.png`, each holding only that
    treatment's own random/observed pair, rather than every treatment as
    its own group on one shared axes; every other metric keeps that
    original one-figure-with-every-treatment layout unchanged. Splitting
    is driven by build_treatment_order, never a hard-coded VEH/DHT
    assumption: a third treatment gets its own third figure, named with
    its own raw treatment string. moc's own figures additionally drop the
    triangle/circle marker distinction between random and observed, plain
    circles for both, since the bars and their left/right position already
    carry that distinction, and use a bare significance line with no end
    ticks. Every other metric keeps exactly its current look, unaffected,
    so --runFull's own diagnostic figures do not change beyond losing
    their titles and, for MOC/M1/M2/the overlap fractions specifically,
    the fixed [0, 1] axis. None of this touches `color_dots_by_replicate`,
    which keeps its own triangle/circle marker convention for every
    metric, "moc" included, exactly as before.

    `png_only` (default mode) additionally routes moc's own two figures
    through _build_moc_narrow_figure instead of
    _build_one_obs_vs_random_figure: a box-aspect axes rather than a
    fixed inch size, strokes matching the line profile exports' own
    weight, every nucleus's own dot on the bar's own centre x rather
    than jittered, and no legend of its own at all (see
    build_moc_legend_figure, its shared standalone replacement), matching
    the line-profile exports' own recipe rather than the
    wider/thinner/jittered/legend-inside look every other figure in this
    module (including --runFull's own copy of these same two filenames)
    keeps. _build_moc_narrow_figure always writes both a PNG and an SVG
    of its own figure (no "_clean" variant), regardless of `png_only`'s
    own name, so the default-mode figures can be imported into Prism as
    a vector file, not just viewed as a flat image; the SVG is redrawn
    at its own larger scale rather than saved from the same draw pass as
    the PNG, see _MOC_U. Both treatments' own figures are asserted to
    come out with identical pixel dimensions once both are written,
    since they are meant to be read side by side; a mismatch raises
    rather than shipping two figures that do not
    actually line up.
    """
    rng = np.random.default_rng(seed)
    treatments = build_treatment_order(rand_nucleus_df)
    replicates = sorted(int(r) for r in rand_nucleus_df["replicate"].dropna().unique())
    replicate_color = {r: REPLICATE_COLORS[i % len(REPLICATE_COLORS)] for i, r in enumerate(replicates)}
    obs_rand_by_treatment = {(t.treatment, t.metric): t for t in (obs_rand_tests_pooled or [])}

    out_dir.mkdir(parents=True, exist_ok=True)
    with plt.rc_context({"font.family": "sans-serif", "font.sans-serif": THESIS_FONT_FAMILY}):
        for base_name, (observed_col, null_col, label) in base_metrics.items():
            is_moc = base_name == "moc"
            if is_moc and png_only:
                moc_sizes: "list[tuple[str, tuple[int, int]]]" = []
                for treatment in treatments:
                    stem = f"{base_name}_obs_vs_random_{treatment}"
                    _, size = _build_moc_narrow_figure(
                        rand_nucleus_df, rand_image_df, observed_col, null_col, treatment, out_dir, stem,
                        obs_rand_by_treatment.get((treatment, base_name)), color_dots_by_replicate,
                        replicate_color, log_path,
                    )
                    moc_sizes.append((stem, size))
                first_stem, first_size = moc_sizes[0]
                for stem, size in moc_sizes[1:]:
                    if size != first_size:
                        raise RuntimeError(
                            f"{stem}.png came out {size[0]}x{size[1]}px, but {first_stem}.png came out "
                            f"{first_size[0]}x{first_size[1]}px; the two default-mode MOC figures must "
                            "have identical pixel dimensions, they are meant to be read side by side"
                        )
            elif is_moc:
                for treatment in treatments:
                    _build_one_obs_vs_random_figure(
                        rand_nucleus_df, rand_image_df, [treatment], observed_col, null_col, label,
                        base_name, is_moc, out_dir, f"{base_name}_obs_vs_random_{treatment}",
                        obs_rand_by_treatment, color_dots_by_replicate, replicate_color, replicates,
                        rng, png_only, log_path,
                    )
            else:
                _build_one_obs_vs_random_figure(
                    rand_nucleus_df, rand_image_df, treatments, observed_col, null_col, label,
                    base_name, is_moc, out_dir, f"{base_name}_obs_vs_random",
                    obs_rand_by_treatment, color_dots_by_replicate, replicate_color, replicates,
                    rng, png_only, log_path,
                )


def _moc_rand_vs_observed_sheet_columns(rand_nucleus_df: pd.DataFrame) -> "dict[str, np.ndarray]":
    """The workbook's "MOC random vs observed" sheet content: VEH and DHT,
    each split into its random and observed column, read through the exact
    same _paired_observed_vs_random_nucleus_rows call
    build_observed_vs_random_combined_plots makes for the "moc" figures, so
    this can never disagree with what moc_obs_vs_random_VEH.png and
    _DHT.png plot. One table for both figures; splitting the figure did
    not split the sheet.
    """
    columns: "dict[str, np.ndarray]" = {}
    for treatment in ("VEH", "DHT"):
        paired = _paired_observed_vs_random_nucleus_rows(
            rand_nucleus_df, "moc_observed", "moc_null_mean", treatment
        )
        columns[f"{treatment} random"] = paired["moc_null_mean"].to_numpy(dtype=float)
        columns[f"{treatment} observed"] = paired["moc_observed"].to_numpy(dtype=float)
    return columns


def _aggregate_one_variant(
    config: dict, run_dir: Path, log_path: Path, assay_name: str, variant: foci_source.FociSourceVariant
) -> "Path | None":
    """Everything run_step4 produces for ONE foci-source combination — reads
    that combination's own step3_coloc[_<label>]/ and step3_randomization[_<label>]/,
    writes its own step4_summary[_<label>]/ and graphs[_<label>]/. Identical
    logic to what this module has always run; only the paths are now
    combination-scoped (see pipeline/foci_source.FociSourceVariant.step_dir).
    Returns None (after logging) when Step 3 produced zero nuclei — e.g. every
    image was skipped at Step 2 for missing overlay exports — so a multi-assay
    run.py invocation finishes the assays that do have data.
    """
    coloc_csv = variant.step_dir(run_dir, "step3_coloc") / "colocalization_per_nucleus.csv"
    if not coloc_csv.exists():
        raise FileNotFoundError(
            f"Step 3 output not found at {coloc_csv} — run step3_colocalization.py first."
        )
    try:
        nucleus_df = pd.read_csv(coloc_csv, encoding="utf-8")
    except pd.errors.EmptyDataError:  # 0-nuclei runs write a fully empty CSV
        nucleus_df = pd.DataFrame()
    if len(nucleus_df) == 0:
        logging_utils.append_log_line(
            log_path,
            f"SKIPPED step4 for this assay — {coloc_csv} has no nuclei (every image was "
            "likely skipped upstream at Step 2; see step2_ingest_foci.py's log lines, "
            "e.g. missing overlay exports); no workbook or figures produced",
        )
        return None
    red_label = nucleus_df["red_channel_label"].iloc[0]

    step_dir = variant.step_dir(run_dir, "step4_summary")
    step_dir.mkdir(parents=True, exist_ok=True)
    run_full = bool(config["run"]["full"])
    seed = int(config["seed"])
    # graphs/per_assay/ holds only --runFull-only figures, not created at all
    # in default mode, so a MOC-only run never leaves behind an empty
    # directory. graphs/combined_replicates/ always exists: it holds the two
    # split MOC random-vs-observed figures default mode itself writes (once
    # step3_randomization has run); moc.png itself is --runFull only now.
    graphs_dir = variant.step_dir(run_dir, "graphs") / "per_assay"
    if run_full:
        graphs_dir.mkdir(parents=True, exist_ok=True)
    combined_rep_dir = variant.step_dir(run_dir, "graphs") / "combined_replicates"
    combined_rep_dir.mkdir(parents=True, exist_ok=True)

    group_order = build_group_order(nucleus_df)
    metric_labels = build_metric_labels(red_label)
    color_dots_by_replicate = bool(config.get("plots", {}).get("color_dots_by_replicate", False))
    active_metrics = aggregate.KEY_METRICS if run_full else MOC_ONLY_METRICS

    image_df = aggregate.aggregate_per_image(nucleus_df, metrics=active_metrics)
    test_results = aggregate.welch_ttest_veh_vs_dht(image_df, metrics=active_metrics)

    # Default mode writes no figure of its own metric set here at all; only
    # the two split MOC random-vs-observed figures, built later in this
    # function once step3_randomization's own data is available. Every
    # figure in this block, per-replicate summary plots, moc.png's own
    # combined-replicate bar chart, both randomization-derived plot
    # families, and the randomization-side combined-replicate plot, is
    # diagnostic and only runs under --runFull.
    if run_full:
        test_results_pooled = aggregate.welch_ttest_veh_vs_dht_pooled(image_df, metrics=active_metrics)
        build_summary_plots(
            nucleus_df, image_df, active_metrics, metric_labels, group_order, graphs_dir, test_results
        )
        logging_utils.append_log_line(
            log_path,
            f"wrote {len(active_metrics)} summary plots (.png/.svg + _clean variants) to {graphs_dir}",
        )
        build_combined_replicate_plots(
            nucleus_df, image_df, active_metrics, metric_labels, combined_rep_dir, log_path, test_results_pooled,
            color_dots_by_replicate=color_dots_by_replicate, png_only=False, seed=seed,
        )
        logging_utils.append_log_line(
            log_path,
            f"wrote {len(active_metrics)} combined-replicate plot(s) to {combined_rep_dir} "
            "(.png/.svg + _clean variants)",
        )

    # utf-8-sig (a BOM), not plain utf-8: these two CSVs are meant to be opened
    # directly in Excel, and Excel on Windows otherwise reads a .csv in the
    # system codepage rather than UTF-8, rendering non-ASCII metric labels
    # (µm, etc.) as mojibake. The BOM is invisible to pandas/Python/Mac Excel.
    image_df.to_csv(step_dir / "per_image_summary.csv", index=False, encoding="utf-8-sig")
    group_df = aggregate.aggregate_per_group(nucleus_df, image_df, metrics=active_metrics)
    group_df.to_csv(step_dir / "per_group_summary.csv", index=False, encoding="utf-8-sig")

    # Fed to build_workbook below, once this whole block is done: either the
    # per-nucleus arrays for the workbook's own "MOC random vs observed"
    # sheet, or a message explaining why they are not available this run.
    rand_sheet_columns: "dict[str, np.ndarray] | None" = None
    rand_sheet_missing_message: "str | None" = None

    rand_csv = variant.step_dir(run_dir, "step3_randomization") / "randomization_per_nucleus.csv"
    if rand_csv.exists():
        rand_df = pd.read_csv(rand_csv, encoding="utf-8")
        if len(rand_df) == 0:
            rand_sheet_missing_message = (
                f"{rand_csv} exists but has zero rows. This sheet is normally the per-nucleus MOC "
                "values (VEH/DHT, random vs observed, replicates combined) behind "
                "graphs/combined_replicates/moc_obs_vs_random_VEH.png and _DHT.png."
            )
            logging_utils.append_log_line(
                log_path,
                f"{rand_csv} has zero rows, skipping randomization graphs "
                "(including the moc_obs_vs_random_<treatment>.png figures) and the workbook's "
                "MOC random vs observed sheet, which explains this instead of holding values",
            )
        elif not run_full:
            # Default mode's second and third figures, one per treatment:
            # MOC observed against its own randomized null, replicates
            # combined. This is the same 10,000-draw comparison
            # step3_randomization.py --all already computed; we are only
            # choosing to plot it here. Everything else in this branch
            # (enrichment/z plots, the per-replicate observed-vs-random
            # view) stays behind --runFull.
            moc_base_metrics = {"moc": RANDOMIZATION_BASE_METRICS["moc"]}
            moc_base_cols = list(moc_base_metrics["moc"][:2])
            rand_image_df = aggregate.aggregate_per_image(rand_df, metrics=moc_base_cols)
            obs_rand_col_pairs = {"moc": moc_base_metrics["moc"][:2]}
            obs_rand_tests_pooled = aggregate.paired_ttest_observed_vs_random(
                rand_df, obs_rand_col_pairs, pooled=True
            )
            build_observed_vs_random_combined_plots(
                rand_df, rand_image_df, moc_base_metrics, combined_rep_dir, log_path, obs_rand_tests_pooled,
                color_dots_by_replicate=color_dots_by_replicate, png_only=True, seed=seed,
            )
            rand_sheet_columns = _moc_rand_vs_observed_sheet_columns(rand_df)
            n_moc_treatments = len(build_treatment_order(rand_df))
            logging_utils.append_log_line(
                log_path,
                f"wrote {n_moc_treatments} combined-replicate observed-vs-randomized plot(s), one per "
                f"treatment (moc_obs_vs_random_<treatment>.png/.svg), to {combined_rep_dir}; "
                "skipping randomization enrichment/z-score plots and the "
                "per-replicate observed-vs-randomized view, pass --runFull for these; "
                "the same per-nucleus values are now also on the workbook's first sheet",
            )
        else:
            rand_group_order = build_group_order(rand_df)
            rand_labels = {
                k: tmpl.format(partner=red_label) for k, tmpl in RANDOMIZATION_METRIC_LABEL_TEMPLATES.items()
            }
            active_rand_metrics = RANDOMIZATION_METRICS
            active_rand_base_metrics = RANDOMIZATION_BASE_METRICS
            # Every enrichment/z column PLUS every base observed/null-mean
            # column (RANDOMIZATION_BASE_METRICS) in one image-level
            # aggregate, build_observed_vs_random_plots' mean±SEM bars need
            # the base columns' own per-image means, not just the derived
            # enrichment/z ones the existing plots already used this for.
            base_cols = [c for pair in active_rand_base_metrics.values() for c in pair[:2]]
            rand_image_df = aggregate.aggregate_per_image(rand_df, metrics=active_rand_metrics + base_cols)
            rand_test_results = aggregate.welch_ttest_veh_vs_dht(rand_image_df, metrics=active_rand_metrics)
            rand_test_results_pooled = aggregate.welch_ttest_veh_vs_dht_pooled(
                rand_image_df, metrics=active_rand_metrics
            )
            build_summary_plots(
                rand_df,
                rand_image_df,
                active_rand_metrics,
                rand_labels,
                rand_group_order,
                graphs_dir,
                rand_test_results,
            )
            logging_utils.append_log_line(
                log_path,
                f"wrote {len(active_rand_metrics)} randomization enrichment/z-score plot(s) to {graphs_dir}",
            )

            build_combined_replicate_plots(
                rand_df, rand_image_df, active_rand_metrics, rand_labels, combined_rep_dir, log_path,
                rand_test_results_pooled,
                color_dots_by_replicate=color_dots_by_replicate, png_only=not run_full, seed=seed,
            )
            logging_utils.append_log_line(
                log_path,
                f"wrote {len(active_rand_metrics)} combined-replicate randomization plot(s) to {combined_rep_dir}",
            )

            # Observed-vs-randomized overlay: the raw <metric>_observed vs
            # <metric>_null_mean pair for the same six null-tested metrics,
            # plotted as two directly-comparable dot clouds (not the
            # enrichment/z ratio the plots above already summarize
            # numerically) — see build_observed_vs_random_plots. Only the
            # obs-vs-chance comparison is drawn here; VEH-vs-DHT is not
            # (that comparison lives on build_summary_plots/
            # build_combined_replicate_plots instead).
            obs_rand_col_pairs = {
                base_name: (observed_col, null_col)
                for base_name, (observed_col, null_col, _) in active_rand_base_metrics.items()
            }
            obs_rand_tests = aggregate.paired_ttest_observed_vs_random(rand_df, obs_rand_col_pairs, pooled=False)
            obs_rand_tests_pooled = aggregate.paired_ttest_observed_vs_random(
                rand_df, obs_rand_col_pairs, pooled=True
            )
            build_observed_vs_random_plots(
                rand_df,
                rand_image_df,
                active_rand_base_metrics,
                rand_group_order,
                graphs_dir,
                obs_rand_tests,
            )
            build_observed_vs_random_combined_plots(
                rand_df,
                rand_image_df,
                active_rand_base_metrics,
                combined_rep_dir,
                log_path,
                obs_rand_tests_pooled,
                color_dots_by_replicate=color_dots_by_replicate,
                seed=seed,
            )
            rand_sheet_columns = _moc_rand_vs_observed_sheet_columns(rand_df)
            n_moc_treatments = len(build_treatment_order(rand_df))
            n_combined_files = (len(active_rand_base_metrics) - 1) + n_moc_treatments
            logging_utils.append_log_line(
                log_path,
                f"wrote {len(active_rand_base_metrics)} observed-vs-randomized overlay plots "
                f"(per-assay, .png/.svg + _clean variants) to {graphs_dir}, and {n_combined_files} to "
                f"{combined_rep_dir} (combined-replicate, .png/.svg + _clean variants; moc split into "
                f"{n_moc_treatments} one-per-treatment); the moc pair (VEH/DHT) is now also on the "
                "workbook's first sheet",
            )
    else:
        rand_sheet_missing_message = (
            f"Randomization did not run for this condition (looked for {rand_csv}, not found). "
            "This sheet is normally the per-nucleus MOC values (VEH/DHT, random vs observed, "
            "replicates combined) behind graphs/combined_replicates/moc_obs_vs_random_VEH.png "
            "and _DHT.png."
        )
        skip_msg = f"no {rand_csv} found, skipping randomization enrichment/z-score graphs (optional)"
        if not run_full:
            skip_msg += (
                " and the moc_obs_vs_random_<treatment>.png figures (the second and third "
                "default-mode figures); this run has only moc.png"
            )
        skip_msg += "; the workbook's MOC random vs observed sheet explains this instead of holding values"
        logging_utils.append_log_line(log_path, skip_msg)

    xlsx_path = step_dir / f"{assay_name}_colocalization_summary.xlsx"
    build_workbook(
        nucleus_df,
        test_results,
        xlsx_path,
        metrics=active_metrics,
        rand_sheet_columns=rand_sheet_columns,
        rand_sheet_missing_message=rand_sheet_missing_message,
    )
    logging_utils.append_log_line(log_path, f"wrote {xlsx_path}")

    return step_dir


def run_step4(config: dict, run_dir: Path, log_path: Path) -> list[Path]:
    manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"
    assay_name = pd.read_csv(manifest_path, encoding="utf-8")["assay"].iloc[0]
    variants = foci_source.resolve_variants(config["foci_source"])

    with logging_utils.timed_step(log_path, "step4_aggregate"):
        step_dirs = [
            step_dir
            for variant in variants
            if (step_dir := _aggregate_one_variant(config, run_dir, log_path, assay_name, variant))
            is not None
        ]

    return step_dirs


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument("--run-dir", required=True)
    parser.add_argument(
        "--run-full",
        action="store_true",
        default=False,
        help="Aggregate/plot/export every colocalization metric instead of only MOC. "
        "Normally passed by run.py; falls back to config.yaml's run.full when invoked "
        "standalone.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    config["run"]["full"] = args.run_full or bool(config["run"]["full"])
    seed = int(config["seed"])
    logging_utils.set_global_seed(seed)

    run_dir = Path(args.run_dir)
    log_path = run_dir / "run_log.txt"
    if not log_path.exists():
        log_path = logging_utils.start_run_log(run_dir, config, seed)

    step_dirs = run_step4(config, run_dir, log_path)
    print()
    for step_dir in step_dirs:
        print(f"Step 4 output: {step_dir}")
    print(f"\nrun_dir={run_dir}")


if __name__ == "__main__":
    main()
