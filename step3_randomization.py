#!/usr/bin/env python3
"""Step 3b — Monte Carlo randomization null test for GFP/red-channel-partner foci
colocalization.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

For every nucleus processed, red-channel-partner (MED1/RNAPOLII/PLA) foci are held
fixed and GFP foci are repeatedly re-randomized within that nucleus's own selected-
ROI mask (config["randomization"]; see pipeline/randomization.py for the exact
method) to build a per-nucleus chance distribution for object overlap, the Manders'
Overlap Coefficient (MOC), and the red->green nearest-neighbour readout — each
compared against its observed value as a z-score, an empirical p-value, and an
enrichment ratio. Every nucleus also gets a Costes' block-scramble null (same
module) for Pearson's r, M1, and M2 — a complementary test of the intensity
correlation itself, addressing the "isn't this just because GFP is everywhere"
question when GFP foci greatly outnumber the red-channel partner's. Writes:
  - randomization_per_nucleus.csv: every null-tested statistic (object overlap,
    MOC, NN, Costes) plus the observed M1/M2/MOC/Pearson and descriptive
    green->red / red->red nearest-neighbour distances, traceable to
    sample_id/nucleus_id/replicate/treatment.
  - histograms/{sample_id}_n{id}_{metric}_null_hist.png: the null distribution
    with the observed value marked, for every nucleus this invocation actually
    processes (matching the stats table 1:1), except nuclei flagged for having
    no foci in one/both channels — see NO_FOCI_FLAGS below.
  - ccf/{sample_id}_n{id}_van_steensel_ccf.png: the Van Steensel cross-correlation
    function (pipeline/van_steensel.py) — a chromatic/registration sanity check,
    not a colocalization statistic — for that same nucleus set.

Reads step1_nuclei/sample_manifest.csv and step2_foci/masks/ (same inputs as
step3_colocalization.py) directly — this step does not require step3_coloc/ to
have run first UNLESS the default representative-nucleus preview subset is used,
which reuses pipeline.figure_panel.select_representative_nuclei against Step 3's
own colocalization_per_nucleus.csv (the same selection build_representative_panels.py
uses) to choose which nucleus is "representative" per group.

Runs once per foci-source combination Step 2 produced (config.yaml's
foci_source; see pipeline/foci_source.resolve_variants), each reading that
combination's own step2_foci[_<label>]/masks/ and writing its own
step3_randomization[_<label>]/ — with both channels at the default "cellsens"
there's exactly one combination and every path is identical to before this
feature existed. The which-images/which-nuclei selection (--sample-id/--all/
representative-preview) is the same across every combination in one
invocation; only the foci masks fed into the null test differ per combination.

CLI mirrors validate_cellsens_ingest.py: with no flags, processes one
representative nucleus per (replicate, treatment) group (a fast preview,
used only to pick --sample-id/--all's default image subset — see
representative_nuclei() below); --sample-id (repeatable) processes every
nucleus in specific image(s); --all processes every nucleus in the run.
Histograms and CCF plots are generated for every nucleus actually processed
by this invocation, not just a representative subset — the per-nucleus
numeric stats (z/p/enrichment) were always computed for every nucleus; this
just makes the visual companion match that same coverage.

MOC-only by default (config.yaml's run.full: false, or run.py's own default):
Costes' randomization and the Van Steensel CCF are not run at all (real
compute/disk savings), the filmstrip viewer asset is not built, and only the
"moc" family of columns is written to randomization_per_nucleus.csv, dropping
obj_overlap/m1_object/m2_object/centroid_overlap/nn_mean_um/nn_within_frac and
the base M1/M2/pearson_r/nn_*_mean_um columns. `run_nucleus_randomization`
itself still runs its one shared Monte Carlo draw loop exactly as always —
object overlap, MOC, M1, and M2's null distributions are numerically
inseparable at that level (same per-draw placement), so this flag decides only
which of the already-computed results get written, never how MOC's own
numbers are computed. `--run-full` (normally passed by run.py) restores every
column, plot, and file exactly as before this flag existed.

Parallel execution (--n-workers, or config["randomization"]["n_workers"]): work is
split one IMAGE per task (not one nucleus per task), so each worker loads that
image's raw TIFF exactly once and reuses it across every one of that image's
nuclei — the same "load once, reuse" discipline the single-worker path already
had. Seeding is fully deterministic regardless of worker count: one root
numpy.random.SeedSequence is spawned once per image (in sorted sample_id order),
and each worker spawns its own per-nucleus (sorted nucleus_id order) and
per-purpose (object/centroid randomization vs Costes) child seeds from there —
so the exact same seed always lands on the exact same nucleus's exact same
randomization, whether this runs with 1 worker or 12. Every worker process sets
OMP_NUM_THREADS=1 (etc., see the very top of this file) so N worker processes
don't each also try to run a multi-threaded BLAS underneath, oversubscribing the
machine. Checkpointed per image (step3_randomization/_partial/<sample_id>.csv) —
re-running the same --run-dir/--sample-id selection skips images already done.
"""

from __future__ import annotations

import os

# Must happen before numpy (or anything importing numpy) loads anywhere in this
# process, including in every worker process spawned below — each worker's own
# BLAS/OpenMP would otherwise default to using many threads (this machine's
# OpenBLAS defaults to 16), and n_workers processes x many BLAS threads each
# vastly oversubscribes even a large multi-core machine. setdefault so an
# operator's own shell environment can still override this deliberately.
for _env_var in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_env_var, "1")

import argparse  # noqa: E402
import base64  # noqa: E402
import io  # noqa: E402
import json  # noqa: E402
import time  # noqa: E402
from concurrent.futures import ProcessPoolExecutor, as_completed  # noqa: E402
from dataclasses import dataclass  # noqa: E402
from pathlib import Path  # noqa: E402

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import tifffile  # noqa: E402
from matplotlib.path import Path as MplPath  # noqa: E402
from PIL import Image  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402
from skimage import measure  # noqa: E402

from pipeline import config as config_mod  # noqa: E402
from pipeline import figure_panel  # noqa: E402
from pipeline import foci_source  # noqa: E402
from pipeline import io_utils  # noqa: E402
from pipeline import logging_utils  # noqa: E402
from pipeline import randomization  # noqa: E402
from pipeline import van_steensel  # noqa: E402
from pipeline import viz  # noqa: E402

HERE = Path(__file__).resolve().parent

# (prefix, NullStats attribute, plot label, higher_is_more_colocalized) for every
# null-tested metric written to the per-nucleus CSV and eligible for a histogram.
# The direction flag must match how pipeline.randomization._null_stats computed
# this same metric's p-value/enrichment — it decides which tail of the null
# histogram the plot shades as "as extreme as observed" (see save_null_histogram).
NULL_TESTED_METRICS = [
    (
        "obj_overlap",
        "object_overlap",
        "Object overlap (fraction of GFP foci colocalized)",
        True,
    ),
    ("moc", "moc", "Manders' Overlap Coefficient (MOC)", True),
    (
        "m1_object",
        "m1",
        "Manders' M1 (object-translation null)",
        True,
    ),
    (
        "m2_object",
        "m2",
        "Manders' M2 (object-translation null)",
        True,
    ),
    (
        "centroid_overlap",
        "centroid_overlap",
        "Centroid overlap (fraction of red within distance_threshold)",
        True,
    ),
    (
        "nn_mean_um",
        "nn_mean_um",
        "Red->green nearest-neighbour mean distance (um)",
        False,  # lower distance = more colocalized
    ),
    (
        "nn_within_frac",
        "nn_within_threshold_fraction",
        "Red->green NN within nn_threshold (fraction)",
        True,
    ),
]


def _null_stats_row(prefix: str, stats: randomization.NullStats | None) -> dict:
    if stats is None:
        return {
            f"{prefix}_observed": float("nan"),
            f"{prefix}_null_mean": float("nan"),
            f"{prefix}_null_sd": float("nan"),
            f"{prefix}_z": float("nan"),
            f"{prefix}_p": float("nan"),
            f"{prefix}_enrichment": float("nan"),
        }
    return {
        f"{prefix}_observed": stats.observed,
        f"{prefix}_null_mean": stats.null_mean,
        f"{prefix}_null_sd": stats.null_sd,
        f"{prefix}_z": stats.z_score,
        f"{prefix}_p": stats.p_value,
        f"{prefix}_enrichment": stats.enrichment,
    }


def _forced_overlap_row(
    result: "randomization.NucleusRandomizationResult", flag_threshold: float
) -> dict:
    """Per-nucleus breakdown of how often reject_object_overlap's non-overlap
    assumption couldn't be honored: n_forced_overlaps (raw total events) is
    already on `result`; here we derive the fraction of DRAWS affected and the
    mean events per draw, and flag nuclei where that fraction exceeds
    randomization.forced_overlap_flag_threshold — purely informational, does
    not blank any other column (see config.yaml's randomization block).
    """
    n = result.n_randomizations
    if not n:
        return {
            "n_draws_with_forced_overlap": float("nan"),
            "frac_draws_with_forced_overlap": float("nan"),
            "mean_forced_overlaps_per_draw": float("nan"),
            "forced_overlap_flag": False,
        }
    frac = result.n_draws_with_forced_overlap / n
    return {
        "n_draws_with_forced_overlap": result.n_draws_with_forced_overlap,
        "frac_draws_with_forced_overlap": frac,
        "mean_forced_overlaps_per_draw": result.n_forced_overlaps / n,
        "forced_overlap_flag": bool(frac > flag_threshold),
    }


def _costes_row(prefix: str, stats: randomization.CostesResult | None) -> dict:
    if stats is None:
        return {
            f"{prefix}_costes_observed": float("nan"),
            f"{prefix}_costes_null_mean": float("nan"),
            f"{prefix}_costes_null_sd": float("nan"),
            f"{prefix}_costes_z": float("nan"),
            f"{prefix}_costes_p": float("nan"),
            f"{prefix}_costes_significant": False,
        }
    return {
        f"{prefix}_costes_observed": stats.observed,
        f"{prefix}_costes_null_mean": stats.null_mean,
        f"{prefix}_costes_null_sd": stats.null_sd,
        f"{prefix}_costes_z": stats.z_score,
        f"{prefix}_costes_p": stats.costes_p,
        f"{prefix}_costes_significant": stats.significant,
    }


# ─────────────────────────────────────────────────────────────────────────────
# Nucleus coverage — every nucleus in Step 1's label mask gets exactly one row
# in randomization_per_nucleus.csv, with an explicit foci_flag. "ok" and
# "low_n_gfp_foci" carry a real, usable null test; the other flags mean the
# null-comparison columns (null_mean/null_sd/z/p/enrichment, and the Costes
# equivalents) are forced to NaN — see _blank_null_test_columns for why.
# ─────────────────────────────────────────────────────────────────────────────

NULL_TEST_PREFIXES = (
    "obj_overlap",
    "moc",
    "m1_object",
    "m2_object",
    "centroid_overlap",
    "nn_mean_um",
    "nn_within_frac",
)
COSTES_PREFIXES = ("pearson_r", "M1", "M2")
NO_FOCI_FLAGS = ("no_gfp_foci", "no_partner_foci", "no_foci_either_channel")

# Base (non-null-tested) columns belonging to a specific non-MOC metric family —
# dropped from every row alongside the null/Costes column families below in
# MOC-only mode. NULL_TEST_PREFIXES/COSTES_PREFIXES themselves stay the full,
# unconditional vocabulary (_placeholder_row/_null_stats_row/_costes_row are
# never mode-aware — see their own docstrings); only _moc_only_row filters.
_NON_MOC_BASE_COLUMNS = (
    "M1",
    "M2",
    "pearson_r",
    "nn_green_to_red_mean_um",
    "nn_red_to_red_mean_um",
)


def _moc_only_row(row: dict) -> dict:
    """Strip every non-MOC metric column from an already-built row (real,
    placeholder, or error) — the row's own numeric values are never touched,
    this only narrows which columns reach randomization_per_nucleus.csv.
    """
    drop_prefixes = tuple(p for p in NULL_TEST_PREFIXES if p != "moc") + COSTES_PREFIXES
    return {
        k: v
        for k, v in row.items()
        if k not in _NON_MOC_BASE_COLUMNS and not any(k.startswith(f"{p}_") for p in drop_prefixes)
    }


def _finalize_row(row: dict, run_full: bool) -> dict:
    return row if run_full else _moc_only_row(row)


def _foci_flag(n_gfp_foci: int, n_partner_foci: int, low_n_threshold: int) -> str:
    if n_gfp_foci == 0 and n_partner_foci == 0:
        return "no_foci_either_channel"
    if n_gfp_foci == 0:
        return "no_gfp_foci"
    if n_partner_foci == 0:
        return "no_partner_foci"
    if n_gfp_foci < low_n_threshold:
        return "low_n_gfp_foci"
    return "ok"


def _blank_null_test_columns(row: dict) -> None:
    """Force every DERIVED null-comparison column (not the raw observed value)
    to NaN, in place. Used when a nucleus is missing foci in one or both
    channels: e.g. with 0 red-channel foci, MOC/Pearson's r are still
    mathematically defined (computed against that channel's raw background
    intensity, not zero), producing a real-looking but scientifically
    meaningless "is this above chance" comparison — this keeps the raw
    observed diagnostic value (so the analyst can see what was measured) while
    nulling out the comparison-to-chance result, so it can never be silently
    pooled into real biological results downstream (Step 4/combined graphs
    already drop NaN via .dropna()).
    """
    for prefix in NULL_TEST_PREFIXES:
        for suffix in ("null_mean", "null_sd", "z", "p", "enrichment"):
            row[f"{prefix}_{suffix}"] = float("nan")
    for prefix in COSTES_PREFIXES:
        row[f"{prefix}_costes_null_mean"] = float("nan")
        row[f"{prefix}_costes_null_sd"] = float("nan")
        row[f"{prefix}_costes_z"] = float("nan")
        row[f"{prefix}_costes_p"] = float("nan")
        row[f"{prefix}_costes_significant"] = False


def _placeholder_row(
    job: "ImageJob", nucleus_id: int, red_label: str, flag: str
) -> dict:
    """A fully schema-complete row (every stat column present, as NaN) for a
    nucleus that was never actually processed — missing_step2_masks or error.
    Ensures every nucleus in Step 1's label mask gets exactly one row,
    regardless of what stopped it, and that row has the SAME columns as a
    real one so pd.concat across images/checkpoints never produces ragged
    columns.
    """
    row = {
        "assay": job.assay_name,
        "sample_id": job.sample_id,
        "nucleus_id": nucleus_id,
        "replicate": job.replicate,
        "treatment": job.treatment,
        "image_num": job.image_num,
        "red_channel_label": red_label,
        "foci_flag": flag,
        "mode": None,
        "n_randomizations": None,
        "seed": None,
        "costes_seed": None,
        "n_gfp_foci": float("nan"),
        "n_partner_foci": float("nan"),
        "n_green_objects_excluded": float("nan"),
        "n_forced_overlaps": float("nan"),
        "n_draws_with_forced_overlap": float("nan"),
        "frac_draws_with_forced_overlap": float("nan"),
        "mean_forced_overlaps_per_draw": float("nan"),
        "forced_overlap_flag": False,
        "M1": float("nan"),
        "M2": float("nan"),
        "moc_observed": float("nan"),
        "pearson_r": float("nan"),
        "nn_green_to_red_mean_um": float("nan"),
        "nn_red_to_red_mean_um": float("nan"),
    }
    row.update(_null_stats_row("obj_overlap", None))
    row.update(_null_stats_row("moc", None))
    row.update(_null_stats_row("m1_object", None))
    row.update(_null_stats_row("m2_object", None))
    row.update(_null_stats_row("centroid_overlap", None))
    row.update(_null_stats_row("nn_mean_um", None))
    row.update(_null_stats_row("nn_within_frac", None))
    row.update(_costes_row("pearson_r", None))
    row.update(_costes_row("M1", None))
    row.update(_costes_row("M2", None))
    return row


COVERAGE_FLAGS = (
    "ok",
    "low_n_gfp_foci",
    "no_gfp_foci",
    "no_partner_foci",
    "no_foci_either_channel",
    "missing_step2_masks",
    "error",
)


def coverage_table(df: pd.DataFrame) -> pd.DataFrame:
    """Per (replicate, treatment) nucleus-coverage breakdown of
    randomization_per_nucleus.csv: total nuclei accounted for and how many
    fall into each foci_flag category. Because every nucleus in Step 1's
    label mask now gets exactly one row (see _process_one_image), this
    'total' should always equal Step 1's own per-(replicate, treatment)
    selected-nucleus count for whichever images this invocation covered —
    run_step3_randomization cross-checks that and logs a WARNING if not.
    """
    if df.empty or "foci_flag" not in df.columns:
        return pd.DataFrame(
            columns=["replicate", "treatment", "total", *COVERAGE_FLAGS]
        )
    counts = (
        df.groupby(["replicate", "treatment", "foci_flag"])
        .size()
        .unstack(fill_value=0)
        .reindex(columns=COVERAGE_FLAGS, fill_value=0)
        .reset_index()
    )
    counts["total"] = counts[list(COVERAGE_FLAGS)].sum(axis=1)
    return counts[["replicate", "treatment", "total", *COVERAGE_FLAGS]]


def format_coverage_table(table: pd.DataFrame) -> str:
    """Fixed-width text table — one line per (replicate, treatment), one ALL
    total line — printable directly to a terminal or a log file.
    """
    cols = [
        ("rep", "replicate", 4),
        ("treat", "treatment", 6),
        ("total", "total", 6),
        ("ok", "ok", 6),
        ("low_n", "low_n_gfp_foci", 6),
        ("no_gfp", "no_gfp_foci", 7),
        ("no_red", "no_partner_foci", 7),
        ("no_either", "no_foci_either_channel", 10),
        ("no_step2", "missing_step2_masks", 9),
        ("error", "error", 6),
    ]
    if table.empty:
        return "  (no nuclei processed — nothing to report)"
    header = " ".join(f"{label:>{width}}" for label, _, width in cols)
    lines = [header]
    for _, row in table.iterrows():
        cells = []
        for label, key, width in cols:
            val = row[key]
            cells.append(
                f"{val:>{width}}" if key == "treatment" else f"{int(val):>{width}}"
            )
        lines.append(" ".join(cells))
    totals = table[["total", *COVERAGE_FLAGS]].sum()
    total_cells = [f"{'ALL':>4}", f"{'':>6}"]
    for label, key, width in cols[2:]:
        total_cells.append(f"{int(totals[key]):>{width}}")
    lines.append(" ".join(total_cells))
    return "\n".join(lines)


def _draws_for_metric(draws: randomization.RandomizationDraws, attr: str) -> np.ndarray:
    return {
        "object_overlap": draws.object_overlap,
        "moc": draws.moc,
        "m1": draws.m1,
        "m2": draws.m2,
        "centroid_overlap": draws.centroid_overlap,
        "nn_mean_um": draws.nn_mean_px,  # caller converts px -> um to match the NullStats it plots against
        "nn_within_threshold_fraction": draws.nn_within_frac,
    }[attr]


def save_null_histogram(
    stats: randomization.NullStats,
    null_values: np.ndarray,
    title: str,
    xlabel: str,
    out_path: Path,
    higher_is_more_colocalized: bool = True,
    alpha: float = 0.05,
) -> None:
    """Null-distribution histogram with the observed value marked, designed to
    be read at a glance rather than requiring the printed z/p/enrichment to be
    parsed first: a dark surface matching the checkpoint viewer's own theme,
    the observed marker and a one-line verdict colored by significance (green
    = p<alpha, muted = not — see pipeline.viz's shared chart palette) instead
    of a fixed color regardless of outcome, and — the main change — the tail
    of the histogram that's "as extreme as observed, in the direction that was
    actually tested" shaded that same color. That shaded tail IS the p-value,
    made visible in the bars instead of only printed as a number.
    """
    finite = null_values[~np.isnan(null_values)]
    significant = stats.p_value < alpha
    status_color = viz.STATUS_GOOD if significant else viz.STATUS_NEUTRAL

    fig, ax = plt.subplots(figsize=(7.2, 4.4))
    viz.apply_dark_chart_style(fig, ax)

    if len(finite):
        _, bin_edges, patches = ax.hist(
            finite, bins=40, color=viz.CHART_BLUE, edgecolor=viz.CHART_SURFACE, linewidth=0.6, zorder=2
        )
        tail = (
            (bin_edges[:-1] >= stats.observed)
            if higher_is_more_colocalized
            else (bin_edges[1:] <= stats.observed)
        )
        for is_tail, patch in zip(tail, patches):
            if is_tail:
                patch.set_facecolor(status_color)
        # Headroom so the verdict text (drawn at the top of the axes below)
        # never overlaps the tallest bar or the observed-value line's peak.
        ax.set_ylim(top=ax.get_ylim()[1] * 1.28)

    ax.axvline(stats.observed, color=status_color, linewidth=2.2, zorder=3)
    verdict = "SIGNIFICANT" if significant else "not significant"
    ax.text(
        0.02,
        0.97,
        f"{verdict}  ·  observed = {stats.observed:.3f}",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=13,
        fontweight="bold",
        color=status_color,
        path_effects=viz.text_halo(),
        zorder=4,
    )
    ax.text(
        0.02,
        0.885,
        f"z = {stats.z_score:.2f}   p = {stats.p_value:.4f}   enrichment = {stats.enrichment:.2f}x"
        f"   (n = {len(finite)} randomizations)",
        transform=ax.transAxes,
        ha="left",
        va="top",
        fontsize=9.5,
        color=viz.CHART_INK_SECONDARY,
        path_effects=viz.text_halo(),
        zorder=4,
    )
    ax.set_title(title, fontsize=11, color=viz.CHART_INK_PRIMARY, loc="left", pad=12)
    ax.set_xlabel(xlabel, fontsize=10)
    ax.set_ylabel("count (randomizations)", fontsize=10)
    fig.tight_layout()
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=150, facecolor=viz.CHART_SURFACE)
    plt.close(fig)


def _json_safe(value: float) -> float | None:
    """NaN/inf -> None so the filmstrip payload survives json.dump(allow_nan=False)
    as strict JSON (not just JS) — degenerate null-distribution edge cases (e.g. a
    flagged low_n_gfp_foci nucleus with too few draws for a finite SD) become an
    explicit missing value in the viewer instead of a malformed .js file.
    """
    return None if (value is None or np.isnan(value) or np.isinf(value)) else float(value)


def _polygon_from_mask(
    mask: np.ndarray, log_fn=None, context: str = "", dilate: bool = True
) -> tuple[list[list[float]], bool]:
    """Outline of a boolean mask as an [x, y] point list (row/col -> x/y) for
    the viewer's animated Randomization stage, plus whether it's a trustworthy
    complete boundary. Returns ([], False) for an empty mask.

    `nucleus_mask` here is always `region.image` (bbox-cropped to the tight
    box around the mask's own foreground pixels), which by definition touches
    every edge of its own bounding box. `skimage.measure.find_contours`
    (marching squares) cannot trace a single closed loop through a mask that
    touches the array border — it fragments into multiple open pieces instead
    — and a single diagonal-only pixel touch has the same ambiguity even away
    from the border. `_polygon_from_mask` used to take `max(contours,
    key=len)` of these fragments, silently keeping only the longest one (a
    partial wedge, not the true boundary) while foci correctly spanned the
    mask's real, much larger extent. Padding by 1px (removes the border-touch
    case) and one 3x3 binary closing (removes the internal diagonal-pinch
    case) before tracing eliminates both — confirmed against a random real-
    data sample (47/47 nuclei fragmented before this fix, 0/47 after).

    A single 3x3 binary dilation is also applied (after closing, before
    tracing): marching squares places the traced boundary exactly halfway
    between a foreground and a background pixel, so a foreground pixel with a
    background neighbor is normally comfortably inside its own traced line —
    but a real-data audit (every observed/randomized focus centroid across
    all 264 filmstrips in a full run, ~3.1M points) found 875 points (0.03%,
    in 227/264 nuclei) landing a fraction of a pixel outside the traced
    polygon despite always being placed strictly inside the true (undilated)
    nucleus mask by pipeline/randomization.py's `_valid_origins` (an exact
    FFT-verified per-pixel containment check — see that function). These are
    genuine marching-squares boundary-placement edge cases (saddle points,
    single-pixel-wide features) the pad+close pair alone doesn't fully
    resolve, concentrated at the outermost rows/columns and narrow necks of
    an irregular nucleus shape. The dilation grows the traced line outward by
    ~1px everywhere — a visually negligible, but since dilation of a set only
    ever adds pixels (A subset-of dilate(A)), a mathematical guarantee that
    every pixel of the true (undilated) mask — and so every focus placed
    strictly inside it — has comfortable margin inside the drawn line, not
    just touching it. Confirmed 0 remaining polygon-boundary violations
    across the same 3.1M-point audit after this change (was 875). Rendering-
    only: never touches the mask used for placement
    (pipeline/randomization.py's `_valid_origins` already correctly uses the
    raw, unpadded, unclosed, undilated mask for every candidate position) —
    see `_frames_inside_outline` for the complementary per-filmstrip check
    that every actual centroid ended up inside this drawn line.

    `dilate=False` (used for foci shapes, see `_focus_local_shape`) skips the
    outward-growing dilation step — appropriate ONLY where the true pixel
    size/footprint must be preserved exactly (a focus is small enough that a
    1px-all-around grow would visibly and meaningfully inflate it, unlike a
    nucleus outline's deliberate safety margin). The closing step is kept
    even then (still needed to avoid marching-squares fragmenting on a
    diagonal-only pixel touch) and is a true no-op for the vast majority of
    real, roughly-convex foci shapes.
    """
    if mask.sum() == 0:
        if log_fn is not None:
            log_fn(f"{context}: nucleusOutline check FAILED — empty nucleus mask")
        return [], False

    # Pad with real background BEFORE closing (not after) — `mask` always
    # touches its own bbox edges (region.image, by definition), so closing
    # (dilate-then-erode) applied directly to it hits scipy's array-boundary
    # ambiguity: with the library default border_value=0, the erosion half
    # treats past-the-edge as background, which for a mask SMALLER than the
    # 3x3 structuring element in some dimension (small foci: e.g. a lone
    # foreground pixel, or a 2x2 diagonal touch) erodes the WHOLE shape to
    # nothing. Passing border_value=1 instead "fixes" that erasure but then
    # over-fires the opposite way, growing the shape anywhere it touches the
    # array edge (confirmed: it inflated a 49px test disk to 81px). Padding
    # first sidesteps the ambiguity entirely — closing/dilation now see real
    # False neighbors on every side, so no border_value guess is needed at
    # all. pad=2 (dilate=True) / pad=1 (dilate=False) leaves enough room for
    # every downstream operation (closing, plus the dilation step when used).
    pad = 2 if dilate else 1
    padded_raw = np.pad(mask, pad, mode="constant", constant_values=False)
    closed = ndi.binary_closing(padded_raw, structure=np.ones((3, 3), dtype=bool))
    grown = ndi.binary_dilation(closed, structure=np.ones((3, 3), dtype=bool)) if dilate else closed
    contours = measure.find_contours(grown.astype(np.float64), 0.5)
    if not contours:
        if log_fn is not None:
            log_fn(f"{context}: nucleusOutline check FAILED — no contour traced")
        return [], False

    largest = max(contours, key=len)
    # -pad undoes the padding so coordinates land back in mask's own frame,
    # the same frame the foci centroids already use (dilation, when applied,
    # doesn't shift the coordinate origin — it's symmetric — so only the pad
    # needs undoing).
    polygon = [[round(float(x - pad), 2), round(float(y - pad), 2)] for y, x in largest]

    # Sanity check tied to the mask's own definition: a bbox-cropped mask
    # ALWAYS touches all 4 sides of its bounding box, so a correct, complete
    # outline must reach all 4 edges too (within a small tolerance for the
    # half-pixel marching-squares convention, plus whatever the dilation, if
    # applied, adds outward). A leftover fragment (still possible for
    # pathological topologies the pad+close(+dilate) combo doesn't cover) or
    # any additional disjoint piece fails this check rather than being
    # silently drawn.
    h, w = mask.shape
    xs = [p[0] for p in polygon]
    ys = [p[1] for p in polygon]
    ok = (
        len(contours) == 1
        and min(xs) <= 1.0
        and max(xs) >= w - 2.0
        and min(ys) <= 1.0
        and max(ys) >= h - 2.0
    )
    if not ok and log_fn is not None:
        log_fn(
            f"{context}: nucleusOutline check FAILED — outline spans "
            f"x[{min(xs):.1f},{max(xs):.1f}] y[{min(ys):.1f},{max(ys):.1f}] of a "
            f"{w}x{h} mask ({len(contours)} contour fragment(s) after pad+close"
            f"{'+dilate' if dilate else ''}) "
            "— flagged, viewer will show an outline-check-failed note for this nucleus"
        )
    return polygon, ok


def _focus_local_shape(region, log_fn=None, context: str = "") -> list[list[float]]:
    """This focus's exact traced boundary (`_polygon_from_mask(..., dilate=False)`
    on `region.image`), re-centered on the focus's own local centroid so it can
    be redrawn at ANY position with a single SVG `translate(cx,cy)` — the
    rigid-translation model randomization actually uses (identical shape,
    moved centroid only; see pipeline/randomization.py's GreenObject/
    place_objects_one_draw). Empty list (drawn as nothing — logged) for a
    focus whose own boundary trace fails the same completeness check
    `_polygon_from_mask` applies to the nucleus outline.
    """
    polygon, ok = _polygon_from_mask(region.image, log_fn=log_fn, context=context, dilate=False)
    if not ok:
        return []
    cy, cx = region.centroid_local  # row, col — skimage's own bbox-local centroid
    return [[round(x - cx, 2), round(y - cy, 2)] for x, y in polygon]


def _frames_inside_outline(
    polygon: list[list[float]], observed_centroids: list[list[float]], frames_centroids: list[list[list[float]]]
) -> bool:
    """True iff every observed and every sampled-random-draw focus centroid
    lands inside `polygon` (the traced, dilated nucleusOutline above) — the
    consistency check the viewer relies on instead of trusting confinement is
    correct by construction. An empty polygon (outline trace already failed)
    trivially fails this too, so a broken outline is never reported as
    "foci confirmed inside." Uses matplotlib's point-in-polygon test, the
    same one used to audit this fix against real data (see
    `_polygon_from_mask`'s docstring).
    """
    if not polygon:
        return False
    path = MplPath(polygon)
    all_points = list(observed_centroids)
    for frame_centroids in frames_centroids:
        all_points.extend(frame_centroids)
    if not all_points:
        return True
    return bool(path.contains_points(all_points).all())


def _channel_data_uri(intensity: np.ndarray, color: str) -> str:
    """Small base64 PNG data URI of one raw channel crop, normalized and
    tinted, at NATIVE crop resolution (no letterbox/resize) — for the
    filmstrip's animated stage, which needs the image in the EXACT SAME
    pixel coordinate frame as the SVG `viewBox="0 0 W H"` the dots/outline
    already use. render.py's own gfp.png/red.png panels are a completely
    different, incompatible convention (letterboxed onto a fixed 360x360
    canvas — see render.py::_resize_letterbox) that would misregister if
    reused here. Embedded directly in the filmstrip's own JSON payload,
    matching every other filmstrip asset — one self-contained file, no
    extra fetch, no new on-disk file to keep in sync.
    """
    norm = viz.normalize_for_display(intensity)
    rgb = np.zeros((*norm.shape, 3), dtype=np.uint8)
    channel_idx = {"green": 1, "red": 0}[color]
    rgb[..., channel_idx] = (norm * 255).astype(np.uint8)
    buf = io.BytesIO()
    Image.fromarray(rgb).save(buf, format="PNG")
    return "data:image/png;base64," + base64.b64encode(buf.getvalue()).decode("ascii")


def write_filmstrip(
    result: "randomization.NucleusRandomizationResult",
    nucleus_mask: np.ndarray,
    gfp_foci: np.ndarray,
    partner_foci: np.ndarray,
    overlap_fraction_threshold: float,
    stride: int,
    stem: str,
    out_path: Path,
    gfp_crop: np.ndarray,
    partner_crop: np.ndarray,
    log_fn=None,
) -> None:
    """Writes one nucleus's randomization animation data as a classic
    `<script src>`-loadable .js file (`window.__FILMSTRIPS[stem] = {...};`) —
    the same file://-safe pattern manifest.js uses elsewhere in the viewer (a
    plain script tag, not fetch/JSON), so the viewer keeps working with zero
    server. Every focus is drawn with its own exact traced boundary (real
    segmented pixel footprint, via `_focus_local_shape` — NOT a circle/radius
    approximation), centroid-relative so the viewer can redraw it anywhere
    with one `translate(cx,cy)`: since randomization only ever rigidly
    translates a focus, only its centroid needs to move per frame — its
    OWN shape never changes — and FilmstripFrame already captures exactly
    that per-frame centroid (see pipeline/randomization.py), so no extra
    geometry work is needed per frame, only once per nucleus for the fixed
    shapes.
    """
    draws = result.draws
    green_labels = draws.green_labels or []
    frames = draws.filmstrip_frames or []

    green_regions = {int(r.label): r for r in measure.regionprops(gfp_foci)}
    red_regions = list(measure.regionprops(partner_foci))
    partner_union = partner_foci > 0

    green_shapes = []
    observed_centroids = []
    observed_overlapped = []
    for label in green_labels:
        region = green_regions.get(label)
        if region is None:
            green_shapes.append([])
            observed_centroids.append([0.0, 0.0])
            observed_overlapped.append(False)
            continue
        green_shapes.append(_focus_local_shape(region, log_fn=log_fn, context=f"{stem} gfp focus {label}"))
        observed_centroids.append([round(float(region.centroid[1]), 2), round(float(region.centroid[0]), 2)])
        shared = int(((gfp_foci == label) & partner_union).sum())
        observed_overlapped.append(
            bool(region.area > 0 and (shared / region.area) >= overlap_fraction_threshold)
        )

    red_foci = [
        {
            "cx": round(float(r.centroid[1]), 2),
            "cy": round(float(r.centroid[0]), 2),
            # Red never moves during randomization, but its shape is stored
            # centroid-relative too (same "translate(cx,cy)" convention as
            # green) — one drawing code path in the viewer for both colours.
            "shape": _focus_local_shape(r, log_fn=log_fn, context=f"{stem} partner focus {r.label}"),
        }
        for r in red_regions
    ]

    stats = result.object_overlap
    null_distribution = [None if np.isnan(v) else round(float(v), 4) for v in draws.object_overlap]
    nucleus_outline, outline_ok = _polygon_from_mask(nucleus_mask, log_fn=log_fn, context=stem)

    frame_payloads = [
        {
            "drawIndex": f.draw_index,
            "objectOverlap": _json_safe(float(f.object_overlap)),
            "centroids": [[round(float(c[1]), 2), round(float(c[0]), 2)] for c in f.centroids],
            "overlapped": [bool(o) for o in f.overlapped],
        }
        for f in frames
    ]

    # Belt-and-suspenders check, not a placement re-verification: every
    # centroid here was already produced by coordinates
    # pipeline/randomization.py's `_valid_origins` guaranteed land inside the
    # true nucleus mask (an exact FFT per-pixel containment check — see that
    # function's docstring). This instead confirms the DRAWN outline above
    # (a separate, rendering-only polygon trace) actually encloses every one
    # of those already-confined centroids, so a future change to
    # `_polygon_from_mask` that reintroduces a boundary gap fails loudly here
    # instead of silently drawing foci that look like they've escaped.
    confinement_ok = outline_ok and _frames_inside_outline(
        nucleus_outline, observed_centroids, [fp["centroids"] for fp in frame_payloads]
    )
    if not confinement_ok and log_fn is not None:
        log_fn(
            f"{stem}: fociConfinementOk check FAILED — at least one observed/randomized "
            "focus centroid falls outside the traced nucleusOutline polygon; flagged, "
            "viewer will show a confinement-check-failed note for this nucleus"
        )

    payload = {
        "width": int(nucleus_mask.shape[1]),
        "height": int(nucleus_mask.shape[0]),
        "nucleusOutline": nucleus_outline,
        "outlineOk": outline_ok,
        "fociConfinementOk": confinement_ok,
        "gfpImage": _channel_data_uri(gfp_crop, "green"),
        "redImage": _channel_data_uri(partner_crop, "red"),
        "redFoci": red_foci,
        "greenLabels": green_labels,
        "greenShapes": green_shapes,
        "stride": stride,
        "nRandomizations": result.n_randomizations,
        "observed": {
            "objectOverlap": _json_safe(stats.observed) if stats else None,
            "centroids": observed_centroids,
            "overlapped": observed_overlapped,
        },
        "frames": frame_payloads,
        "nullDistribution": null_distribution,
        "stats": (
            {
                "observed": _json_safe(stats.observed),
                "nullMean": _json_safe(stats.null_mean),
                "nullSd": _json_safe(stats.null_sd),
                "z": _json_safe(stats.z_score),
                "p": _json_safe(stats.p_value),
                "enrichment": _json_safe(stats.enrichment),
            }
            if stats
            else None
        ),
    }

    out_path.parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w", encoding="utf-8") as f:
        f.write("window.__FILMSTRIPS = window.__FILMSTRIPS || {};\n")
        f.write(f"window.__FILMSTRIPS[{stem!r}] = ")
        json.dump(payload, f, separators=(",", ":"), allow_nan=False)
        f.write(";\n")


def representative_nuclei(run_dir: Path, log_fn, coloc_dir_name: str = "step3_coloc") -> set[tuple[str, int]]:
    """(sample_id, nucleus_id) pairs for the fast-preview subset — one per
    (replicate, treatment) group, via the same selection
    build_representative_panels.py uses. Used only to pick the default image
    subset when this script is run with no --sample-id/--all (a quick preview
    of the method, not a claim about histogram coverage — every nucleus this
    script actually processes gets its own histogram/CCF regardless). Empty
    set (with a logged reason) if Step 3's colocalization_per_nucleus.csv
    isn't available yet. `coloc_dir_name` lets a multi-foci-source run point
    this at a specific variant's own step3_coloc[_<label>]/ — the default
    (single-variant) case is unaffected either way, since it's the same data
    regardless of source when only one combination exists.
    """
    coloc_csv = run_dir / coloc_dir_name / "colocalization_per_nucleus.csv"
    if not coloc_csv.exists():
        log_fn(
            f"no {coloc_csv} found — skipping representative-nucleus default-subset selection "
            "(run step3_colocalization.py first to enable it)"
        )
        return set()
    nucleus_df = pd.read_csv(coloc_csv, encoding="utf-8")
    reps = figure_panel.select_representative_nuclei(nucleus_df, log_fn)
    return {(r.sample_id, r.nucleus_id) for r in reps}


# ─────────────────────────────────────────────────────────────────────────────
# Per-image worker — runs in a worker process (or directly, for n_workers<=1
# via ProcessPoolExecutor(max_workers=1), which exercises this exact same code
# path, just without real concurrency)
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class ImageJob:
    sample_id: str
    tiff_path: str
    replicate: int
    treatment: str
    image_num: object
    assay_name: str
    red_label: str
    config: dict
    step1_masks_dir: str
    foci_masks_dir: str
    hist_dir: str
    ccf_dir: str
    filmstrip_dir: str
    filmstrip_nuclei: "frozenset[tuple[str, int]] | None" = None
    image_seed_seq: "np.random.SeedSequence | None" = None


def _process_one_image(job: ImageJob) -> dict:
    config = job.config
    run_full = bool(config["run"]["full"])
    rand_cfg = config["randomization"]
    low_n_threshold = int(rand_cfg.get("low_n_foci_threshold", 5))
    forced_overlap_flag_threshold = float(rand_cfg.get("forced_overlap_flag_threshold", 0.05))
    stats_alpha = float(config["stats"]["alpha"])
    assay_cfg = config_mod.resolve_assay(config, job.assay_name)
    red_label = assay_cfg["red_label"]
    step1_masks_dir = Path(job.step1_masks_dir)
    foci_masks_dir = Path(job.foci_masks_dir)
    hist_dir = Path(job.hist_dir)
    ccf_dir = Path(job.ccf_dir)
    filmstrip_dir = Path(job.filmstrip_dir)
    viz_cfg = rand_cfg.get("viz", {})
    # Object mode only — centroid mode has no per-focus shape/overlap flags to
    # animate (see FilmstripFrame / run_object_mode_draws's frame_stride param).
    # job.filmstrip_nuclei is None -> every nucleus this job builds a real
    # result for gets a filmstrip ("all"); a frozenset -> only nuclei in it do
    # ("representative", or disabled entirely via an empty set).
    viz_enabled = bool(viz_cfg.get("enabled", False)) and rand_cfg["mode"] == "object"
    viz_stride = int(viz_cfg.get("stride", 100))
    filmstrip_nuclei = job.filmstrip_nuclei

    log_lines: list[str] = []
    mask_path = step1_masks_dir / f"{job.sample_id}_selected.tif"
    if not mask_path.exists():
        # This image's own Step 1 mask is missing (e.g. this run_dir wasn't
        # actually the source of job.sample_id's manifest row — shouldn't
        # happen in normal use, but surfaced rather than silently vanishing).
        log_lines.append(
            f"{job.sample_id}: SKIPPED entirely for randomization — no Step 1 "
            f"selected-nucleus mask found at {mask_path} — its nuclei cannot be "
            "accounted for by this step at all (check step1_nuclei/masks/)"
        )
        return {"sample_id": job.sample_id, "rows": [], "log_lines": log_lines}
    label_mask = tifffile.imread(mask_path)
    regions_by_id = {r.label: r for r in measure.regionprops(label_mask)}
    nucleus_ids_sorted = sorted(regions_by_id)
    nucleus_seed_seqs = (
        job.image_seed_seq.spawn(len(nucleus_ids_sorted))
        if job.image_seed_seq is not None
        else None
    )

    gfp_idx = config_mod.channel_index(config, "gfp")
    partner_idx = config_mod.channel_index(config, "partner")

    loaded = None
    rows = []
    for i, nucleus_id in enumerate(nucleus_ids_sorted):
        region = regions_by_id[nucleus_id]
        gfp_foci_path = foci_masks_dir / f"{job.sample_id}_n{nucleus_id}_gfp_foci.tif"
        partner_foci_path = (
            foci_masks_dir / f"{job.sample_id}_n{nucleus_id}_partner_foci.tif"
        )
        if not (gfp_foci_path.exists() and partner_foci_path.exists()):
            # Step 2 writes both mask files for EVERY nucleus of every image it
            # processes (a real, meaningful zero-foci nucleus still gets both
            # files — see step2_ingest_foci.py's module docstring), so this
            # only fires when the whole IMAGE was skipped upstream at Step 2
            # (missing/misaligned overlay export — already counted there).
            # This nucleus still gets a row here, not a silent drop.
            log_lines.append(
                f"{job.sample_id} n{nucleus_id}: SKIPPED randomization — Step 2 "
                "foci masks not found for this nucleus (its image was likely "
                "skipped upstream at Step 2 — see step2_ingest_foci.py's log "
                "lines for this sample_id) — flagged missing_step2_masks"
            )
            rows.append(
                _finalize_row(
                    _placeholder_row(job, nucleus_id, red_label, "missing_step2_masks"), run_full
                )
            )
            continue

        # Two independent child seeds per nucleus (object/centroid randomization,
        # Costes) from that nucleus's own spawned SeedSequence — deterministic
        # regardless of worker count, since nucleus_ids_sorted and the image-level
        # spawn order are both fixed by sort order, not by execution timing.
        if nucleus_seed_seqs is not None:
            main_ss, costes_ss = nucleus_seed_seqs[i].spawn(2)
            main_seed = int(main_ss.generate_state(1)[0])
            costes_seed = int(costes_ss.generate_state(1)[0])
        else:
            main_seed = costes_seed = int(rand_cfg["seed"])

        def nucleus_log(msg, nid=nucleus_id):
            log_lines.append(f"{job.sample_id} n{nid}: {msg}")

        build_filmstrip = run_full and viz_enabled and (
            filmstrip_nuclei is None or (job.sample_id, nucleus_id) in filmstrip_nuclei
        )

        # One failing nucleus must never abort the whole image/run — caught,
        # logged with its own id + reason, flagged "error", and the loop moves
        # on to the next nucleus (per the explicit "no silent skips, no
        # aborted runs" requirement).
        try:
            if loaded is None:
                loaded = io_utils.load_tiff(
                    Path(job.tiff_path), config, job.assay_name, job.replicate
                )

            gfp_foci = tifffile.imread(gfp_foci_path)
            partner_foci = tifffile.imread(partner_foci_path)
            gfp_crop = io_utils.raw_channel_crop(loaded, gfp_idx, region.bbox)
            partner_crop = io_utils.raw_channel_crop(loaded, partner_idx, region.bbox)
            nucleus_mask = region.image

            result = randomization.run_nucleus_randomization(
                gfp_foci,
                partner_foci,
                gfp_crop,
                partner_crop,
                nucleus_mask,
                loaded.pixel_size_um,
                config["colocalization"]["overlap_fraction_threshold"],
                int(rand_cfg["n_randomizations"]),
                main_seed,
                float(rand_cfg["nn_threshold"]),
                mode=rand_cfg["mode"],
                distance_threshold_px=float(rand_cfg["distance_threshold"]),
                reject_object_overlap=bool(rand_cfg["reject_object_overlap"]),
                max_overlap_retries=int(rand_cfg.get("max_overlap_retries", 50)),
                frame_stride=viz_stride if build_filmstrip else None,
                log_fn=nucleus_log,
            )
            costes = (
                randomization.run_costes_randomization(
                    gfp_foci,
                    partner_foci,
                    gfp_crop,
                    partner_crop,
                    nucleus_mask,
                    int(rand_cfg["costes_block_px"]),
                    int(rand_cfg["n_randomizations"]),
                    costes_seed,
                )
                if run_full
                else None
            )
        except Exception as exc:  # noqa: BLE001 - deliberately broad, see docstring
            log_lines.append(
                f"{job.sample_id} n{nucleus_id}: ERROR during randomization — "
                f"{exc!r} — flagged error, run continues with the next nucleus"
            )
            rows.append(_finalize_row(_placeholder_row(job, nucleus_id, red_label, "error"), run_full))
            continue

        flag = _foci_flag(result.n_green_foci, result.n_partner_foci, low_n_threshold)

        row = {
            "assay": job.assay_name,
            "sample_id": job.sample_id,
            "nucleus_id": nucleus_id,
            "replicate": job.replicate,
            "treatment": job.treatment,
            "image_num": job.image_num,
            "red_channel_label": red_label,
            "foci_flag": flag,
            "mode": result.mode,
            "n_randomizations": result.n_randomizations,
            "seed": main_seed,
            "costes_seed": costes_seed,
            "n_gfp_foci": result.n_green_foci,
            "n_partner_foci": result.n_partner_foci,
            "n_green_objects_excluded": result.n_green_objects_excluded,
            "n_forced_overlaps": result.n_forced_overlaps,
            "M1": result.M1,
            "M2": result.M2,
            "moc_observed": result.moc_observed,
            "pearson_r": result.pearson_r,
            "nn_green_to_red_mean_um": result.nn_green_to_red_mean_um,
            "nn_red_to_red_mean_um": result.nn_red_to_red_mean_um,
        }
        row.update(_forced_overlap_row(result, forced_overlap_flag_threshold))
        row.update(_null_stats_row("obj_overlap", result.object_overlap))
        row.update(_null_stats_row("moc", result.moc))
        row.update(_null_stats_row("m1_object", result.m1))
        row.update(_null_stats_row("m2_object", result.m2))
        row.update(_null_stats_row("centroid_overlap", result.centroid_overlap))
        row.update(_null_stats_row("nn_mean_um", result.nn_mean_um))
        row.update(
            _null_stats_row("nn_within_frac", result.nn_within_threshold_fraction)
        )
        if run_full:
            row.update(_costes_row("pearson_r", costes.pearson_r))
            row.update(_costes_row("M1", costes.M1))
            row.update(_costes_row("M2", costes.M2))

        if flag in NO_FOCI_FLAGS:
            _blank_null_test_columns(row)
            log_lines.append(
                f"{job.sample_id} n{nucleus_id}: flagged {flag} "
                f"(n_gfp_foci={result.n_green_foci}, n_partner_foci={result.n_partner_foci}) "
                "— null-comparison columns (z/p/enrichment) set to NaN; raw "
                "observed/diagnostic values kept for reference"
            )
        elif flag == "low_n_gfp_foci":
            log_lines.append(
                f"{job.sample_id} n{nucleus_id}: flagged low_n_gfp_foci "
                f"(n_gfp_foci={result.n_green_foci} < low_n_foci_threshold={low_n_threshold}) "
                "— null test still computed and kept; judge reliability yourself"
            )

        if row["forced_overlap_flag"]:
            log_lines.append(
                f"{job.sample_id} n{nucleus_id}: forced_overlap_flag — "
                f"{row['frac_draws_with_forced_overlap']:.1%} of draws needed >=1 forced overlap "
                f"(> forced_overlap_flag_threshold={forced_overlap_flag_threshold:.1%}), "
                f"mean {row['mean_forced_overlaps_per_draw']:.2f} forced overlaps/draw — "
                "this nucleus is too crowded for reject_object_overlap's non-overlap assumption "
                "to be fully honored; null test still computed and kept"
            )

        rows.append(_finalize_row(row, run_full))

        if flag not in NO_FOCI_FLAGS:
            # Every processed nucleus gets its own histogram/CCF (not just a
            # representative subset) — skipped only for the no-foci flags,
            # where the null draws are degenerate (all-NaN or a constant),
            # so a plot would be empty/meaningless, not just unavailable.
            # MOC-only mode (run_full=False) draws only the "moc" histogram.
            metrics_to_plot = (
                NULL_TESTED_METRICS if run_full else [m for m in NULL_TESTED_METRICS if m[0] == "moc"]
            )
            for prefix, attr, label, higher_is_more_colocalized in metrics_to_plot:
                stats = getattr(result, attr)
                if stats is None:
                    continue
                null_vals = _draws_for_metric(result.draws, attr)
                if attr == "nn_mean_um":
                    null_vals = null_vals * loaded.pixel_size_um
                save_null_histogram(
                    stats,
                    null_vals,
                    # No "— {label}" suffix here — the x-axis label already names the
                    # metric, and appending it a second time risked overflowing the
                    # figure width for the longer metric names (e.g. the NN-distance
                    # labels) at the redesign's larger title font size.
                    f"{job.sample_id} nucleus {nucleus_id}",
                    label,
                    hist_dir / f"{job.sample_id}_n{nucleus_id}_{prefix}_null_hist.png",
                    higher_is_more_colocalized=higher_is_more_colocalized,
                    alpha=stats_alpha,
                )

            if run_full:
                ccf_result = van_steensel.compute_ccf(
                    gfp_crop, partner_crop, nucleus_mask, int(rand_cfg["ccf_shift_range"])
                )
                van_steensel.save_ccf_plot(
                    ccf_result,
                    loaded.pixel_size_um,
                    f"{job.sample_id} nucleus {nucleus_id}",
                    ccf_dir / f"{job.sample_id}_n{nucleus_id}_van_steensel_ccf.png",
                )

                if build_filmstrip and result.draws.filmstrip_frames is not None:
                    write_filmstrip(
                        result,
                        nucleus_mask,
                        gfp_foci,
                        partner_foci,
                        config["colocalization"]["overlap_fraction_threshold"],
                        viz_stride,
                        # __n (double underscore) matches render.py/viewer's stem
                        # convention (f"{sample_id}__n{nid}") — this is the JS
                        # object key the viewer looks up window.__FILMSTRIPS by,
                        # independent of this file's own on-disk filename below.
                        f"{job.sample_id}__n{nucleus_id}",
                        filmstrip_dir / f"{job.sample_id}_n{nucleus_id}_filmstrip.js",
                        gfp_crop,
                        partner_crop,
                        log_fn=nucleus_log,
                    )

    if rows:
        log_lines.append(f"{job.sample_id}: {len(rows)} nuclei accounted for")
    return {"sample_id": job.sample_id, "rows": rows, "log_lines": log_lines}


def _resolve_n_workers(rand_cfg: dict, cli_override: int | None) -> int:
    if cli_override is not None:
        return max(1, cli_override)
    configured = rand_cfg.get("n_workers")
    if configured:
        return max(1, int(configured))
    cpu_count = os.cpu_count() or 4
    return max(1, min(12, cpu_count - 2))


def _blas_summary() -> str:
    """Which BLAS numpy is actually linked against, for the timing summary — not
    np.show_runtime()/np.show_config() (both print a report as a side effect and
    the former returns None, not the data); threadpoolctl introspects the
    process's loaded libraries directly. BLAS is often loaded lazily on first
    use, so a trivial matmul forces it to appear before we look.
    """
    try:
        import threadpoolctl

        np.zeros((2, 2)) @ np.zeros((2, 2))
        pools = threadpoolctl.threadpool_info()
        blas = next((p for p in pools if p.get("user_api") == "blas"), None)
        if blas:
            return f"{blas.get('internal_api')} {blas.get('version', '?')} ({blas.get('num_threads', '?')} threads/proc, {blas.get('threading_layer', '?')} threading)"
    except Exception:
        pass
    return "unknown"


def run_step3_randomization(
    config: dict,
    run_dir: Path,
    log_path: Path,
    sample_ids: list[str] | None,
    n_workers_override: int | None = None,
) -> list[Path]:
    step1_masks_dir = run_dir / "step1_nuclei" / "masks"
    manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"

    manifest_df = pd.read_csv(manifest_path, encoding="utf-8")
    manifest_by_id = {row["sample_id"]: row for _, row in manifest_df.iterrows()}
    assay_name = manifest_df["assay"].iloc[0]
    assay_cfg = config_mod.resolve_assay(config, assay_name)

    rand_cfg = config["randomization"]
    variants = foci_source.resolve_variants(config["foci_source"])
    n_workers = _resolve_n_workers(rand_cfg, n_workers_override)
    blas = _blas_summary()
    step_dirs = []

    with logging_utils.timed_step(log_path, "step3_randomization"):
        log_fn = lambda msg: logging_utils.append_log_line(log_path, msg)  # noqa: E731
        log_fn(
            f"mode={rand_cfg['mode']} n_randomizations={rand_cfg['n_randomizations']} "
            f"seed={rand_cfg['seed']} nn_threshold_um={rand_cfg['nn_threshold']} "
            f"distance_threshold_px={rand_cfg['distance_threshold']} "
            f"reject_object_overlap={rand_cfg['reject_object_overlap']} "
            f"max_overlap_retries={rand_cfg.get('max_overlap_retries', 50)} "
            f"forced_overlap_flag_threshold={rand_cfg.get('forced_overlap_flag_threshold', 0.05)} "
            f"costes_block_px={rand_cfg['costes_block_px']} ccf_shift_range={rand_cfg['ccf_shift_range']} "
            f"n_workers={n_workers} blas={blas}"
        )
        log_fn(
            f"foci_source: gfp={config['foci_source']['gfp']} partner={config['foci_source']['partner']} "
            f"-> {len(variants)} combination(s) this run: {[v.label or 'default' for v in variants]}"
        )
        viz_cfg = rand_cfg.get("viz", {})
        viz_enabled = bool(viz_cfg.get("enabled", False)) and rand_cfg["mode"] == "object"
        viz_nuclei_mode = viz_cfg.get("nuclei", "representative")
        log_fn(
            f"randomization viz (animated filmstrip): enabled={viz_enabled} "
            f"stride={viz_cfg.get('stride', 100)} nuclei={viz_nuclei_mode}"
            + ("" if rand_cfg["mode"] == "object" else " (n/a — centroid mode has no per-focus shapes)")
        )

        # Which images/nuclei get processed is the SAME across every foci-source
        # combination in one invocation (only the foci masks fed into the null
        # test differ per combination below) — resolved once here, against the
        # first variant's own step3_coloc for the representative-preview default,
        # since with only one variant (the common case) that's the only coloc
        # data that exists anyway. Only actually computed when its result can be
        # used (the preview-subset default, or a "representative"-only filmstrip
        # selection) — representative_nuclei() reads Step 3's own M1/M2/foci-count
        # columns via pipeline.figure_panel.select_representative_nuclei, which
        # MOC-only mode's colocalization_per_nucleus.csv doesn't carry, and
        # every --all invocation (run.py's own usage) has no use for it anyway.
        need_rep_pairs = sample_ids is None or (viz_enabled and viz_nuclei_mode != "all")
        rep_pairs = (
            representative_nuclei(run_dir, log_fn, coloc_dir_name=variants[0].step_dir(run_dir, "step3_coloc").name)
            if need_rep_pairs
            else set()
        )

        # None = every nucleus this invocation builds a real result for gets a
        # filmstrip ("all"); a frozenset = only nuclei in it do ("representative",
        # reusing the same one-per-group subset above — or effectively disabled,
        # via an empty set, when viz is off or that subset is unavailable).
        if not viz_enabled:
            filmstrip_nuclei_selector: frozenset[tuple[str, int]] | None = frozenset()
        elif viz_nuclei_mode == "all":
            filmstrip_nuclei_selector = None
        else:
            filmstrip_nuclei_selector = frozenset(rep_pairs)

        if sample_ids is None:
            sample_ids = sorted({sid for sid, _ in rep_pairs}) if rep_pairs else []
            if not sample_ids:
                raise FileNotFoundError(
                    "No representative-nucleus subset available (Step 3 colocalization hasn't run yet) "
                    "and no --sample-id/--all given — nothing to do."
                )
        sample_ids = sorted(
            set(sample_ids)
        )  # fixed order -> deterministic seed assignment below

        root_ss = np.random.SeedSequence(int(rand_cfg["seed"]))
        image_seed_seqs = root_ss.spawn(len(sample_ids))
        seed_by_sample = dict(zip(sample_ids, image_seed_seqs))
        # Same seed-per-sample_id regardless of foci-source combination — each
        # combination's own null test for the same nucleus is reproducible on
        # its own, and comparable across combinations, since neither the image
        # selection nor the RNG seeding depends on which combination is running.

        for v in variants:
            label_note = v.label or "default"
            foci_masks_dir = v.step_dir(run_dir, "step2_foci") / "masks"
            if not foci_masks_dir.exists():
                raise FileNotFoundError(
                    f"Step 2 output not found at {foci_masks_dir} — run step2_ingest_foci.py first."
                )
            step_dir = v.step_dir(run_dir, "step3_randomization")
            hist_dir = step_dir / "histograms"
            ccf_dir = step_dir / "ccf"
            filmstrip_dir = step_dir / "filmstrips"
            partial_dir = step_dir / "_partial"
            partial_dir.mkdir(parents=True, exist_ok=True)
            step_dirs.append(step_dir)

            # Checkpointing: an image already fully processed by a prior invocation
            # (over this same --run-dir / selection / combination) has its own
            # _partial/<sample_id>.csv already on disk — skip re-dispatching it,
            # just fold its rows back in. A partial written before the
            # foci_flag/coverage-accounting rewrite, before the forced-overlap
            # reporting columns were added, or before the M1/M2 object-translation
            # null was added, lacks those columns — treated as stale
            # (re-dispatched), not silently merged as NaN-padded ragged rows into a
            # run whose whole point is guaranteeing those columns exist for every
            # nucleus.
            REQUIRED_PARTIAL_COLUMNS = ("foci_flag", "forced_overlap_flag", "m1_object_observed")
            already_done: list[pd.DataFrame] = []
            to_dispatch: list[str] = []
            n_stale_partials = 0
            for sample_id in sample_ids:
                if sample_id not in manifest_by_id:
                    log_fn(f"WARNING: {sample_id} not in {manifest_path}, skipping")
                    continue
                partial_path = partial_dir / f"{sample_id}.csv"
                if partial_path.exists():
                    partial_df = pd.read_csv(partial_path, encoding="utf-8")
                    if len(partial_df) and any(
                        col not in partial_df.columns for col in REQUIRED_PARTIAL_COLUMNS
                    ):
                        n_stale_partials += 1
                        to_dispatch.append(sample_id)
                    else:
                        already_done.append(partial_df)
                else:
                    to_dispatch.append(sample_id)
            if already_done or n_stale_partials:
                log_fn(
                    f"[{label_note}] resuming: {len(already_done)} image(s) already checkpointed, "
                    f"{n_stale_partials} stale pre-foci_flag checkpoint(s) invalidated and re-queued, "
                    f"{len(to_dispatch)} to do"
                )

            jobs = [
                ImageJob(
                    sample_id=sid,
                    tiff_path=str(manifest_by_id[sid]["tiff_path"]),
                    replicate=int(manifest_by_id[sid]["replicate"]),
                    treatment=manifest_by_id[sid]["treatment"],
                    image_num=manifest_by_id[sid]["image_num"],
                    assay_name=assay_name,
                    red_label=assay_cfg["red_label"],
                    config=config,
                    step1_masks_dir=str(step1_masks_dir),
                    foci_masks_dir=str(foci_masks_dir),
                    hist_dir=str(hist_dir),
                    ccf_dir=str(ccf_dir),
                    filmstrip_dir=str(filmstrip_dir),
                    filmstrip_nuclei=filmstrip_nuclei_selector,
                    image_seed_seq=seed_by_sample[sid],
                )
                for sid in to_dispatch
            ]

            t0 = time.perf_counter()
            n_done = 0
            n_total = len(jobs)
            if jobs:
                with ProcessPoolExecutor(max_workers=n_workers) as pool:
                    futures = {
                        pool.submit(_process_one_image, job): job.sample_id for job in jobs
                    }
                    for fut in as_completed(futures):
                        result = fut.result()
                        sid = result["sample_id"]
                        for line in result["log_lines"]:
                            log_fn(f"[{label_note}] {line}")
                        df_partial = pd.DataFrame(result["rows"])
                        df_partial.to_csv(partial_dir / f"{sid}.csv", index=False, encoding="utf-8")
                        if len(df_partial):
                            already_done.append(df_partial)
                        n_done += 1
                        elapsed = time.perf_counter() - t0
                        rate = n_done / elapsed if elapsed > 0 else 0.0
                        eta = (n_total - n_done) / rate if rate > 0 else float("nan")
                        log_fn(
                            f"[{label_note}] progress: {n_done}/{n_total} images ({rate:.2f} img/s, "
                            f"~{eta:.0f}s remaining, {len(df_partial)} nuclei this image)"
                        )
            elapsed_total = time.perf_counter() - t0

            df = (
                pd.concat(already_done, ignore_index=True)
                if already_done
                else pd.DataFrame()
            )
            csv_path = step_dir / "randomization_per_nucleus.csv"
            df.to_csv(csv_path, index=False, encoding="utf-8")
            n_histograms = len(list(hist_dir.glob("*.png"))) if hist_dir.exists() else 0
            n_ccf = len(list(ccf_dir.glob("*.png"))) if ccf_dir.exists() else 0
            n_filmstrips = len(list(filmstrip_dir.glob("*.js"))) if filmstrip_dir.exists() else 0
            log_fn(
                f"[{label_note}] wrote {csv_path} ({len(df)} nuclei), {n_histograms} histogram(s), "
                f"{n_ccf} CCF plot(s), {n_filmstrips} randomization filmstrip(s)"
            )
            if n_total:
                log_fn(
                    f"[{label_note}] timing: {n_total} image(s) processed in {elapsed_total:.1f}s "
                    f"({n_total / elapsed_total:.2f} img/s) with {n_workers} worker(s), BLAS={blas}"
                )

            # Coverage reconciliation: every nucleus Step 1 selected for the
            # image(s) this invocation actually covers must appear exactly once
            # above, either "ok"/"low_n_gfp_foci" (a real result) or one of the
            # other foci_flag values (an explicit, logged reason) — never
            # silently absent. This is the hard check that proves it.
            counts_path = run_dir / "step1_nuclei" / "nucleus_counts_summary.csv"
            if counts_path.exists():
                step1_counts = pd.read_csv(counts_path, encoding="utf-8")
                step1_total = int(
                    step1_counts[step1_counts["sample_id"].isin(sample_ids)][
                        "n_nuclei"
                    ].sum()
                )
                if step1_total != len(df):
                    log_fn(
                        f"[{label_note}] WARNING: coverage mismatch — Step 1 selected {step1_total} nuclei "
                        f"for the {len(sample_ids)} image(s) covered by this invocation, but "
                        f"randomization accounted for {len(df)}. Every nucleus should get a row "
                        "(real result or an explicit foci_flag) — this gap means something is "
                        "still silently dropping nuclei; investigate before trusting the coverage table below."
                    )
                else:
                    log_fn(
                        f"[{label_note}] coverage check: {step1_total} Step 1 nuclei == {len(df)} "
                        "randomization rows — every nucleus accounted for"
                    )

            table = coverage_table(df)
            log_fn(
                f"[{label_note}] nucleus coverage (per replicate x treatment; "
                "ok + low_n_gfp_foci = real results, everything else = explicit flag):\n"
                + format_coverage_table(table)
            )

            if bool(rand_cfg["reject_object_overlap"]) and rand_cfg["mode"] == "object" and len(df):
                real = df[df["foci_flag"].isin(("ok", "low_n_gfp_foci"))]
                total_draws = real["n_randomizations"].sum()
                if len(real) and total_draws:
                    n_flagged = int(real["forced_overlap_flag"].sum())
                    total_draws_forced = real["n_draws_with_forced_overlap"].sum()
                    total_forced_events = real["n_forced_overlaps"].sum()
                    flag_thresh = float(rand_cfg.get("forced_overlap_flag_threshold", 0.05))
                    log_fn(
                        f"[{label_note}] forced-overlap summary (reject_object_overlap=True, "
                        f"max_overlap_retries={rand_cfg.get('max_overlap_retries', 50)}, {len(real)} nuclei "
                        f"with a real null test): {n_flagged} nuclei flagged (>{flag_thresh:.1%} of draws "
                        f"needed a forced overlap); overall {total_draws_forced}/{total_draws} draws "
                        f"({total_draws_forced / total_draws:.2%}) needed >=1 forced overlap, mean "
                        f"{total_forced_events / total_draws:.4f} forced overlaps/draw across every "
                        "processed nucleus — the non-overlap assumption held for the large majority of "
                        "draws unless stated otherwise above"
                    )

    return step_dirs


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument("--run-dir", required=True)
    parser.add_argument(
        "--sample-id",
        action="append",
        default=None,
        help="Process only this sample_id's nuclei (repeatable). Default: one representative nucleus per (replicate, treatment) group.",
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Process every nucleus in the run instead of the representative subset.",
    )
    parser.add_argument(
        "--n-workers",
        type=int,
        default=None,
        help="Override config.yaml's randomization.n_workers for this invocation.",
    )
    parser.add_argument(
        "--run-full",
        action="store_true",
        default=False,
        help="Also run Costes' randomization, the Van Steensel CCF, and the filmstrip "
        "viewer asset, and write every metric family's null-test columns instead of "
        "only MOC's. Normally passed by run.py; falls back to config.yaml's run.full "
        "when invoked standalone.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    config["run"]["full"] = args.run_full or bool(config["run"]["full"])
    run_dir = Path(args.run_dir)
    log_path = run_dir / "run_log.txt"
    if not log_path.exists():
        log_path = logging_utils.start_run_log(run_dir, config, int(config["seed"]))

    if args.sample_id:
        sample_ids = args.sample_id
    elif args.all:
        manifest_df = pd.read_csv(run_dir / "step1_nuclei" / "sample_manifest.csv", encoding="utf-8")
        sample_ids = sorted(manifest_df["sample_id"].unique())
    else:
        sample_ids = (
            None  # representative subset, resolved inside run_step3_randomization
        )

    step_dirs = run_step3_randomization(
        config, run_dir, log_path, sample_ids, args.n_workers
    )
    for step_dir in step_dirs:
        print(f"\nStep 3b output: {step_dir}")
        csv_path = step_dir / "randomization_per_nucleus.csv"
        print(f"randomization_per_nucleus.csv: {csv_path}")

        df = pd.read_csv(csv_path, encoding="utf-8")
        print(
            "\nNucleus coverage (per replicate x treatment; "
            "ok + low_n_gfp_foci = real results, everything else = explicit flag):"
        )
        print(format_coverage_table(coverage_table(df)))

    print(f"\nrun_dir={run_dir}")


if __name__ == "__main__":
    main()
