"""Publication-style representative-image panels.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Styled to match the IF panel layout in Massah et al. (EMBO Mol Med) — see
reference_figures/massah_IF_panel_style.png: white figure background, small
square black tiles with thin white gaps between them, two condition
super-headers (VEH / DHT) each centered over a thin rule and its own block of
channel sub-columns (DAPI | GFP | <partner> | Merge, Colocalization optional),
plain-text replicate row labels on the left, a scale bar drawn inside every
tile plus one "Scale Bar: 5 um" caption at the bottom-right of the whole
panel, and an optional single panel letter (A, B, ...) top-left outside the
grid. Channels themselves keep this lab's existing convention:
ROI-percentile-normalized DAPI=blue / GFP=green / red-channel partner=red,
and an additive 3-colour merge.

Layout: rows = replicates; two condition super-blocks (VEH, DHT), each with
its own DAPI | GFP | <partner> | [Coloc] | Merge sub-columns — one row shows
that replicate's VEH representative next to its DHT representative.

Representative-nucleus selection: the nucleus whose (M1, M2) is JOINTLY closest
to its group's own mean, by combined z-score distance
(sqrt(z_M1**2 + z_M2**2)) — "most typical", not cherry-picked. Nuclei with zero
foci in either channel, or NaN M1/M2, are excluded from consideration first
(no real colocalization signal to be representative of). The chosen nucleus's
own M1/M2 percentile rank within its group is logged alongside it so the choice
is checkable, not just asserted.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Callable

import matplotlib

matplotlib.use("Agg")
import matplotlib.colors as mcolors
import matplotlib.gridspec as gridspec
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from skimage import measure

from pipeline import io_utils

CROP_SIZE_UM = 25.0
# Fixed square crop centred on the nucleus centroid, same size for every row —
# matches the reference project's CROP_SIZE_UM (25 um -> ~317x317 px at this
# dataset's 0.0788 um/px), generous enough to show "a little surrounding
# context" around the selected nucleus without being so wide neighbouring
# nuclei dominate the frame.
SCALEBAR_UM = 5.0
EXPORT_DPI = 300

CMAP_DAPI = mcolors.LinearSegmentedColormap.from_list("dapi", ["black", "blue"])
CMAP_GFP = mcolors.LinearSegmentedColormap.from_list("gfp", ["black", "#00ff44"])
CMAP_RED = mcolors.LinearSegmentedColormap.from_list("red_ch", ["black", "#ff3333"])
CMAP_COLOC = mcolors.LinearSegmentedColormap.from_list("coloc_lavender", ["black", "#C4A0FF"])

# Default sub-column set per condition block — DAPI / GFP / partner / Merge,
# matching the reference's tight "DAPI / marker / Merge" look (we have two
# markers, GFP and the red-channel partner, so one extra column). "Coloc" is
# opt-in only (include_coloc=True) since the reference figure doesn't have it.
DEFAULT_COLUMNS = ["DAPI", "GFP", "Red", "Merged"]
COLOC_COLUMN = "Coloc"
COLUMN_DISPLAY = {"DAPI": "DAPI", "GFP": "GFP", "Coloc": "Coloc", "Merged": "Merge"}
# "Red"'s display label is the assay's own red_label (MED1/RNAPOLII/PLA), set
# per call in build_representative_panel — not a fixed constant.
CONDITION_ORDER = ["VEH", "DHT"]

TILE_IN = 1.6
LABEL_COL_IN = 0.7
HEADER_ROW_IN = 0.30
# EXPORT_DPI above is a FLOOR, not the literal render DPI: required_tile_dpi()
# scales it up whenever a crop's native pixel size would otherwise be
# downsampled to fit TILE_IN inches at this floor — see that function.


# ─────────────────────────────────────────────────────────────────────────────
# Representative-nucleus selection
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class RepresentativeNucleus:
    sample_id: str
    nucleus_id: int
    replicate: int
    treatment: str
    m1: float
    m2: float
    m1_percentile: float
    m2_percentile: float
    z_distance: float
    n_candidates: int


def _zscore(values: np.ndarray) -> np.ndarray:
    std = values.std(ddof=0)
    if std == 0:
        return np.zeros_like(values)
    return (values - values.mean()) / std


def _percentile_rank(values: np.ndarray, value: float) -> float:
    return float((values <= value).sum()) / len(values) * 100.0


def select_representative_nuclei(
    nucleus_df: pd.DataFrame, log_fn: Callable[[str], None] = print
) -> list[RepresentativeNucleus]:
    """One representative nucleus per (replicate, treatment) group present in
    `nucleus_df` (Step 3's colocalization_per_nucleus.csv). Excludes nuclei
    with zero foci in either channel or NaN M1/M2 first, then picks the one
    whose (M1, M2) is jointly closest to the group's own mean.
    """
    usable = nucleus_df[
        (nucleus_df["n_gfp_foci"] > 0)
        & (nucleus_df["n_partner_foci"] > 0)
        & nucleus_df["M1"].notna()
        & nucleus_df["M2"].notna()
    ].copy()

    reps: list[RepresentativeNucleus] = []
    for (replicate, treatment), group in usable.groupby(["replicate", "treatment"], sort=True):
        if len(group) == 0:
            continue
        m1_vals = group["M1"].to_numpy(dtype=float)
        m2_vals = group["M2"].to_numpy(dtype=float)
        dist = np.sqrt(_zscore(m1_vals) ** 2 + _zscore(m2_vals) ** 2)
        best_pos = int(np.argmin(dist))
        row = group.iloc[best_pos]

        rep = RepresentativeNucleus(
            sample_id=str(row["sample_id"]),
            nucleus_id=int(row["nucleus_id"]),
            replicate=int(replicate),
            treatment=str(treatment),
            m1=float(row["M1"]),
            m2=float(row["M2"]),
            m1_percentile=_percentile_rank(m1_vals, row["M1"]),
            m2_percentile=_percentile_rank(m2_vals, row["M2"]),
            z_distance=float(dist[best_pos]),
            n_candidates=len(group),
        )
        reps.append(rep)
        log_fn(
            f"representative nucleus for replicate {replicate} {treatment}: "
            f"{rep.sample_id} nucleus {rep.nucleus_id} "
            f"(M1={rep.m1:.3f} [{rep.m1_percentile:.0f}th pct of group], "
            f"M2={rep.m2:.3f} [{rep.m2_percentile:.0f}th pct of group], "
            f"joint z-distance to group mean={rep.z_distance:.2f}, "
            f"chosen from {rep.n_candidates} candidate nucleus/nuclei)"
        )

    treat_rank = {"VEH": 0, "DHT": 1}
    reps.sort(key=lambda r: (r.replicate, treat_rank.get(r.treatment, 99)))
    return reps


# ─────────────────────────────────────────────────────────────────────────────
# Per-nucleus crop loading
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class NucleusCrop:
    dapi: np.ndarray
    gfp: np.ndarray
    partner: np.ndarray
    nucleus_mask: np.ndarray
    gfp_foci: np.ndarray
    partner_foci: np.ndarray
    pixel_size_um: float


def _crop_bounds(mask: np.ndarray, crop_half: int) -> tuple[int, int, int, int]:
    """(r0, r1, c0, c1) for a fixed square crop centred on mask's centroid.
    May extend outside the image; _extract_padded handles that.
    """
    rows, cols = np.where(mask)
    if len(rows) == 0:
        H, W = mask.shape
        cr, cc = H // 2, W // 2
    else:
        cr, cc = int(round(rows.mean())), int(round(cols.mean()))
    side = crop_half * 2
    r0 = cr - crop_half
    return r0, r0 + side, cc - crop_half, cc - crop_half + side


def _extract_padded(arr: np.ndarray, r0: int, r1: int, c0: int, c1: int) -> np.ndarray:
    H, W = arr.shape[:2]
    out = np.zeros((r1 - r0, c1 - c0), dtype=arr.dtype)
    src_r0, src_r1 = max(0, r0), min(H, r1)
    src_c0, src_c1 = max(0, c0), min(W, c1)
    if src_r1 <= src_r0 or src_c1 <= src_c0:
        return out
    dst_r0, dst_c0 = src_r0 - r0, src_c0 - c0
    out[dst_r0 : dst_r0 + (src_r1 - src_r0), dst_c0 : dst_c0 + (src_c1 - src_c0)] = arr[
        src_r0:src_r1, src_c0:src_c1
    ]
    return out


def load_nucleus_crop(
    run_dir: Path,
    config: dict,
    assay_name: str,
    manifest_row: pd.Series,
    nucleus_id: int,
    crop_size_um: float = CROP_SIZE_UM,
    foci_masks_dir: Path | None = None,
) -> NucleusCrop:
    """Load a fixed-size crop (centred on the nucleus centroid) of the raw TIFF
    channels, this nucleus's own boolean mask, and its GFP/partner foci masks —
    all at the same crop window, reconstructed from Step 1/2's already-written
    per-run outputs (no re-ingest). `foci_masks_dir` defaults to
    `run_dir/step2_foci/masks` (this run's single/default foci-source
    combination); pass a foci_source.FociSourceVariant's own
    `v.step_dir(run_dir, "step2_foci") / "masks"` to build a panel from a
    specific combination when config.yaml's foci_source picked more than one.
    """
    from pipeline import config as config_mod

    sample_id = manifest_row["sample_id"]
    replicate = int(manifest_row["replicate"])
    loaded = io_utils.load_tiff(Path(manifest_row["tiff_path"]), config, assay_name, replicate)
    dapi_idx = config_mod.channel_index(config, "dapi")
    gfp_idx = config_mod.channel_index(config, "gfp")
    partner_idx = config_mod.channel_index(config, "partner")

    label_mask = tifffile.imread(run_dir / "step1_nuclei" / "masks" / f"{sample_id}_selected.tif")
    regions_by_id = {r.label: r for r in measure.regionprops(label_mask)}
    region = regions_by_id[nucleus_id]
    y0, x0, y1, x1 = region.bbox

    if foci_masks_dir is None:
        foci_masks_dir = run_dir / "step2_foci" / "masks"

    H, W = label_mask.shape
    gfp_foci_full = np.zeros((H, W), dtype=bool)
    partner_foci_full = np.zeros((H, W), dtype=bool)
    gfp_foci_path = foci_masks_dir / f"{sample_id}_n{nucleus_id}_gfp_foci.tif"
    partner_foci_path = foci_masks_dir / f"{sample_id}_n{nucleus_id}_partner_foci.tif"
    if gfp_foci_path.exists():
        gfp_foci_full[y0:y1, x0:x1] = tifffile.imread(gfp_foci_path) > 0
    if partner_foci_path.exists():
        partner_foci_full[y0:y1, x0:x1] = tifffile.imread(partner_foci_path) > 0

    nucleus_mask_full = label_mask == nucleus_id
    px = loaded.pixel_size_um
    crop_half = max(1, int(round(crop_size_um / 2.0 / px)))
    r0, r1, c0, c1 = _crop_bounds(nucleus_mask_full, crop_half)

    return NucleusCrop(
        dapi=_extract_padded(loaded.array[dapi_idx], r0, r1, c0, c1),
        gfp=_extract_padded(loaded.array[gfp_idx], r0, r1, c0, c1),
        partner=_extract_padded(loaded.array[partner_idx], r0, r1, c0, c1),
        nucleus_mask=_extract_padded(nucleus_mask_full, r0, r1, c0, c1),
        gfp_foci=_extract_padded(gfp_foci_full, r0, r1, c0, c1),
        partner_foci=_extract_padded(partner_foci_full, r0, r1, c0, c1),
        pixel_size_um=px,
    )


def required_tile_dpi(
    crops: list[NucleusCrop], tile_in: float = TILE_IN, floor_dpi: float = EXPORT_DPI
) -> float:
    """The rendering DPI a panel needs so every tile shows its crop at native
    pixel resolution or larger — never downsampled, only ever 1:1 or upscaled.

    Each crop is a square array of native pixels straight from the raw TIFF
    (`load_nucleus_crop` never resizes); at a fixed `tile_in` inches per tile,
    the pixel density (dpi) has to be at least `native_px / tile_in` or the
    renderer would have to throw away real pixel data to fit. Native crop size
    can differ slightly tile to tile (per-image OME pixel size isn't always
    identical across a dataset), so this takes the LARGEST native side across
    every crop in the panel and solves for that. Never returns less than
    `floor_dpi`, so a panel whose crops are unusually small still exports at
    solid print quality rather than literally 1:1.

    Every raster export this panel produces (the PNG, and the PDF/.ai the
    matplotlib figure's images get rasterized into) must be saved with this
    same dpi — see save_representative_panel and build_representative_panels.py's
    own PDF savefig call. Passing mismatched dpi values to those two save
    calls is exactly the bug this function exists to prevent: the PNG path
    always specified an explicit dpi, but the PDF path silently fell back to
    matplotlib's low default figure dpi and downsampled every embedded image.
    """
    if not crops:
        return floor_dpi
    max_native_px = max(max(c.dapi.shape) for c in crops)
    needed_dpi = max_native_px / tile_in
    return max(floor_dpi, needed_dpi)


# ─────────────────────────────────────────────────────────────────────────────
# ROI-percentile normalization (matches export_2d.py's _roi_norm exactly)
# ─────────────────────────────────────────────────────────────────────────────


def _roi_norm(arr: np.ndarray, mask: np.ndarray) -> np.ndarray:
    """Normalize arr to [0, 1] using only the 0.5th-99.5th percentile of the
    pixels inside `mask` (the nucleus) as black/white points — so foci are
    visible regardless of a field's absolute brightness, matched exactly to
    the reference project's per-image ROI normalization.
    """
    roi = arr[mask].astype(float)
    if roi.size == 0 or roi.max() == roi.min():
        mn, mx = 0.0, float(arr.max()) if arr.max() > 0 else 1.0
    else:
        mn = float(np.percentile(roi, 0.5))
        mx = float(np.percentile(roi, 99.5))
    if mx == mn:
        return np.zeros_like(arr, dtype=float)
    return np.clip((arr.astype(float) - mn) / (mx - mn), 0, 1)


# ─────────────────────────────────────────────────────────────────────────────
# Per-panel drawing helpers
# ─────────────────────────────────────────────────────────────────────────────


def _add_tile_scalebar(ax, pixel_size_um: float, image_width_px: int) -> None:
    """A short white scale bar drawn directly inside the tile (lower-left) —
    no text label here (that would repeat once per tile); the one shared
    "Scale Bar: 5 um" caption is added once for the whole panel instead. Bar
    length is computed in real pixels from this crop's own pixel_size_um,
    then expressed as an axes-fraction so it doesn't depend on getting the
    imshow extent/transform exactly right.
    """
    bar_len_px = SCALEBAR_UM / pixel_size_um
    frac = bar_len_px / image_width_px
    x0, y0 = 0.06, 0.08
    ax.plot(
        [x0, x0 + frac],
        [y0, y0],
        transform=ax.transAxes,
        color="white",
        linewidth=2.5,
        solid_capstyle="butt",
        zorder=5,
    )


def _render_column(ax, crop: NucleusCrop, column: str) -> None:
    """Draw one column into `ax`: colorized image on a black tile background
    and a per-tile scale bar.
    """
    ax.set_facecolor("black")
    mask = crop.nucleus_mask

    if column == "DAPI":
        ax.imshow(_roi_norm(crop.dapi, mask), cmap=CMAP_DAPI, interpolation="nearest", vmin=0, vmax=1)
    elif column == "GFP":
        ax.imshow(_roi_norm(crop.gfp, mask), cmap=CMAP_GFP, interpolation="nearest", vmin=0, vmax=1)
    elif column == "Red":
        ax.imshow(_roi_norm(crop.partner, mask), cmap=CMAP_RED, interpolation="nearest", vmin=0, vmax=1)
    elif column == "Coloc":
        # The cellSens foci overlap mask (no dilation) — pixels where a GFP
        # focus and a partner focus overlap, per the pipeline's own already-
        # written per-nucleus foci masks. Binary, not a continuous intensity.
        coloc = (crop.gfp_foci & crop.partner_foci).astype(float)
        ax.imshow(coloc, cmap=CMAP_COLOC, interpolation="nearest", vmin=0, vmax=1)
    elif column == "Merged":
        dapi_n, gfp_n, red_n = (
            _roi_norm(crop.dapi, mask),
            _roi_norm(crop.gfp, mask),
            _roi_norm(crop.partner, mask),
        )
        rgb = np.zeros((*dapi_n.shape, 3), dtype=np.float32)
        rgb[:, :, 2], rgb[:, :, 1], rgb[:, :, 0] = dapi_n, gfp_n, red_n
        ax.imshow(np.clip(rgb, 0, 1), interpolation="nearest")
    else:
        raise ValueError(f"unknown column {column!r}")

    ax.axis("off")
    _add_tile_scalebar(ax, crop.pixel_size_um, crop.dapi.shape[1])


def _blank_tile(ax) -> None:
    """Grid slot for a (replicate, treatment) combination with no
    representative nucleus — an empty black tile, same as a real one minus
    the image/scale bar, so the grid stays aligned rather than leaving a gap
    or crashing.
    """
    ax.set_facecolor("black")
    ax.axis("off")


# ─────────────────────────────────────────────────────────────────────────────
# Panel assembly
# ─────────────────────────────────────────────────────────────────────────────


def build_representative_panel(
    reps: list[RepresentativeNucleus],
    crops: list[NucleusCrop],
    red_label: str,
    include_coloc: bool = False,
    panel_letter: str | None = None,
    log_fn: Callable[[str], None] | None = None,
) -> plt.Figure:
    """Assemble the Massah-et-al.-style composite: rows = replicates, two
    condition super-blocks (VEH, DHT) each centered over a thin rule, with
    DAPI | GFP | <red_label> | [Coloc] | Merge sub-columns underneath — one
    row shows a replicate's VEH representative next to its DHT one.

    `reps`/`crops` are the same flat, parallel per-(replicate, treatment)
    lists `select_representative_nuclei()`/its loaded crops already produce;
    this function regroups them into the 2D grid. A (replicate, treatment)
    combination with no representative (e.g. a replicate missing one
    treatment) renders as an empty black tile rather than raising or
    shifting the grid.
    """
    by_key = {(rep.replicate, rep.treatment): (rep, crop) for rep, crop in zip(reps, crops)}
    replicates = sorted({rep.replicate for rep in reps})
    present_treatments = {rep.treatment for rep in reps}
    treatments = [t for t in CONDITION_ORDER if t in present_treatments]
    treatments += sorted(present_treatments - set(treatments))

    columns = list(DEFAULT_COLUMNS)
    if include_coloc:
        columns.insert(-1, COLOC_COLUMN)  # ... Coloc, Merge (Merge stays last)
    col_display = dict(COLUMN_DISPLAY)
    col_display["Red"] = red_label

    n_cols_per_block = len(columns)
    n_blocks = len(treatments)
    n_rows = len(replicates)
    n_image_cols = n_blocks * n_cols_per_block
    n_grid_cols = 1 + n_image_cols
    n_grid_rows = 2 + n_rows  # condition super-header row, sub-header row, data rows

    fig_w = LABEL_COL_IN + TILE_IN * n_image_cols
    fig_h = 2 * HEADER_ROW_IN + TILE_IN * n_rows
    fig = plt.figure(figsize=(fig_w, fig_h))
    fig.patch.set_facecolor("white")

    gs = gridspec.GridSpec(
        n_grid_rows,
        n_grid_cols,
        height_ratios=[HEADER_ROW_IN / TILE_IN, HEADER_ROW_IN / TILE_IN] + [1.0] * n_rows,
        width_ratios=[LABEL_COL_IN / TILE_IN] + [1.0] * n_image_cols,
        hspace=0.06,
        wspace=0.04,
        figure=fig,
    )

    if panel_letter:
        fig.text(
            0.01,
            0.99,
            panel_letter,
            color="black",
            fontsize=16,
            fontweight="bold",
            fontfamily="Arial",
            ha="left",
            va="top",
        )

    for b, treatment in enumerate(treatments):
        c0 = 1 + b * n_cols_per_block
        c1 = c0 + n_cols_per_block
        ax = fig.add_subplot(gs[0, c0:c1])
        ax.axis("off")
        ax.text(
            0.5,
            0.25,
            treatment,
            ha="center",
            va="bottom",
            color="black",
            fontsize=11,
            fontweight="bold",
            fontfamily="Arial",
            transform=ax.transAxes,
        )
        ax.plot([0.03, 0.97], [0.0, 0.0], transform=ax.transAxes, color="0.35", linewidth=0.9, clip_on=False)

    for b in range(n_blocks):
        for ci, column in enumerate(columns):
            gc = 1 + b * n_cols_per_block + ci
            ax = fig.add_subplot(gs[1, gc])
            ax.axis("off")
            ax.text(
                0.5,
                0.5,
                col_display[column],
                ha="center",
                va="center",
                color="black",
                fontsize=9,
                fontfamily="Arial",
                transform=ax.transAxes,
            )

    for r, replicate in enumerate(replicates):
        ax_label = fig.add_subplot(gs[2 + r, 0])
        ax_label.axis("off")
        ax_label.text(
            0.5,
            0.5,
            f"Rep{replicate}",
            ha="center",
            va="center",
            color="black",
            fontsize=9,
            fontfamily="Arial",
            transform=ax_label.transAxes,
        )

        for b, treatment in enumerate(treatments):
            entry = by_key.get((replicate, treatment))
            if entry is None and log_fn:
                log_fn(f"representative panel: no {treatment} representative for replicate {replicate} — blank tile(s)")
            for ci, column in enumerate(columns):
                gc = 1 + b * n_cols_per_block + ci
                ax = fig.add_subplot(gs[2 + r, gc])
                if entry is None:
                    _blank_tile(ax)
                else:
                    _, crop = entry
                    _render_column(ax, crop, column)

    fig.text(
        0.995,
        0.005,
        f"Scale Bar: {SCALEBAR_UM:g} µm",
        color="black",
        fontsize=9,
        fontfamily="Arial",
        ha="right",
        va="bottom",
    )

    return fig


def save_representative_panel(fig: plt.Figure, out_path: Path, dpi: float = EXPORT_DPI) -> None:
    """`dpi` should be `required_tile_dpi(crops)` from the same crops the
    figure was built from (the caller computes it once and reuses it for
    every raster export of this figure) — EXPORT_DPI is only a floor for
    panels whose native crops are small enough not to need more.
    """
    out_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_path, dpi=dpi, bbox_inches="tight", pad_inches=0.06, facecolor="white")
    plt.close(fig)
