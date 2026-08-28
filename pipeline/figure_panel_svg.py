"""Editable-vector representative panels: the SAME layout/content as
pipeline/figure_panel.py's matplotlib PNG, but as an SVG where each channel
tile's image is a LINKED external TIFF (`<image href="...">`) rather than
embedded — Illustrator opens the SVG with fully relinkable, full-quality
images, while every label and scale bar stays a genuine editable vector
object (text/line elements, not baked into a raster).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Deliberately NOT matplotlib's own SVG backend (`fig.savefig(..., format="svg")`)
— that embeds every `imshow()` raster as base64 PNG data inside the SVG,
exactly what this exists to avoid. Hand-builds the SVG XML directly instead,
reusing figure_panel.py's own layout constants/dataclasses/crop-normalization
(`RepresentativeNucleus`, `NucleusCrop`, `_roi_norm`, `CONDITION_ORDER`,
`DEFAULT_COLUMNS`, etc.) so the two outputs can never quietly drift apart in
WHICH nucleus/crop/layout they show — only HOW each tile's pixels reach the
page (linked TIFF vs baked-in raster) differs.

TIFF crops are the SAME colourised RGB image the PNG panel shows in that
tile (ROI-normalized, colour-mapped per channel, or the additive merge) — not
the raw greyscale sensor data — so relinking the SVG in Illustrator looks
identical to the PNG at a glance, just editable, and at the crop's own native
pixel resolution (no re-raster/downsampling — "full quality" is automatic
since this IS the full-resolution data, just re-saved).
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from pathlib import Path
from typing import Callable

import matplotlib.colors as mcolors
import numpy as np
import tifffile

from pipeline.figure_panel import (
    COLOC_COLUMN,
    COLUMN_DISPLAY,
    CONDITION_ORDER,
    DEFAULT_COLUMNS,
    HEADER_ROW_IN,
    LABEL_COL_IN,
    SCALEBAR_UM,
    TILE_IN,
    NucleusCrop,
    RepresentativeNucleus,
    _roi_norm,
)

SVG_NS = "http://www.w3.org/2000/svg"
XLINK_NS = "http://www.w3.org/1999/xlink"
ET.register_namespace("", SVG_NS)
ET.register_namespace("xlink", XLINK_NS)

# SVG "CSS px" per matplotlib inch — an arbitrary but fixed scale that keeps
# this layout visually proportional to the PNG panel (same TILE_IN etc.),
# not a claim about a specific print DPI (the linked TIFFs carry the real
# resolution; this SVG is a vector canvas, unitless in the print sense).
PX_PER_IN = 96.0
TILE_PX = TILE_IN * PX_PER_IN
LABEL_COL_PX = LABEL_COL_IN * PX_PER_IN
HEADER_ROW_PX = HEADER_ROW_IN * PX_PER_IN

_DAPI_RGB = np.array(mcolors.to_rgb("blue"))
_GFP_RGB = np.array(mcolors.to_rgb("#00ff44"))
_RED_RGB = np.array(mcolors.to_rgb("#ff3333"))
_COLOC_RGB = np.array(mcolors.to_rgb("#C4A0FF"))


def _svg_tag(name: str) -> str:
    return f"{{{SVG_NS}}}{name}"


def _colorize(gray01: np.ndarray, rgb: np.ndarray) -> np.ndarray:
    """gray01: 2D float [0,1] -> uint8 HxWx3, the same "black-to-colour"
    linear mapping as figure_panel.py's CMAP_DAPI/CMAP_GFP/CMAP_RED/CMAP_COLOC
    (`LinearSegmentedColormap.from_list("x", ["black", color])` IS exactly
    `gray * color`), so pixel colours match the PNG panel exactly.
    """
    rgb_arr = gray01[..., None] * rgb[None, None, :]
    return np.clip(rgb_arr * 255.0 + 0.5, 0, 255).astype(np.uint8)


def _tile_rgb(crop: NucleusCrop, column: str) -> np.ndarray:
    """The RGB image for one tile — same _roi_norm + colour convention as
    figure_panel.py's _render_column, computed as an actual array here
    (rather than via ax.imshow(cmap=...)) since this needs real pixels to
    write to a TIFF file, not just something matplotlib can display.
    """
    mask = crop.nucleus_mask
    if column == "DAPI":
        return _colorize(_roi_norm(crop.dapi, mask), _DAPI_RGB)
    if column == "GFP":
        return _colorize(_roi_norm(crop.gfp, mask), _GFP_RGB)
    if column == "Red":
        return _colorize(_roi_norm(crop.partner, mask), _RED_RGB)
    if column == COLOC_COLUMN:
        coloc = (crop.gfp_foci & crop.partner_foci).astype(float)
        return _colorize(coloc, _COLOC_RGB)
    if column == "Merged":
        dapi_n, gfp_n, red_n = (
            _roi_norm(crop.dapi, mask),
            _roi_norm(crop.gfp, mask),
            _roi_norm(crop.partner, mask),
        )
        rgb = np.stack([red_n, gfp_n, dapi_n], axis=-1)
        return np.clip(rgb * 255.0 + 0.5, 0, 255).astype(np.uint8)
    raise ValueError(f"unknown column {column!r}")


def _scalebar_line(pixel_size_um: float, crop_width_px: int, tile_px: float) -> tuple[float, float, float, float]:
    """(x0, y0, x1, y1) in tile-local SVG coords for the same lower-left
    scale bar figure_panel.py's _add_tile_scalebar draws — identical
    fraction-of-tile-width formula, emitted as an SVG line instead of a
    matplotlib axes-fraction transform.
    """
    bar_len_px = SCALEBAR_UM / pixel_size_um
    frac = bar_len_px / crop_width_px
    x0 = 0.06 * tile_px
    x1 = x0 + frac * tile_px
    y = (1 - 0.08) * tile_px
    return x0, y, x1, y


def _add_rect(parent, x, y, w, h, fill) -> None:
    ET.SubElement(parent, _svg_tag("rect"), {"x": f"{x:.2f}", "y": f"{y:.2f}", "width": f"{w:.2f}", "height": f"{h:.2f}", "fill": fill})


def _add_line(parent, x1, y1, x2, y2, color, width, **extra) -> None:
    attrs = {
        "x1": f"{x1:.2f}", "y1": f"{y1:.2f}", "x2": f"{x2:.2f}", "y2": f"{y2:.2f}",
        "stroke": color, "stroke-width": f"{width:.2f}",
    }
    attrs.update(extra)
    ET.SubElement(parent, _svg_tag("line"), attrs)


def _add_text(parent, x, y, text, size, weight="normal", anchor="middle") -> None:
    el = ET.SubElement(
        parent, _svg_tag("text"),
        {
            "x": f"{x:.2f}", "y": f"{y:.2f}", "font-family": "Arial, Helvetica, sans-serif",
            "font-size": f"{size:.1f}", "font-weight": weight, "text-anchor": anchor,
            "fill": "black", "dominant-baseline": "middle",
        },
    )
    el.text = text


def _add_image(parent, href: str, x, y, w, h) -> None:
    el = ET.SubElement(
        parent, _svg_tag("image"),
        {
            "x": f"{x:.2f}", "y": f"{y:.2f}", "width": f"{w:.2f}", "height": f"{h:.2f}",
            "preserveAspectRatio": "none", "href": href,
        },
    )
    el.set(f"{{{XLINK_NS}}}href", href)  # also set for older/Illustrator-style SVG1.1 readers


def build_representative_panel_svg(
    reps: list[RepresentativeNucleus],
    crops: list[NucleusCrop],
    red_label: str,
    images_dir: Path,
    include_coloc: bool = False,
    panel_letter: str | None = None,
    log_fn: Callable[[str], None] | None = None,
) -> tuple[str, list[Path]]:
    """Builds the SVG (returned as a string — caller writes it wherever it
    wants) and writes one TIFF per tile into `images_dir` (created if
    needed). The SVG's `<image>` hrefs are `"{images_dir.name}/{filename}"` —
    a RELATIVE path assuming the caller saves the .svg text into
    `images_dir.parent` (same convention figure_panel.py's PNG/its caller
    use for output locations). Returns (svg_text, tiff_paths_written).
    """
    log = log_fn or (lambda _msg: None)
    images_dir = Path(images_dir)
    images_dir.mkdir(parents=True, exist_ok=True)

    by_key = {(rep.replicate, rep.treatment): (rep, crop) for rep, crop in zip(reps, crops)}
    replicates = sorted({rep.replicate for rep in reps})
    present_treatments = {rep.treatment for rep in reps}
    treatments = [t for t in CONDITION_ORDER if t in present_treatments]
    treatments += sorted(present_treatments - set(treatments))

    columns = list(DEFAULT_COLUMNS)
    if include_coloc:
        columns.insert(-1, COLOC_COLUMN)
    col_display = dict(COLUMN_DISPLAY)
    col_display["Red"] = red_label

    n_cols_per_block = len(columns)
    n_blocks = len(treatments)
    n_rows = len(replicates)
    n_image_cols = n_blocks * n_cols_per_block

    fig_w = LABEL_COL_PX + TILE_PX * n_image_cols
    fig_h = 2 * HEADER_ROW_PX + TILE_PX * n_rows

    root = ET.Element(
        _svg_tag("svg"),
        {
            "width": f"{fig_w:.2f}", "height": f"{fig_h:.2f}",
            "viewBox": f"0 0 {fig_w:.2f} {fig_h:.2f}",
            "version": "1.1",
        },
    )
    _add_rect(root, 0, 0, fig_w, fig_h, "white")

    if panel_letter:
        _add_text(root, 4, 16, panel_letter, size=20, weight="bold", anchor="start")

    # Condition super-headers (treatment name + thin rule), one block per treatment.
    for b, treatment in enumerate(treatments):
        bx = LABEL_COL_PX + b * n_cols_per_block * TILE_PX
        bw = n_cols_per_block * TILE_PX
        _add_text(root, bx + bw / 2, HEADER_ROW_PX * 0.55, treatment, size=13, weight="bold")
        _add_line(root, bx + bw * 0.03, HEADER_ROW_PX, bx + bw * 0.97, HEADER_ROW_PX, "#595959", 1.1)

    # Column sub-headers (DAPI / GFP / <red_label> / [Coloc] / Merge).
    for b in range(n_blocks):
        for ci, column in enumerate(columns):
            cx = LABEL_COL_PX + (b * n_cols_per_block + ci) * TILE_PX + TILE_PX / 2
            _add_text(root, cx, HEADER_ROW_PX * 1.65, col_display[column], size=10)

    tiff_paths: list[Path] = []
    for r, replicate in enumerate(replicates):
        row_y = 2 * HEADER_ROW_PX + r * TILE_PX
        _add_text(root, LABEL_COL_PX / 2, row_y + TILE_PX / 2, f"Rep{replicate}", size=10)

        for b, treatment in enumerate(treatments):
            entry = by_key.get((replicate, treatment))
            if entry is None:
                log(f"representative panel (svg): no {treatment} representative for replicate {replicate} — blank tile(s)")
            for ci, column in enumerate(columns):
                tile_x = LABEL_COL_PX + (b * n_cols_per_block + ci) * TILE_PX
                g = ET.SubElement(root, _svg_tag("g"), {"transform": f"translate({tile_x:.2f},{row_y:.2f})"})
                _add_rect(g, 0, 0, TILE_PX, TILE_PX, "black")
                if entry is None:
                    continue
                rep, crop = entry
                rgb = _tile_rgb(crop, column)
                filename = f"Rep{replicate}_{treatment}_{column}.tif"
                tiff_path = images_dir / filename
                tifffile.imwrite(tiff_path, rgb, photometric="rgb")
                tiff_paths.append(tiff_path)
                href = f"{images_dir.name}/{filename}"
                _add_image(g, href, 0, 0, TILE_PX, TILE_PX)
                x0, y0, x1, y1 = _scalebar_line(crop.pixel_size_um, crop.dapi.shape[1], TILE_PX)
                _add_line(g, x0, y0, x1, y1, "white", 2.5, **{"stroke-linecap": "butt"})

    _add_text(
        root, fig_w - 4, fig_h - 6, f"Scale Bar: {SCALEBAR_UM:g} µm", size=10, anchor="end",
    )

    svg_text = "<?xml version='1.0' encoding='UTF-8'?>\n" + ET.tostring(root, encoding="unicode")
    log(f"wrote {len(tiff_paths)} linked TIFF crop(s) to {images_dir}")
    return svg_text, tiff_paths
