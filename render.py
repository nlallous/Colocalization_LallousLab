#!/usr/bin/env python3
"""Pre-renders checkpoint-viewer panels for a pipeline run.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Reads results_root/YYMMDD_HHMMSS/ (one self-contained folder per run, directly
under results_root — see pipeline/logging_utils.new_run_dir) and writes that
SAME run folder's viewer/ subfolder, so results and viewer for a run always
travel together in one self-contained, zippable directory:
  YYMMDD_HHMMSS/
    step1_nuclei/ ... step4_summary/    (already existed; untouched by this script)
    viewer/
      index.html      (copied from ../../viewer/index.html, unchanged per run)
      manifest.js      (var MANIFEST = {...};)
      gallery/<step>/<stem>/<panel>.png

Per step (one item per selected nucleus for steps 1-3; there is no image-level
segmentation review or QC gate — every nucleus is the analyst's own selection):
  step1_nuclei   panelType=channels_overlay:  dapi/gfp/red/merge crops + a
                                               per-nucleus selection overlay, all
                                               freshly rendered straight into
                                               gallery/ (no step-folder source to
                                               copy from — this IS their one copy)
  step2_foci     panelType=channels_overlay:  same 4 channel panels (reused from
                                               step1's crop, same nucleus/bbox) +
                                               overlay.png, COPIED IN from
                                               step2_foci/overlays/ (see `_copy_rel`)
  step3_coloc    panelType=channels_overlay:  same, overlay.png copied in from
                                               step3_coloc/overlays/ (coloc highlight)
  step4_summary  panelType=single:            plot.png copied in from
                                               graphs/{combined_replicates,per_assay}/

Every manifest srcOverride path points somewhere INSIDE viewer/gallery/ — either a
panel rendered straight there (step1's crops/overlay, which have no step-folder
source to begin with) or a copy `_copy_rel` made of an already-existing step-folder
file (step2/3's overlay, step4's plots, panels/*.png, and step3_randomization's
filmstrip/histogram/CCF images — see render_step_with_overlay, render_step4,
render_panels, render_randomization_viz). Nothing is ever referenced by a path that
leaves viewer/ (no `../`): the whole viewer/ folder is self-contained and can be
copied elsewhere on its own — e.g. to a PC — and still open correctly from `file://`.
This replaced an earlier "reference in place" scheme that saved disk space but broke
the moment viewer/ was separated from its sibling step folders.

Resumable: skips a nucleus's channel panels if all four already exist on disk.
Never overwrites a DIFFERENT run's viewer/ folder; re-running for the SAME run
refreshes it in place.

Usage: python3 render.py results_root/YYMMDD_HHMMSS/ [output_dir]
  (output_dir defaults to YYMMDD_HHMMSS/viewer/)
"""

from __future__ import annotations

import argparse
import json
import os
import shutil
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import tifffile
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure
from skimage.segmentation import find_boundaries

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from pipeline import config as config_mod  # noqa: E402
from pipeline import foci_source  # noqa: E402
from pipeline import io_utils  # noqa: E402
from pipeline import viz  # noqa: E402

SIZE = 360  # output panel size (nucleus crops are much smaller than this; upsampled)


def _norm(a: np.ndarray, lo: float = 1.0, hi: float = 99.7) -> np.ndarray:
    a = a.astype(np.float32)
    p1, p2 = np.percentile(a, lo), np.percentile(a, hi)
    if p2 <= p1:
        return np.zeros_like(a)
    return np.clip((a - p1) / (p2 - p1), 0, 1)


def _colorize(norm: np.ndarray, color: str) -> np.ndarray:
    rgb = np.zeros((*norm.shape, 3), np.float32)
    if color == "blue":
        rgb[..., 2] = norm
    elif color == "green":
        rgb[..., 1] = norm
    elif color == "red":
        rgb[..., 0] = norm
    return rgb


def _merge(d: np.ndarray, g: np.ndarray, r: np.ndarray) -> np.ndarray:
    rgb = np.zeros((*d.shape, 3), np.float32)
    rgb[..., 0] = r
    rgb[..., 1] = np.clip(g + d, 0, 1)
    rgb[..., 2] = d
    return rgb


MUTED_OUTLINE = (0.45, 0.45, 0.45)  # every other nucleus in a full-field view
HIGHLIGHT_OUTLINE = (1.0, 1.0, 0.0)  # the nucleus this item is actually about
GFP_FOCI_OUTLINE = viz.hex_to_rgb01(viz.FOCI_GFP_COLOR)  # purple — matches cellSens's own GFP-foci marker colour
PARTNER_FOCI_OUTLINE = viz.hex_to_rgb01(viz.FOCI_PARTNER_COLOR)  # cyan — matches cellSens's own partner-foci marker colour


def _draw_boundary(
    rgb: np.ndarray, boundary_mask: np.ndarray, color: tuple, dilate_px: int = 0
) -> np.ndarray:
    if dilate_px > 0:
        boundary_mask = ndi.binary_dilation(boundary_mask, iterations=dilate_px)
    for c in range(3):
        rgb[..., c] = np.where(boundary_mask, color[c], rgb[..., c])
    return rgb


def _closed_boundary(mask: np.ndarray) -> np.ndarray:
    """A guaranteed-closed 1px boundary ring around one boolean `mask`'s
    outer edge — safe wherever the mask touches its own array's border
    (always true for a bbox-cropped nucleus crop; possible at full-field
    scale too, for a nucleus near the image edge). Plain `find_boundaries`
    can leave open gaps two ways: `mode="outer"` has no room to place a
    boundary pixel where the mask touches the border (this function always
    uses `mode="inner"` instead — the mask's own edge pixels, which exist
    everywhere the mask has any extent); and a single diagonal-only pixel
    touch (border-adjacent or an internal pinch) is genuinely disconnected
    even under 8-connectivity. One 3x3 binary closing plus a 1px pad
    (stripped back off after) resolves both — confirmed against real data:
    some nuclei's ROI outline traces as up to 4 disconnected pieces without
    this, 1 closed ring with it. Rendering-only: `mask`
    itself is read, never modified.

    Only for a SINGLE nucleus's own boolean mask — not the multi-label
    full-field array all the OTHER (muted) nuclei's outlines come from,
    where closing would incorrectly merge two nuclei that happen to sit
    close together.
    """
    closed = ndi.binary_closing(mask, structure=np.ones((3, 3), dtype=bool))
    padded = np.pad(closed, 1, mode="constant", constant_values=False)
    boundary = find_boundaries(padded, mode="inner")
    return boundary[1:-1, 1:-1]


def _resize_letterbox(im: Image.Image, size: int) -> Image.Image:
    """Resizes onto a size x size black canvas WITHOUT distorting the aspect
    ratio — the longer side becomes `size`, the shorter side is scaled down
    the same factor and centered, so a non-square crop (most nuclei — bboxes
    are rarely square) gets thin black bars instead of being squashed. Every
    panel for the same nucleus shares the same source (w, h), so this always
    picks the same scale/offset for each — the panels/composite layers stay
    pixel-registered with each other. A no-op beyond the plain resize when the
    source is already square (full-field images, always square in this
    dataset).
    """
    w, h = im.size
    if w == h:
        return im.resize((size, size), Image.BILINEAR) if w != size else im
    scale = size / max(w, h)
    nw, nh = max(1, round(w * scale)), max(1, round(h * scale))
    resized = im.resize((nw, nh), Image.BILINEAR)
    canvas = Image.new(im.mode, (size, size), 0)
    canvas.paste(resized, ((size - nw) // 2, (size - nh) // 2))
    return canvas


def _save(rgb: np.ndarray, path: Path, size: int = SIZE) -> None:
    im = Image.fromarray((np.clip(rgb, 0, 1) * 255).astype(np.uint8))
    im = _resize_letterbox(im, size)
    im.save(path)


def _rel_src(src: Path, out_dir: Path) -> str:
    """Relative path from out_dir (the viewer/ folder) to a file already INSIDE
    viewer/ (either freshly rendered there or already copied in by `_copy_rel`
    below) — every manifest srcOverride ultimately goes through one of these
    two functions, never a raw path pointing outside viewer/, so the viewer
    stays self-contained (see `_copy_rel`'s docstring for why that matters).

    This string is embedded verbatim as an `<img src="...">`/manifest.js value
    read by a BROWSER, not the OS filesystem — `os.path.relpath` returns
    OS-native separators (backslashes on Windows), and a browser does not
    treat a backslash as a path separator in a URL, so every image would 404
    in a viewer built on Windows without `.as_posix()` forcing forward
    slashes regardless of the OS this ran on.
    """
    return Path(os.path.relpath(src, out_dir)).as_posix()


def _copy_rel(src: Path, dst: Path, out_base: Path, force: bool = False) -> str:
    """Copies `src` (a step-folder PNG/JS living OUTSIDE viewer/, e.g.
    run_dir/step2_foci/overlays/xxx.png) to `dst` INSIDE viewer/'s own gallery/
    tree if not already there, then returns the manifest-relative path to that
    copy — never to the original. This makes viewer/ genuinely self-contained
    (openable from `file://` after copying just that one folder elsewhere,
    e.g. to a PC) instead of the old "reference in place" scheme, which saved
    disk space but meant every image broke the moment viewer/ was separated
    from its sibling step folders (the exact failure mode this replaces).
    Skips the copy (not the reference) if `dst` already exists,
    matching every other resumable copy in this module — appropriate for the
    immutable per-nucleus crops (step1/2/3), which never change once rendered
    for a given run, but WRONG for step4_aggregate.py's own small, cheap plot
    PNGs: those get overwritten by every step4_aggregate.py re-run (e.g. after
    a stats/plotting-code change), and skip-if-exists silently kept serving a
    stale gallery copy from the first-ever render_combined.py call forever
    after (confirmed: re-running step4_aggregate.py with new bar+bracket
    plotting code left the viewer showing the old dot-cloud-only style with no
    stats, even though the underlying graphs/ PNG was already correct).
    `force=True` (used by render_step4/render_panels, whose source PNGs are
    always small and always meant to reflect the LATEST run) always re-copies.
    """
    if force or not dst.exists():
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
    return _rel_src(dst, out_base)


def _clean(v: Any) -> Any:
    if v is None:
        return None
    if isinstance(v, float) and np.isnan(v):
        return None
    if hasattr(v, "item"):
        return v.item()
    return v


def render_channel_crop(dapi: np.ndarray, gfp: np.ndarray, partner: np.ndarray, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    if all((out_dir / f"{n}.png").exists() for n in ("dapi", "gfp", "red", "merge")):
        return
    d, g, r = _norm(dapi), _norm(gfp), _norm(partner)
    _save(_colorize(d, "blue"), out_dir / "dapi.png")
    _save(_colorize(g, "green"), out_dir / "gfp.png")
    _save(_colorize(r, "red"), out_dir / "red.png")
    _save(_merge(d, g, r), out_dir / "merge.png")


def render_full_field_channels(
    dapi: np.ndarray, gfp: np.ndarray, partner: np.ndarray, label_mask: np.ndarray, out_dirs: dict[int, Path]
) -> dict[str, np.ndarray]:
    """Whole-field DAPI(blue)/GFP(green)/partner(red)/merge panels for the viewer's
    "Full image" toggle — one <panel>_full.png per nucleus in `out_dirs`
    ({nucleus_id: gallery_dir}), each with every nucleus in the field outlined faintly
    and THAT nucleus's own outline highlighted in bright yellow, so which nucleus an
    item's metrics belong to is unambiguous at full-field scale.

    The 4 base colour images are identical for every nucleus in the same field — only
    the highlighted outline differs — so they're computed once per call, not once per
    nucleus, then copied+annotated per nucleus. Returns that base dict (pre-boundary,
    [0,1] float RGB, full field resolution) so a caller needing the same background
    (e.g. render_full_field_foci's "our foci over the merge" panel) doesn't recompute it.
    """
    d, g, r = _norm(dapi), _norm(gfp), _norm(partner)
    base = {
        "dapi": _colorize(d, "blue"),
        "gfp": _colorize(g, "green"),
        "red": _colorize(r, "red"),
        "merge": _merge(d, g, r),
    }

    pending = {
        nid: dr
        for nid, dr in out_dirs.items()
        if not all((dr / f"{p}_full.png").exists() for p in ("dapi", "gfp", "red", "merge"))
    }
    if not pending:
        return base

    # mode="inner", not "outer" — see _closed_boundary's docstring. Only the
    # muted multi-nucleus outline stays plain find_boundaries (no closing):
    # closing a multi-label array would incorrectly merge two nuclei sitting
    # close together, so this only gets the mode fix, not the pad+close one.
    all_boundaries = find_boundaries(label_mask, mode="inner")

    for nucleus_id, out_dir in pending.items():
        out_dir.mkdir(parents=True, exist_ok=True)
        target_boundary = _closed_boundary(label_mask == nucleus_id)
        for panel, rgb in base.items():
            dst = out_dir / f"{panel}_full.png"
            if dst.exists():
                continue
            img = rgb.copy()
            # Native resolution here is the full field (image-dependent — see
            # pipeline/io_utils.py's load_tiff), downsized to SIZE (360) on save —
            # a 1px-wide boundary would all but vanish after that reduction, so
            # dilate before saving, more for the highlighted nucleus so it stays
            # unambiguous.
            _draw_boundary(img, all_boundaries, MUTED_OUTLINE, dilate_px=2)
            _draw_boundary(img, target_boundary, HIGHLIGHT_OUTLINE, dilate_px=4)
            _save(img, dst)
    return base


def render_selection_overlay(merge_base: np.ndarray, label_mask: np.ndarray, out_dirs: dict[int, Path]) -> None:
    """Per-nucleus selected.png — the viewer's OVERLAY tile, one per nucleus, so
    switching between two nuclei in the same multi-nucleus image moves the
    highlight to the right one instead of both looking identical (the old
    per-IMAGE `step1_nuclei/overlays/<sample_id>_selected.png`, shared by
    every nucleus that image contains, couldn't distinguish them).
    Same highlighted-vs-muted convention as
    render_full_field_channels/render_full_field_foci, reusing the same
    `merge_base` those already computed so this is a cheap add, not a second
    full-field render. A single-nucleus image's one nucleus is highlighted
    with nothing muted alongside it — no special-casing needed, since
    HIGHLIGHT_OUTLINE is simply the only outline drawn.
    """
    pending = {nid: dr for nid, dr in out_dirs.items() if not (dr / "selected.png").exists()}
    if not pending:
        return

    all_boundaries = find_boundaries(label_mask, mode="inner")
    for nucleus_id, out_dir in pending.items():
        out_dir.mkdir(parents=True, exist_ok=True)
        img = merge_base.copy()
        _draw_boundary(img, all_boundaries, MUTED_OUTLINE, dilate_px=2)
        _draw_boundary(img, _closed_boundary(label_mask == nucleus_id), HIGHLIGHT_OUTLINE, dilate_px=4)
        _save(img, out_dir / "selected.png")


def _save_reference_copy(src: Path, dst: Path, size: int = SIZE) -> None:
    """Copies one of cellSens's own GREEN/RED FOCI QUANT export PNGs (unmodified —
    nothing drawn on top) into gallery/refs/, resized to match every other viewer
    panel's display size. This is the only place a raw DATA/ file gets copied into
    a run's own viewer/ output — everything else the viewer shows is either
    computed fresh from the raw TIFF or already lives inside the run folder — so
    doing it this way keeps the run self-contained/zippable rather than the
    manifest pointing outside run_dir at DATA/, which wouldn't survive a move/zip.
    """
    if dst.exists():
        return
    dst.parent.mkdir(parents=True, exist_ok=True)
    im = Image.open(src).convert("RGB")
    im = _resize_letterbox(im, size)
    im.save(dst)


def _reconstruct_full_field_foci_masks(
    step2_masks_dir: Path, sample_id: str, regions_by_id: dict, shape: tuple[int, int]
) -> tuple[np.ndarray, np.ndarray, dict[int, tuple[np.ndarray, np.ndarray]]]:
    """Full-field (gfp_mask, partner_mask) boolean arrays, built by placing each
    nucleus's own Step 2 crop-sized foci label mask back at its own bbox — the
    same technique pipeline.figure_panel.load_nucleus_crop uses for one nucleus,
    generalized here to every nucleus in the field at once. Also returns each
    nucleus's own crop-sized (gfp_labels, partner_labels) pair, already loaded,
    so a caller building a per-nucleus crop-scale schematic doesn't re-read the
    same file. A nucleus with no Step 2 output yet is simply absent from the
    per-nucleus dict and contributes nothing to the full-field masks.
    """
    gfp_full = np.zeros(shape, dtype=bool)
    partner_full = np.zeros(shape, dtype=bool)
    per_nucleus = {}
    for nid, region in regions_by_id.items():
        gfp_path = step2_masks_dir / f"{sample_id}_n{nid}_gfp_foci.tif"
        partner_path = step2_masks_dir / f"{sample_id}_n{nid}_partner_foci.tif"
        if not (gfp_path.exists() and partner_path.exists()):
            continue
        gfp_labels = tifffile.imread(gfp_path)
        partner_labels = tifffile.imread(partner_path)
        y0, x0, y1, x1 = region.bbox
        gfp_full[y0:y1, x0:x1] |= gfp_labels > 0
        partner_full[y0:y1, x0:x1] |= partner_labels > 0
        per_nucleus[nid] = (gfp_labels, partner_labels)
    return gfp_full, partner_full, per_nucleus


def render_full_field_foci(
    merge_base: np.ndarray,
    label_mask: np.ndarray,
    gfp_foci_mask: np.ndarray,
    partner_foci_mask: np.ndarray,
    out_dirs: dict[int, Path],
) -> None:
    """Whole-field "our own detected foci" panels, for the viewer's reference-
    comparison tiles (Full image scope only):
      foci_full.png — GFP/partner foci boundaries (purple/cyan) drawn over the SAME
        merge background render_full_field_channels already computed, so a human
        can compare our foci against cellSens's own GREEN/RED FOCI QUANT exports
        at the same field scale, with the real channel intensity still visible.
      foci_schematic_full.png — the "what the analysis saw" audit view: solid
        black background, no raw channel imagery, just every nucleus's ROI
        outlined and our foci filled purple/cyan — the field-scale counterpart to
        render_foci_schematic_crop's per-nucleus version.
    Both get this item's own nucleus highlighted yellow, matching every other
    full-field panel, so which nucleus an item's metrics belong to stays
    unambiguous even in these new panels.
    """
    pending = {
        nid: d
        for nid, d in out_dirs.items()
        if not (d / "foci_full.png").exists() or not (d / "foci_schematic_full.png").exists()
    }
    if not pending:
        return

    # mode="inner" for nucleus outlines only — see render_full_field_channels's
    # comment. Foci boundaries stay "outer" (their own visual convention,
    # unaffected by this bug — foci are small and interior, not what was
    # reported).
    all_boundaries = find_boundaries(label_mask, mode="inner")
    gfp_boundary = find_boundaries(gfp_foci_mask, mode="outer")
    partner_boundary = find_boundaries(partner_foci_mask, mode="outer")

    for nucleus_id, out_dir in pending.items():
        out_dir.mkdir(parents=True, exist_ok=True)
        target_boundary = _closed_boundary(label_mask == nucleus_id)

        full_dst = out_dir / "foci_full.png"
        if not full_dst.exists():
            img = merge_base.copy()
            _draw_boundary(img, all_boundaries, MUTED_OUTLINE, dilate_px=2)
            _draw_boundary(img, gfp_boundary, GFP_FOCI_OUTLINE, dilate_px=2)
            _draw_boundary(img, partner_boundary, PARTNER_FOCI_OUTLINE, dilate_px=2)
            _draw_boundary(img, target_boundary, HIGHLIGHT_OUTLINE, dilate_px=4)
            _save(img, full_dst)

        schem_dst = out_dir / "foci_schematic_full.png"
        if not schem_dst.exists():
            img = np.zeros_like(merge_base)
            _draw_boundary(img, all_boundaries, MUTED_OUTLINE, dilate_px=1)
            _draw_boundary(img, gfp_foci_mask, GFP_FOCI_OUTLINE, dilate_px=0)  # filled, not just outline
            _draw_boundary(img, partner_foci_mask, PARTNER_FOCI_OUTLINE, dilate_px=0)
            _draw_boundary(img, target_boundary, HIGHLIGHT_OUTLINE, dilate_px=4)
            _save(img, schem_dst)


def render_foci_schematic_crop(
    gfp_foci_labels: np.ndarray, partner_foci_labels: np.ndarray, nucleus_mask: np.ndarray, out_path: Path
) -> None:
    """Crop-scale "what the analysis saw" schematic for one nucleus: solid black
    background, that nucleus's own ROI outline (yellow), and its ingested GFP
    (purple fill) / partner (cyan fill) foci — the exact masks Step 3's
    colocalization numbers are computed from, post hole-fill, no raw channel
    imagery at all. `gfp_foci_labels`/`partner_foci_labels`/`nucleus_mask` are
    all already cropped to the same nucleus bbox (region.image and Step 2's own
    per-nucleus mask files share that convention).
    """
    if out_path.exists():
        return
    img = np.zeros((*nucleus_mask.shape, 3), np.float32)
    _draw_boundary(img, gfp_foci_labels > 0, GFP_FOCI_OUTLINE, dilate_px=0)
    _draw_boundary(img, partner_foci_labels > 0, PARTNER_FOCI_OUTLINE, dilate_px=0)
    _draw_boundary(img, _closed_boundary(nucleus_mask), HIGHLIGHT_OUTLINE, dilate_px=1)
    _save(img, out_path)


def render_step1(
    config: dict,
    assay_name: str,
    run_dir: Path,
    gal_dir: Path,
    sample_to_path: dict,
    sample_to_replicate: dict,
    sample_to_green: dict,
    sample_to_red: dict,
) -> tuple[dict, dict, dict]:
    """Step 1 — selected nuclei. One item per selected nucleus: dapi/gfp/red/
    merge crops (freshly rendered — no other copy exists) + a per-nucleus
    selected.png (see render_selection_overlay) with that nucleus highlighted
    bright yellow and every other selected nucleus in the same image muted grey,
    so which nucleus an item's metrics belong to is unambiguous even in a
    multi-nucleus image. Also renders, per image, whatever this run's Step 2
    output makes available: our own full-field foci overlay (foci_full /
    foci_schematic_full, both per-nucleus for the yellow highlight — see
    render_full_field_foci) and, per nucleus, the crop-scale audit schematic
    (foci_schematic.png — see render_foci_schematic_crop); and copies cellSens's
    own GREEN/RED FOCI QUANT export PNGs into gallery/refs/<sample_id>/ once per
    image, for the viewer's "reference vs ours" comparison tiles. All of this is
    silently skipped (not an error) for an image Step 2 hasn't reached yet.

    Returns (manifest_entry, crop_cache, refs_cache):
      crop_cache maps (sample_id, nucleus_id) -> the gallery dir already holding
        that nucleus's dapi/gfp/red/merge/foci_schematic panels, so Steps 2/3 can
        reuse them (same bbox, same crop) instead of recomputing from the raw
        TIFF. Also doubles as the definitive "every selected nucleus" list for
        Step 2, since there's no separate QC/candidate table anymore — Step 1's
        own masks ARE it.
      refs_cache maps sample_id -> the gallery/refs/<sample_id> dir, for Steps
        2/3 to reference via srcOverride; absent for a sample_id with no
        green_path/red_path (mirrors step2_ingest_foci.py's own skip rule).
    """
    out_base = gal_dir.parent  # viewer/ — the base relative-path references resolve from
    step_dir = run_dir / "step1_nuclei"
    csv_path = step_dir / "nucleus_counts_summary.csv"
    masks_dir = step_dir / "masks"
    step2_masks_dir = run_dir / "step2_foci" / "masks"
    df = pd.read_csv(csv_path, encoding="utf-8")

    dapi_idx = config_mod.channel_index(config, "dapi")
    gfp_idx = config_mod.channel_index(config, "gfp")
    partner_idx = config_mod.channel_index(config, "partner")

    images, meta, crop_cache, refs_cache = [], {}, {}, {}
    for _, row in df.iterrows():
        sample_id = row["sample_id"]
        path = sample_to_path.get(sample_id)
        mask_path = masks_dir / f"{sample_id}_selected.tif"
        if path is None or not mask_path.exists():
            continue
        loaded = io_utils.load_tiff(path, config, assay_name, sample_to_replicate[sample_id])
        label_mask = tifffile.imread(mask_path)
        regions_by_id = {r.label: r for r in measure.regionprops(label_mask)}

        out_dirs = {nid: gal_dir / "step1_nuclei" / f"{sample_id}__n{nid}" for nid in regions_by_id}
        full_field_base = render_full_field_channels(
            loaded.array[dapi_idx], loaded.array[gfp_idx], loaded.array[partner_idx], label_mask, out_dirs
        )
        render_selection_overlay(full_field_base["merge"], label_mask, out_dirs)

        green_ref_src, red_ref_src = sample_to_green.get(sample_id), sample_to_red.get(sample_id)
        if (
            isinstance(green_ref_src, str)
            and isinstance(red_ref_src, str)
            and Path(green_ref_src).exists()
            and Path(red_ref_src).exists()
        ):
            refs_dir = gal_dir / "refs" / sample_id
            _save_reference_copy(Path(green_ref_src), refs_dir / "green_ref.png")
            _save_reference_copy(Path(red_ref_src), refs_dir / "red_ref.png")
            refs_cache[sample_id] = refs_dir

        per_nucleus_foci = {}
        if step2_masks_dir.exists():
            gfp_full_mask, partner_full_mask, per_nucleus_foci = _reconstruct_full_field_foci_masks(
                step2_masks_dir, sample_id, regions_by_id, label_mask.shape
            )
            render_full_field_foci(
                full_field_base["merge"], label_mask, gfp_full_mask, partner_full_mask, out_dirs
            )

        for nid, region in regions_by_id.items():
            stem = f"{sample_id}__n{nid}"
            out_dir = gal_dir / "step1_nuclei" / stem
            y0, x0, y1, x1 = region.bbox
            render_channel_crop(
                loaded.array[dapi_idx][y0:y1, x0:x1],
                loaded.array[gfp_idx][y0:y1, x0:x1],
                loaded.array[partner_idx][y0:y1, x0:x1],
                out_dir,
            )
            if nid in per_nucleus_foci:
                gfp_labels, partner_labels = per_nucleus_foci[nid]
                render_foci_schematic_crop(
                    gfp_labels, partner_labels, region.image, out_dir / "foci_schematic.png"
                )
            crop_cache[(sample_id, nid)] = out_dir
            images.append(stem)
            meta[stem] = {
                "sample_id": sample_id,
                "nucleus_id": nid,
                "replicate": _clean(row["replicate"]),
                "treatment": row["treatment"],
                "verdict": None,
                "metrics": {
                    "image_num": _clean(row.get("image_num")),
                    "n_nuclei_this_image": _clean(row.get("n_nuclei")),
                },
                "srcOverride": {"overlay": _rel_src(out_dir / "selected.png", out_base)},
            }
    return (
        {
            "title": f"Step 1 — Selected nuclei ({assay_name})",
            "panelType": "channels_overlay",
            "panels": ["dapi", "gfp", "red", "merge", "overlay"],
            "hasFullImage": True,
            "images": images,
            "meta": meta,
        },
        crop_cache,
        refs_cache,
    )


_FULL_FIELD_COPY_NAMES = (
    "dapi",
    "gfp",
    "red",
    "merge",
    "dapi_full",
    "gfp_full",
    "red_full",
    "merge_full",
    "foci_schematic",
    "foci_full",
    "foci_schematic_full",
)


def render_step_with_overlay(
    run_dir: Path,
    gal_dir: Path,
    step_id: str,
    title: str,
    csv_name: str,
    overlay_suffix: str,
    metric_agg,
    crop_cache: dict,
    refs_cache: dict | None = None,
    has_display_modes: bool = False,
    step_dir_override: Path | None = None,
    gallery_key: str | None = None,
) -> dict:
    """Shared logic for Step 2 (foci) and Step 3 (coloc): both are per-nucleus, both
    have an existing annotated overlay PNG, both reuse Step 1's channel crops.

    `refs_cache` (sample_id -> gallery/refs/<sample_id> dir, from render_step1) adds
    a `hasFociReference` flag and, per nucleus, `green_ref`/`red_ref` srcOverride
    entries pointing at cellSens's own copied-in exports, so the viewer's Full-scope
    reference-comparison tiles only appear once that data actually exists.
    `has_display_modes` sets `hasDisplayModes`, gating the viewer's All/Green+Red/
    Foci-only mode switch to whichever step(s) render.py opts in for (Step 3 only,
    per the analyst's request — Step 2 keeps the single all-channels view).

    `step_dir_override` reads from a foci-source variant's own step_dir (see
    pipeline/foci_source.FociSourceVariant.step_dir) instead of the default
    `run_dir/step_id` — used when config.yaml's foci_source has more than one
    combination selected, so each combination's own foci/coloc data is read from
    its own folder. `gallery_key` names the gallery output subfolder in that case
    (so two combinations' images never collide); defaults to `step_id`.
    """
    out_base = gal_dir.parent  # viewer/ — the base relative-path references resolve from
    step_dir = step_dir_override if step_dir_override is not None else run_dir / step_id
    gallery_key = gallery_key or step_id
    csv_path = step_dir / csv_name
    panels = {
        "title": title,
        "panelType": "channels_overlay",
        "panels": ["dapi", "gfp", "red", "merge", "overlay"],
        "hasFullImage": True,
        "hasFociReference": bool(refs_cache),
        "hasDisplayModes": has_display_modes,
    }
    if not csv_path.exists():
        return {**panels, "images": [], "meta": {}}
    df = pd.read_csv(csv_path, encoding="utf-8")
    refs_cache = refs_cache or {}

    images, meta = [], {}
    for sample_id, nid, metrics_row in metric_agg(df):
        overlay_src = step_dir / "overlays" / f"{sample_id}_n{nid}_{overlay_suffix}.png"
        if not overlay_src.exists():
            continue
        stem = f"{sample_id}__n{nid}"
        crop_src_dir = crop_cache.get((sample_id, nid))
        out_dir = gal_dir / gallery_key / stem
        out_dir.mkdir(parents=True, exist_ok=True)
        if crop_src_dir is not None:
            for n in _FULL_FIELD_COPY_NAMES:
                src = crop_src_dir / f"{n}.png"
                dst = out_dir / f"{n}.png"
                if src.exists() and not dst.exists():
                    shutil.copyfile(src, dst)

        images.append(stem)
        overlay_dst = out_dir / "overlay.png"
        src_override = {"overlay": _copy_rel(overlay_src, overlay_dst, out_base)}
        refs_dir = refs_cache.get(sample_id)
        if refs_dir is not None:
            for ref_name in ("green_ref", "red_ref"):
                ref_path = refs_dir / f"{ref_name}.png"
                if ref_path.exists():
                    src_override[ref_name] = _rel_src(ref_path, out_base)
        # replicate/treatment aren't always present in every per-step CSV row set (e.g.
        # foci_properties.csv is per-focus, not per-nucleus) — metric_agg supplies what
        # it has; fall back to None rather than guessing.
        meta[stem] = {
            "sample_id": sample_id,
            "nucleus_id": nid,
            "replicate": metrics_row.pop("__replicate", None),
            "treatment": metrics_row.pop("__treatment", None),
            "verdict": None,
            "metrics": {k: _clean(v) for k, v in metrics_row.items()},
            "srcOverride": src_override,
        }
    return {**panels, "images": images, "meta": meta}


def render_step2(
    run_dir: Path,
    gal_dir: Path,
    crop_cache: dict,
    refs_cache: dict,
    assay_name: str,
    variant: "foci_source.FociSourceVariant | None" = None,
) -> dict:
    # foci_properties.csv is per-FOCUS, so a nucleus with zero foci in both channels has
    # no row there at all and would silently disappear from this panel. crop_cache's own
    # keys (populated by render_step1 from Step 1's own selected-nucleus masks) are the
    # definitive "every selected nucleus" list — there's no separate QC/candidate table
    # anymore — so foci counts default to 0 for any nucleus absent from foci_properties.csv
    # rather than that nucleus silently disappearing from this panel.
    def agg(foci_df: pd.DataFrame):
        counts = {
            (sid, int(nid)): {
                "n_gfp_foci": int((g["channel"] == "gfp").sum()),
                "n_partner_foci": int((g["channel"] == "partner").sum()),
            }
            for (sid, nid), g in foci_df.groupby(["sample_id", "nucleus_id"])
        }
        for sample_id, nucleus_id in crop_cache:
            metrics = counts.get((sample_id, nucleus_id), {"n_gfp_foci": 0, "n_partner_foci": 0})
            yield sample_id, nucleus_id, dict(metrics)

    step_dir_override = variant.step_dir(run_dir, "step2_foci") if variant is not None else None
    gallery_key = f"step2_foci__{variant.label}" if variant is not None and variant.label else "step2_foci"
    title = (
        f"Step 2 — foci source: {variant.label} ({assay_name})"
        if variant is not None and variant.label
        else f"Step 2 — cellSens foci ingest ({assay_name})"
    )

    return render_step_with_overlay(
        run_dir,
        gal_dir,
        "step2_foci",
        title,
        "foci_properties.csv",
        "foci",
        agg,
        crop_cache,
        refs_cache=refs_cache,
        step_dir_override=step_dir_override,
        gallery_key=gallery_key,
    )


def _randomization_lookup(
    run_dir: Path, variant: "foci_source.FociSourceVariant | None" = None
) -> dict[tuple[str, int], dict]:
    """(sample_id, nucleus_id) -> the chance-corrected fields worth surfacing next
    to a nucleus's raw M1/M2/MOC/Pearson in the viewer: enrichment/z/p for object
    overlap, MOC, M1/M2 (object-translation null), and the two NN readouts, plus
    the Costes significance flags. Empty dict if step3_randomization.py hasn't
    been run for this run (combination) yet — an optional, later-added analysis,
    not a required one.
    """
    rand_dir = variant.step_dir(run_dir, "step3_randomization") if variant is not None else run_dir / "step3_randomization"
    rand_csv = rand_dir / "randomization_per_nucleus.csv"
    if not rand_csv.exists():
        return {}
    df = pd.read_csv(rand_csv, encoding="utf-8")
    cols = [
        "obj_overlap_enrichment",
        "obj_overlap_z",
        "obj_overlap_p",
        "moc_enrichment",
        "moc_z",
        "moc_p",
        # Object-translation null (this same randomization pass) — distinct
        # from M1_costes_*/M2_costes_* below (Costes' intensity-scramble null).
        "m1_object_enrichment",
        "m1_object_z",
        "m1_object_p",
        "m2_object_enrichment",
        "m2_object_z",
        "m2_object_p",
        "nn_mean_um_enrichment",
        "nn_mean_um_z",
        "nn_mean_um_p",
        "nn_within_frac_enrichment",
        "nn_within_frac_z",
        "nn_within_frac_p",
        "pearson_r_costes_p",
        "pearson_r_costes_significant",
        "M1_costes_p",
        "M1_costes_significant",
    ]
    return {
        (row["sample_id"], int(row["nucleus_id"])): {c: row[c] for c in cols if c in row}
        for _, row in df.iterrows()
    }


def render_step3(
    run_dir: Path,
    gal_dir: Path,
    crop_cache: dict,
    refs_cache: dict,
    assay_name: str,
    variant: "foci_source.FociSourceVariant | None" = None,
) -> dict:
    metric_cols = [
        "n_gfp_foci",
        "n_partner_foci",
        "n_gfp_overlapping",
        "n_partner_overlapping",
        "fraction_gfp_overlapping",
        "fraction_partner_overlapping",
        "area_overlap_fraction_of_gfp",
        "area_overlap_fraction_of_partner",
        "nucleus_area_um2",
        "M1",
        "M2",
        "moc",
        "pearson_r",
    ]
    rand_lookup = _randomization_lookup(run_dir, variant)

    def agg(coloc_df: pd.DataFrame):
        for _, row in coloc_df.iterrows():
            m = {k: row[k] for k in metric_cols if k in row}
            m.update(rand_lookup.get((row["sample_id"], int(row["nucleus_id"])), {}))
            m["__replicate"] = _clean(row.get("replicate"))
            m["__treatment"] = row.get("treatment")
            yield row["sample_id"], int(row["nucleus_id"]), m

    step_dir_override = variant.step_dir(run_dir, "step3_coloc") if variant is not None else None
    gallery_key = f"step3_coloc__{variant.label}" if variant is not None and variant.label else "step3_coloc"
    title = (
        f"Step 3 — Colocalization — foci source: {variant.label} ({assay_name})"
        if variant is not None and variant.label
        else f"Step 3 — Colocalization ({assay_name})"
    )

    return render_step_with_overlay(
        run_dir,
        gal_dir,
        "step3_coloc",
        title,
        "colocalization_per_nucleus.csv",
        "coloc",
        agg,
        crop_cache,
        refs_cache=refs_cache,
        has_display_modes=True,
        step_dir_override=step_dir_override,
        gallery_key=gallery_key,
    )


def render_step4(
    run_dir: Path, gal_dir: Path, assay_name: str, variant: "foci_source.FociSourceVariant | None" = None
) -> dict:
    """Step 4 gallery: this assay's own combined-replicate plots (VEH vs DHT,
    replicates overlaid/color-coded — graphs/combined_replicates/, listed
    first) followed by the existing per-replicate plots (graphs/per_assay/,
    Rep2/Rep3/... shown separately) — both are this assay's own data only,
    never another assay's (see step4_aggregate.py's build_combined_replicate_plots
    vs build_summary_plots). Both sets are listed here; the viewer's own
    Combined/Separate-replicates toggle (viewer/index.html, `step4Mode`) is
    what actually shows only one set at a time client-side — this function
    doesn't pick a default, it just makes both available. Combined-replicate
    stems are prefixed `combined__` so they can't collide with a per-replicate
    plot of the same metric name in this one flat list. xlsx/csv aggregates
    stay in step4_summary/, not part of this gallery.
    """
    out_base = gal_dir.parent  # viewer/ — the base relative-path references resolve from
    graphs_dir = variant.step_dir(run_dir, "graphs") if variant is not None else run_dir / "graphs"
    combined_rep_dir = graphs_dir / "combined_replicates"
    per_rep_dir = graphs_dir / "per_assay"
    dest_namespace = f"{assay_name}__{variant.label}" if variant is not None and variant.label else assay_name
    dest_dir = gal_dir / "graphs" / dest_namespace  # assay-namespaced: render_combined.py
    # shares one gal_dir across every assay, and these plot filenames (e.g. "moc.png")
    # carry no assay prefix of their own, unlike the per-nucleus stems elsewhere.
    images, meta = [], {}

    def _add(png: Path, stem: str) -> None:
        dst = dest_dir / f"{stem}.png"
        images.append(stem)
        meta[stem] = {
            "sample_id": stem,
            "nucleus_id": None,
            "replicate": None,
            "treatment": None,
            "verdict": None,
            "metrics": {},
            "srcOverride": {"plot": _copy_rel(png, dst, out_base, force=True)},
        }

    def _copy_only(png: Path, stem: str) -> None:
        # The "_clean" (no-stats) sibling of a listed plot, from
        # step4_aggregate.py's _save_stats_variants — copied into the same
        # gallery destination so the viewer's Stats toggle can swap to it
        # client-side (panelCell()'s src.replace(/\.png$/, '_clean.png')),
        # but deliberately NOT added to images/meta: one metric is one
        # sidebar entry, and the toggle (not a second list item) picks which
        # of the two PNGs that entry actually shows. Previously every _clean
        # file was also `_add`-ed as its own item, doubling the sidebar list.
        dst = dest_dir / f"{stem}.png"
        _copy_rel(png, dst, out_base, force=True)

    if combined_rep_dir.exists():
        for png in sorted(combined_rep_dir.glob("*.png")):
            stem = f"combined__{png.stem}"
            (_copy_only if png.stem.endswith("_clean") else _add)(png, stem)
    if per_rep_dir.exists():
        for png in sorted(per_rep_dir.glob("*.png")):
            (_copy_only if png.stem.endswith("_clean") else _add)(png, png.stem)

    title = (
        f"Step 4 — Summary plots — foci source: {variant.label} ({assay_name})"
        if variant is not None and variant.label
        else f"Step 4 — Summary plots ({assay_name})"
    )
    return {
        "title": title,
        "panelType": "single",
        "panels": ["plot"],
        "images": images,
        "meta": meta,
    }


def render_panels(
    run_dir: Path, gal_dir: Path, assay_name: str, variant: "foci_source.FociSourceVariant | None" = None
) -> dict:
    """Publication-style representative-image panels — see
    build_representative_panels.py. Optional: absent if that script hasn't been
    run for this assay's run (combination) yet.
    """
    out_base = gal_dir.parent
    panels_dir = variant.step_dir(run_dir, "panels") if variant is not None else run_dir / "panels"
    dest_namespace = f"{assay_name}__{variant.label}" if variant is not None and variant.label else assay_name
    dest_dir = gal_dir / "panels" / dest_namespace  # assay-namespaced, same reason as render_step4
    images, meta = [], {}
    if panels_dir.exists():
        for png in sorted(panels_dir.glob("*.png")):
            stem = png.stem
            dst = dest_dir / png.name
            images.append(stem)
            meta[stem] = {
                "sample_id": stem,
                "nucleus_id": None,
                "replicate": None,
                "treatment": None,
                "verdict": None,
                "metrics": {},
                "srcOverride": {"plot": _copy_rel(png, dst, out_base, force=True)},
            }
    title = (
        f"Representative panels — foci source: {variant.label} ({assay_name})"
        if variant is not None and variant.label
        else f"Representative panels ({assay_name})"
    )
    return {
        "title": title,
        "panelType": "single",
        "panels": ["plot"],
        "images": images,
        "meta": meta,
    }


# (histogram-file suffix, srcOverride key, not the live-animated one) — the
# animated stage/live histogram already covers object overlap; these are the
# five other null-tested metrics, shown as static images alongside it.
HIST_METRICS = [
    ("obj_overlap", "hist_obj_overlap"),
    ("moc", "hist_moc"),
    ("m1_object", "hist_m1_object"),
    ("m2_object", "hist_m2_object"),
    ("nn_mean_um", "hist_nn_mean_um"),
    ("nn_within_frac", "hist_nn_within_frac"),
]
# Every metric's own observed/enrichment/z/p columns (randomization_per_nucleus.csv,
# see step3_randomization.py::_null_stats_row) — exposed in meta.metrics below so the
# viewer's per-nucleus hero panel can follow whichever metric the segmented
# metric-swap control has selected, not just object overlap.
NULL_TEST_METRIC_COLS = [
    f"{prefix}_{suffix}"
    for prefix, _ in HIST_METRICS
    for suffix in ("observed", "enrichment", "z", "p")
]
COSTES_COLS = [
    "pearson_r_costes_p",
    "pearson_r_costes_significant",
    "M1_costes_p",
    "M1_costes_significant",
]


def render_randomization_viz(
    run_dir: Path,
    gal_dir: Path,
    assay_name: str,
    variant: "foci_source.FociSourceVariant | None" = None,
    crop_cache: dict | None = None,
) -> dict:
    """The single, unified Randomization view — one entry per nucleus Step 1
    selected for this assay (the SAME coverage as step1_nuclei/step2_foci/
    step3_coloc), so any nucleus is selectable and steppable via the normal
    sidebar/W-S navigation, matching those steps. Combines what used to be two
    separate steps into one page per nucleus: the real dapi/gfp/red/merge
    microscopy crop (reused from `crop_cache`, Step 1's own render — never
    re-rendered here), the interactive animated stage (client-side, from a
    lazy-loaded filmstrip .js file), plus the static null-distribution
    histograms, Van Steensel CCF plot, and Costes readout that
    step3_randomization.py already wrote to step3_randomization/histograms/
    and .../ccf/.

    Most nuclei have a real filmstrip (`randomization.viz.nuclei: all`, the
    default — see config.yaml and step3_randomization.py::write_filmstrip); a
    nucleus with no/too-few foci, or one skipped upstream, has none —
    `hasFilmstrip: false` plus its foci_flag/counts are carried in `metrics`
    so the viewer can show a clear "no randomization" state instead of a
    broken stage. The static histogram/CCF images degrade the same way,
    independently — skipped for the same no-foci nuclei (the null draws are
    degenerate there), present whenever step3_randomization.py actually wrote
    them for this nucleus regardless of whether a filmstrip also exists (e.g.
    `randomization.viz.enabled: false` still leaves the static images
    available). render.py does no image rendering for the animated stage
    itself — only a reference to the filmstrip .js file is carried in the
    manifest, and viewer/index.html lazy-loads it via a `<script src>` tag
    (the same file://-safe pattern manifest.js itself uses, not fetch/JSON)
    and builds the animated stage/histogram/hero stats client-side. The
    static histogram/CCF PNGs are referenced in place (see `_rel_src`), same
    as every other already-existing step-folder PNG this module shows.
    """
    out_base = gal_dir.parent
    step_dir = variant.step_dir(run_dir, "step3_randomization") if variant is not None else run_dir / "step3_randomization"
    filmstrip_dir = step_dir / "filmstrips"
    hist_dir = step_dir / "histograms"
    ccf_dir = step_dir / "ccf"
    csv_path = step_dir / "randomization_per_nucleus.csv"
    title = (
        f"Randomization — foci source: {variant.label} ({assay_name})"
        if variant is not None and variant.label
        else f"Randomization ({assay_name})"
    )
    panels = {
        "title": title,
        "panelType": "randomization_viz",
        "panels": [],
    }
    if not csv_path.exists():
        return {**panels, "images": [], "meta": {}}
    df = pd.read_csv(csv_path, encoding="utf-8")
    images, meta = [], {}
    item_ns = f"rand__{variant.label}" if variant is not None and variant.label else "rand"
    for _, row in df.iterrows():
        sample_id = row["sample_id"]
        nucleus_id = int(row["nucleus_id"])
        stem = f"{sample_id}__n{nucleus_id}"
        prefix = f"{sample_id}_n{nucleus_id}"
        # Short "rand/<stem>/" destination (not "step3_randomization/histograms/"
        # mirrored in full) — these source filenames are already the longest in
        # the run, so the in-viewer copy keeps its own path short (Windows MAX_PATH).
        item_dir = gal_dir / item_ns / stem
        js_path = filmstrip_dir / f"{prefix}_filmstrip.js"
        has_filmstrip = js_path.exists()

        # force=True on all three: filmstrip.js/histograms/CCF are step3_randomization.py's
        # own output, re-written every time that step reruns for a nucleus (e.g. iterating
        # on the filmstrip/null-test code against an existing run_dir) — the SAME staleness
        # failure mode as Step 4's plots (see _copy_rel's own docstring), just discovered
        # here later: re-running step3_randomization.py after a filmstrip-format change left
        # the viewer silently serving the old-format gallery copy until this was added.
        src_override = (
            {"filmstrip": _copy_rel(js_path, item_dir / "filmstrip.js", out_base, force=True)}
            if has_filmstrip
            else {}
        )
        for suffix, key in HIST_METRICS:
            png = hist_dir / f"{prefix}_{suffix}_null_hist.png"
            if png.exists():
                src_override[key] = _copy_rel(png, item_dir / f"{key}.png", out_base, force=True)
        ccf_png = ccf_dir / f"{prefix}_van_steensel_ccf.png"
        if ccf_png.exists():
            src_override["ccf"] = _copy_rel(ccf_png, item_dir / "ccf.png", out_base, force=True)

        # Real microscopy image for this nucleus — the SAME dapi/gfp/red/merge
        # crop panels Steps 1-3 already show (Step 1's own render_channel_crop
        # output, reused via crop_cache — never re-rendered here), so the
        # animated dot schematic and null histograms sit next to the actual
        # cell. Every selected nucleus has these regardless of whether it also
        # has a randomization result, so this copy runs unconditionally (not
        # gated on has_filmstrip) — the real image is still useful on an
        # otherwise-empty "no randomization" page.
        crop_src_dir = crop_cache.get((sample_id, nucleus_id)) if crop_cache else None
        if crop_src_dir is not None:
            for ch in ("dapi", "gfp", "red", "merge"):
                src = crop_src_dir / f"{ch}.png"
                if src.exists():
                    src_override[ch] = _copy_rel(src, item_dir / f"{ch}.png", out_base)

        images.append(stem)
        meta[stem] = {
            "sample_id": sample_id,
            "nucleus_id": nucleus_id,
            "replicate": _clean(row.get("replicate")),
            "treatment": row.get("treatment"),
            "verdict": None,
            "metrics": {
                k: _clean(row[k])
                for k in (
                    "n_gfp_foci",
                    "n_partner_foci",
                    "n_randomizations",
                    *NULL_TEST_METRIC_COLS,
                    *COSTES_COLS,
                )
                if k in row
            },
            "hasFilmstrip": has_filmstrip,
            "fociFlag": row.get("foci_flag"),
            "srcOverride": src_override,
        }
    return {**panels, "images": images, "meta": meta}


# (metric key, display label) — the same six null-tested metrics as
# HIST_METRICS above, same labels the per-nucleus page already uses, so the
# summary page's metric selector reads as "the group-level view of the same
# six things" rather than a different vocabulary.
SUMMARY_METRICS = [
    ("obj_overlap", "Object overlap"),
    ("moc", "MOC"),
    ("m1_object", "M1"),
    ("m2_object", "M2"),
    ("nn_mean_um", "NN mean distance"),
    ("nn_within_frac", "NN within-threshold"),
]


def render_randomization_summary(
    run_dir: Path,
    assay_name: str,
    red_label: str,
    variant: "foci_source.FociSourceVariant | None" = None,
) -> dict:
    """Group-level randomization summary — one JSON payload per assay, no
    images. Per metric (SUMMARY_METRICS), per (replicate, treatment) group,
    every USABLE nucleus's already-computed enrichment/z/p
    (`{metric}_enrichment`/`_z`/`_p` in randomization_per_nucleus.csv) —
    "usable" meaning that nucleus actually has a real null-comparison for
    this metric (z/p not NaN; excludes no-foci-flagged/error nuclei the same
    way the per-nucleus page's static histograms already do). Nothing here
    re-runs or recomputes any null distribution — this is pure aggregation
    of numbers step3_randomization.py already wrote.

    The viewer builds everything else client-side from this one payload:
    enrichment/z dot plots (nuclei as dots, mean +/- SEM), the "% of cells
    above chance" (p < 0.05) summary, the metric selector, and the
    Combined/Separate-replicates toggle (pool all replicates' dots into one
    VEH/DHT pair vs. show every (replicate, treatment) group on its own) —
    see viewer/index.html's randomization_summary rendering. Non-finite
    enrichment values (a null mean of exactly 0) are dropped rather than
    passed through as Infinity.

    Optional: absent if step3_randomization.py hasn't been run for this
    assay's run yet.
    """
    step_dir = variant.step_dir(run_dir, "step3_randomization") if variant is not None else run_dir / "step3_randomization"
    csv_path = step_dir / "randomization_per_nucleus.csv"
    title = (
        f"Randomization Summary — foci source: {variant.label} ({assay_name})"
        if variant is not None and variant.label
        else f"Randomization Summary ({assay_name})"
    )
    panels = {
        "title": title,
        "panelType": "randomization_summary",
        "panels": [],
    }
    if not csv_path.exists():
        return {**panels, "images": [], "meta": {}}
    df = pd.read_csv(csv_path, encoding="utf-8")

    metrics_payload: dict[str, dict] = {}
    for key, label in SUMMARY_METRICS:
        z_col, p_col, e_col = f"{key}_z", f"{key}_p", f"{key}_enrichment"
        if z_col not in df.columns:
            continue
        usable = df[df[z_col].notna() & df[p_col].notna()]
        by_group: dict[str, list[dict]] = {}
        for (replicate, treatment), group in usable.groupby(["replicate", "treatment"]):
            rows = []
            for _, row in group.iterrows():
                e = row[e_col]
                e_val = float(e) if pd.notna(e) and np.isfinite(e) else None
                rows.append({"enrichment": e_val, "z": _clean(row[z_col]), "p": _clean(row[p_col])})
            by_group[f"{int(replicate)}|{treatment}"] = rows
        metrics_payload[key] = {"label": label, "byGroup": by_group}

    replicates = sorted(df["replicate"].dropna().astype(int).unique().tolist())
    stem = "summary"
    meta = {
        stem: {
            "sample_id": f"{assay_name} randomization summary",
            "nucleus_id": None,
            "replicate": None,
            "treatment": None,
            "verdict": None,
            "metrics": {},
            "summaryData": {"redLabel": red_label, "replicates": replicates, "metrics": metrics_payload},
        }
    }
    return {**panels, "images": [stem], "meta": meta}


def build_assay_manifest(
    config: dict, run_dir: Path, gal_dir: Path, log_fn=print
) -> dict:
    """Build one assay's full manifest sub-tree — __run/__assay/__redLabel/
    __folderLabel/__replicates plus every step's panels/images/meta — from its own run_dir,
    writing generated images into gal_dir. Multiple assays can safely share
    the SAME gal_dir (e.g. render_combined.py's multi-assay viewer): every
    item's stem starts with its own assay-prefixed sample_id (e.g.
    "MED1_IF_2_DHT_0001__n1"), so nothing collides, and render_step4/panels/
    randomization only reference existing step-folder PNGs in place (never
    copy), so there's no file-write collision there either. This is the one
    place both render() (single-assay CLI) and render_combined.py (the
    multi-assay viewer) walk a run's steps — neither re-implements the other.
    """
    manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"Step 1 output not found at {manifest_path} — run step1_extract_nuclei.py first."
        )
    sample_manifest_df = pd.read_csv(manifest_path, encoding="utf-8")
    sample_to_path = {row["sample_id"]: Path(row["tiff_path"]) for _, row in sample_manifest_df.iterrows()}
    sample_to_replicate = {
        row["sample_id"]: int(row["replicate"]) for _, row in sample_manifest_df.iterrows()
    }
    sample_to_green = {row["sample_id"]: row.get("green_path") for _, row in sample_manifest_df.iterrows()}
    sample_to_red = {row["sample_id"]: row.get("red_path") for _, row in sample_manifest_df.iterrows()}
    assay_name = sample_manifest_df["assay"].iloc[0] if len(sample_manifest_df) else "unknown"
    assay_cfg = config_mod.resolve_assay(config, assay_name)
    replicates = sorted(sample_manifest_df["replicate"].dropna().astype(int).unique().tolist())

    variants = foci_source.resolve_variants(config["foci_source"])

    manifest: dict[str, Any] = {
        "__run": run_dir.name,
        "__assay": assay_name,
        "__redLabel": assay_cfg["red_label"],
        "__folderLabel": assay_cfg["folder_label"],
        "__replicates": replicates,
        # Every foci-source combination Step 2 actually produced (see
        # pipeline/foci_source.resolve_variants) — a single entry with key=None
        # in the overwhelmingly common default (cellsens/cellsens) case, in
        # which case every "stepN_xxx" manifest key below is exactly what it
        # always was. With >1 combination (foci_source: both for a channel),
        # the FIRST variant still owns the plain "stepN_xxx" keys (unchanged),
        # and each ADDITIONAL variant's own data is added under
        # "stepN_xxx__<label>" keys — viewer/index.html reads this list to
        # offer a foci-source selector wherever more than one entry exists.
        "__fociSourceVariants": [
            {"key": v.label, "label": v.label or "default", "gfp": v.gfp, "partner": v.partner}
            for v in variants
        ],
    }
    step1, crop_cache, refs_cache = render_step1(
        config,
        assay_name,
        run_dir,
        gal_dir,
        sample_to_path,
        sample_to_replicate,
        sample_to_green,
        sample_to_red,
    )
    manifest["step1_nuclei"] = step1
    log_fn(f"  step1_nuclei: {len(step1['images'])} items")

    for v in variants:
        suffix = f"__{v.label}" if v.label else ""
        note = f" [foci_source={v.label}]" if v.label else ""

        manifest[f"step2_foci{suffix}"] = render_step2(run_dir, gal_dir, crop_cache, refs_cache, assay_name, v)
        log_fn(f"  step2_foci{suffix}: {len(manifest[f'step2_foci{suffix}']['images'])} items{note}")

        manifest[f"step3_coloc{suffix}"] = render_step3(run_dir, gal_dir, crop_cache, refs_cache, assay_name, v)
        log_fn(f"  step3_coloc{suffix}: {len(manifest[f'step3_coloc{suffix}']['images'])} items{note}")

        manifest[f"step4_summary{suffix}"] = render_step4(run_dir, gal_dir, assay_name, v)
        log_fn(f"  step4_summary{suffix}: {len(manifest[f'step4_summary{suffix}']['images'])} items{note}")

        if v.step_dir(run_dir, "panels").exists():
            manifest[f"panels{suffix}"] = render_panels(run_dir, gal_dir, assay_name, v)
            log_fn(f"  panels{suffix}: {len(manifest[f'panels{suffix}']['images'])} items{note}")

        if v.step_dir(run_dir, "step3_randomization").exists():
            manifest[f"randomization_viz{suffix}"] = render_randomization_viz(
                run_dir, gal_dir, assay_name, v, crop_cache
            )
            log_fn(
                f"  randomization_viz{suffix}: "
                f"{len(manifest[f'randomization_viz{suffix}']['images'])} items{note}"
            )
            manifest[f"randomization_summary{suffix}"] = render_randomization_summary(
                run_dir, assay_name, assay_cfg["red_label"], v
            )
            n_metrics = len(
                manifest[f"randomization_summary{suffix}"]["meta"]
                .get("summary", {})
                .get("summaryData", {})
                .get("metrics", {})
            )
            log_fn(f"  randomization_summary{suffix}: {n_metrics} metric(s){note}")
    return manifest


def render(run_dir: Path, out_dir: Path, config_path: Path) -> None:
    # Deliberately the LIVE config.yaml (+ foci_params.yaml), not run_dir/config_used.yaml
    # — config_used.yaml is a one-time snapshot and any schema change to config.yaml
    # since the run directory was created makes an old snapshot unloadable by the
    # current pipeline.config.load_config. This module never re-derives thresholds
    # from config anyway (it only displays PNGs/CSVs already computed by the step
    # scripts), so there's no correctness reason to prefer the frozen snapshot.
    config = config_mod.load_config(config_path)
    out_dir.mkdir(parents=True, exist_ok=True)
    gal_dir = out_dir / "gallery"

    manifest = build_assay_manifest(config, run_dir, gal_dir)

    with open(out_dir / "manifest.js", "w", encoding="utf-8") as f:
        f.write("var MANIFEST=" + json.dumps(manifest) + ";")

    shutil.copyfile(HERE / "viewer" / "index.html", out_dir / "index.html")
    print(f"wrote {out_dir}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("run_dir", help="Path to results_root/YYMMDD_HHMMSS/")
    parser.add_argument(
        "output_dir",
        nargs="?",
        default=None,
        help="Default: YYMMDD_HHMMSS/viewer/ (inside run_dir)",
    )
    parser.add_argument(
        "--config",
        default=str(HERE / "config.yaml"),
        help="Live config.yaml, not the run's frozen config_used.yaml snapshot",
    )
    args = parser.parse_args()

    run_dir = Path(args.run_dir).resolve()
    if not run_dir.exists():
        raise FileNotFoundError(f"run dir not found: {run_dir}")
    out_dir = Path(args.output_dir).resolve() if args.output_dir else run_dir / "viewer"

    render(run_dir, out_dir, Path(args.config))


if __name__ == "__main__":
    main()
