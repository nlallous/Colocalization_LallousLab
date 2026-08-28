#!/usr/bin/env python3
"""Build the publication-style representative-image panel for one assay's run.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Reads Step 3's colocalization_per_nucleus.csv, picks one representative nucleus
per (replicate, treatment) group (the one whose M1/M2 are jointly closest to
the group's own mean — see pipeline/figure_panel.py), and renders a panel
styled after Massah et al. (EMBO Mol Med) —
reference_figures/massah_IF_panel_style.png: white background, rows =
replicates, VEH/DHT condition super-headers over DAPI | GFP | red-channel
partner | Merge sub-columns (Colocalization optional via --include-coloc).

Writes <run_dir>/panels/<assay>_representative_panel.png, .pdf, and .ai (all
rendered at >= 300 dpi, scaled up further whenever needed so every tile holds
its crop's full native pixel resolution, never downsampled — see
pipeline.figure_panel.required_tile_dpi) and logs which nucleus was picked
for each row, with its M1/M2 percentile within the group, to run_log.txt.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

import shutil

from pipeline import config as config_mod
from pipeline import figure_panel, figure_panel_svg, foci_source, logging_utils

HERE = Path(__file__).resolve().parent


def _build_panel_for_variant(
    config: dict,
    run_dir: Path,
    log_fn,
    manifest_df: pd.DataFrame,
    assay_name: str,
    red_label: str,
    variant: foci_source.FociSourceVariant,
    include_coloc: bool,
    panel_letter: str | None,
) -> Path:
    coloc_csv = variant.step_dir(run_dir, "step3_coloc") / "colocalization_per_nucleus.csv"
    if not coloc_csv.exists():
        raise FileNotFoundError(
            f"Step 3 output not found at {coloc_csv} — run step3_colocalization.py first."
        )
    nucleus_df = pd.read_csv(coloc_csv, encoding="utf-8")
    if len(nucleus_df) == 0:
        raise ValueError(f"{coloc_csv} has zero rows — nothing to build a panel from.")

    label_note = variant.label or "default"
    log_fn(f"[{label_note}] assay={assay_name} red_label={red_label}")

    reps = figure_panel.select_representative_nuclei(nucleus_df, log_fn=log_fn)
    if not reps:
        raise ValueError(
            f"No usable nucleus found for {assay_name} [{label_note}] (all nuclei had zero foci "
            "in a channel, or NaN M1/M2) — cannot build a representative panel."
        )

    manifest_by_id = {row["sample_id"]: row for _, row in manifest_df.iterrows()}
    foci_masks_dir = variant.step_dir(run_dir, "step2_foci") / "masks"
    crops = [
        figure_panel.load_nucleus_crop(
            run_dir,
            config,
            assay_name,
            manifest_by_id[rep.sample_id],
            rep.nucleus_id,
            foci_masks_dir=foci_masks_dir,
        )
        for rep in reps
    ]

    export_dpi = figure_panel.required_tile_dpi(crops)
    max_native_px = max(max(c.dapi.shape) for c in crops)
    log_fn(
        f"[{label_note}] rendering every raster export at {export_dpi:.1f} dpi so each "
        f"{figure_panel.TILE_IN:g}in tile holds >= {figure_panel.TILE_IN * export_dpi:.0f}px "
        f"(largest native crop side in this panel: {max_native_px}px) — never downsampled "
        "below native resolution"
    )

    fig = figure_panel.build_representative_panel(
        reps,
        crops,
        red_label,
        include_coloc=include_coloc,
        panel_letter=panel_letter,
        log_fn=log_fn,
    )
    panels_dir = variant.step_dir(run_dir, "panels")
    out_path = panels_dir / f"{assay_name}_representative_panel.png"

    # Vector PDF (Illustrator opens PDF-compatible files natively) — saved
    # from the SAME already-built matplotlib figure BEFORE it's closed below:
    # labels/lines/scale bars are real vector objects, each imshow() crop is
    # an embedded raster XObject (selectable/movable/deletable in Illustrator,
    # just not relinkable — see the linked-TIFF SVG for that). Saved twice,
    # .pdf and .ai — renaming a PDF-compatible file to .ai does not change
    # its bytes; Illustrator opens either extension the same way. See the
    # linked-TIFF SVG below for the relinkable/full-quality version instead.
    # `dpi=export_dpi` here is load-bearing, not cosmetic: without it,
    # matplotlib's PDF backend falls back to its own default figure dpi (100)
    # instead of matching the PNG export below, silently rasterizing every
    # embedded crop at a fraction of its native pixel resolution.
    pdf_path = out_path.with_suffix(".pdf")
    pdf_path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(pdf_path, dpi=export_dpi, bbox_inches="tight", pad_inches=0.06, facecolor="white")
    ai_path = pdf_path.with_suffix(".ai")
    shutil.copyfile(pdf_path, ai_path)
    log_fn(f"[{label_note}] wrote {pdf_path} and {ai_path} (vector; images embedded, not linked)")

    figure_panel.save_representative_panel(fig, out_path, dpi=export_dpi)  # also closes fig
    log_fn(f"[{label_note}] wrote {out_path} ({len(reps)} row(s))")

    # Linked-TIFF SVG — every channel tile is `<image href="...">` to an
    # external TIFF crop (see pipeline/figure_panel_svg.py); grid/labels/
    # scale bars stay editable vectors. Independent of the PNG/PDF above
    # (built straight from reps/crops, not from `fig`).
    svg_dir = panels_dir / "svg"
    images_dir = svg_dir / f"{assay_name}_representative_panel_images"
    svg_text, tiff_paths = figure_panel_svg.build_representative_panel_svg(
        reps,
        crops,
        red_label,
        images_dir,
        include_coloc=include_coloc,
        panel_letter=panel_letter,
        log_fn=log_fn,
    )
    svg_path = svg_dir / f"{assay_name}_representative_panel.svg"
    svg_path.write_text(svg_text, encoding="utf-8")
    log_fn(f"[{label_note}] wrote {svg_path} ({len(tiff_paths)} linked TIFF crop(s) in {images_dir})")

    _write_panels_readme(panels_dir, assay_name)
    return out_path


_PANELS_README_TEMPLATE = """Representative panel — {assay_name} — how to open/edit each version
{underline}

Four versions of the SAME representative-nucleus panel, same nuclei/layout:

  {assay_name}_representative_panel.png
      Quick viewing / the checkpoint viewer's own Step 6 page. Flat raster,
      not editable.

  {assay_name}_representative_panel.pdf
  {assay_name}_representative_panel.ai
      Open directly in Adobe Illustrator (identical bytes; .ai is just a
      renamed .pdf — Illustrator opens both the same way). Fully editable
      vector text, lines, and scale bars; each channel tile's image is
      EMBEDDED (selectable/movable/deletable as its own object, but not
      relinkable to an external file, and not swappable for a higher-res
      version without re-exporting from this pipeline).

  svg/{assay_name}_representative_panel.svg
  svg/{assay_name}_representative_panel_images/*.tif
      Open in Illustrator for the fully relinkable version: every channel
      tile is a LINKED external TIFF (in the same-named *_images/ folder,
      relative path) — Illustrator's Links panel lets you relink each one to
      a different file, and the TIFFs are the full-resolution crop data, not
      a re-raster of the PNG. Grid, replicate/treatment labels, column
      headers, and scale bars are all genuine editable vector objects
      (text/line), same as the .pdf/.ai above. Move the .svg together with
      its own *_images/ folder (same parent directory) — the link is a
      relative path, so this works unchanged on a PC.

Never edits any pipeline output in place — pick whichever version fits what
you're doing (PNG to glance at it, PDF/.ai for a quick Illustrator edit, the
SVG when you need to relink/replace one of the source images).
"""


def _write_panels_readme(panels_dir: Path, assay_name: str) -> Path:
    header = f"Representative panel — {assay_name} — how to open/edit each version"
    text = _PANELS_README_TEMPLATE.format(assay_name=assay_name, underline="=" * len(header))
    readme_path = panels_dir / "README.txt"
    readme_path.write_text(text, encoding="utf-8")
    return readme_path


def run_build_panel(
    config: dict,
    run_dir: Path,
    log_path: Path,
    include_coloc: bool = False,
    panel_letter: str | None = None,
) -> list[Path]:
    manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"Step 1 output not found at {manifest_path} — run step1_extract_nuclei.py first."
        )
    manifest_df = pd.read_csv(manifest_path, encoding="utf-8")
    assay_name = manifest_df["assay"].iloc[0]
    assay_cfg = config_mod.resolve_assay(config, assay_name)
    red_label = assay_cfg["red_label"]
    variants = foci_source.resolve_variants(config["foci_source"])

    with logging_utils.timed_step(log_path, "build_representative_panels"):
        log_fn = lambda msg: logging_utils.append_log_line(log_path, msg)  # noqa: E731
        out_paths = [
            _build_panel_for_variant(
                config, run_dir, log_fn, manifest_df, assay_name, red_label, v, include_coloc, panel_letter
            )
            for v in variants
        ]

    return out_paths


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument("--run-dir", required=True)
    parser.add_argument(
        "--include-coloc",
        action="store_true",
        help="Add a Colocalization sub-column (off by default, matching the reference figure's minimal look).",
    )
    parser.add_argument(
        "--panel-letter",
        default=None,
        help="Optional single letter (e.g. A) drawn top-left, outside the grid.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    seed = int(config["seed"])
    logging_utils.set_global_seed(seed)

    run_dir = Path(args.run_dir)
    log_path = run_dir / "run_log.txt"
    if not log_path.exists():
        log_path = logging_utils.start_run_log(run_dir, config, seed)

    out_paths = run_build_panel(
        config, run_dir, log_path, include_coloc=args.include_coloc, panel_letter=args.panel_letter
    )
    for out_path in out_paths:
        print(f"\nRepresentative panel: {out_path}")
    print(f"run_dir={run_dir}")


if __name__ == "__main__":
    main()
