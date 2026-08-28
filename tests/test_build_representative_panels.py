"""pytest regression test for build_representative_panels.py's native-
resolution guarantee across every raster export (PNG and PDF/.ai).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

This is the exact bug that motivated pipeline.figure_panel.required_tile_dpi:
the PNG export always passed an explicit dpi, but the PDF/.ai export used to
call fig.savefig() with no dpi at all, silently falling back to matplotlib's
own low default figure dpi and downsampling every embedded crop image far
below its native pixel resolution -- correct in the PNG, wrong in the PDF/.ai,
with nothing forcing the two to agree. This test builds one tiny synthetic
run (real config.yaml, a real raw TIFF, a real Step 1 nucleus mask, a real
Step 3 colocalization CSV) and asserts every matplotlib Figure.savefig() call
build_representative_panels.py makes for one panel used the SAME dpi, and
that dpi is high enough that no tile is ever smaller than its crop's native
pixel size.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.figure
import numpy as np
import pandas as pd
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import build_representative_panels as brp  # noqa: E402
from pipeline import config as config_mod  # noqa: E402
from pipeline import figure_panel, foci_source  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent
ASSAY = "MED1_IF"
SAMPLE_ID = "MED1_IF_1_VEH_0001"
FIELD_PX = 96


def _make_synthetic_run(tmp_path: Path):
    config = config_mod.load_config(REPO_ROOT / "config.yaml")

    tiff_path = tmp_path / f"{SAMPLE_ID}.tif"
    rng = np.random.default_rng(0)
    arr = rng.integers(0, 4000, size=(3, FIELD_PX, FIELD_PX)).astype(np.uint16)
    # photometric="minisblack": 3 separate grayscale planes (DAPI/GFP/partner),
    # matching real deconvolved multi-channel OME-TIFFs -- not an RGB image.
    # No OME metadata written -> pixel size falls back to config's pixel_size_um.
    tifffile.imwrite(tiff_path, arr, photometric="minisblack")

    run_dir = tmp_path / "run"
    masks_dir = run_dir / "step1_nuclei" / "masks"
    masks_dir.mkdir(parents=True)
    label_mask = np.zeros((FIELD_PX, FIELD_PX), dtype=np.int32)
    label_mask[FIELD_PX // 4 : 3 * FIELD_PX // 4, FIELD_PX // 4 : 3 * FIELD_PX // 4] = 1
    tifffile.imwrite(masks_dir / f"{SAMPLE_ID}_selected.tif", label_mask)

    variants = foci_source.resolve_variants(config["foci_source"])
    variant = variants[0]
    coloc_dir = variant.step_dir(run_dir, "step3_coloc")
    coloc_dir.mkdir(parents=True)
    pd.DataFrame(
        {
            "sample_id": [SAMPLE_ID],
            "nucleus_id": [1],
            "replicate": [1],
            "treatment": ["VEH"],
            "n_gfp_foci": [5],
            "n_partner_foci": [3],
            "M1": [0.5],
            "M2": [0.4],
        }
    ).to_csv(coloc_dir / "colocalization_per_nucleus.csv", index=False, encoding="utf-8")

    manifest_df = pd.DataFrame(
        {"sample_id": [SAMPLE_ID], "replicate": [1], "tiff_path": [str(tiff_path)]}
    )

    return config, run_dir, variant, manifest_df


def test_pdf_and_png_exports_use_the_same_native_resolution_dpi(tmp_path, monkeypatch):
    config, run_dir, variant, manifest_df = _make_synthetic_run(tmp_path)

    savefig_calls = []
    original_savefig = matplotlib.figure.Figure.savefig

    def recording_savefig(self, fname, *args, **kwargs):
        savefig_calls.append((str(fname), kwargs.get("dpi")))
        return original_savefig(self, fname, *args, **kwargs)

    monkeypatch.setattr(matplotlib.figure.Figure, "savefig", recording_savefig)

    log_lines: list[str] = []
    out_path = brp._build_panel_for_variant(
        config, run_dir, log_lines.append, manifest_df, ASSAY, "MED1", variant,
        include_coloc=False, panel_letter=None,
    )

    assert out_path.exists()
    pdf_calls = [c for c in savefig_calls if c[0].endswith(".pdf")]
    png_calls = [c for c in savefig_calls if c[0].endswith(".png")]
    assert len(pdf_calls) == 1, f"expected exactly one PDF savefig call, got {savefig_calls}"
    assert len(png_calls) == 1, f"expected exactly one PNG savefig call, got {savefig_calls}"

    pdf_dpi = pdf_calls[0][1]
    png_dpi = png_calls[0][1]
    assert pdf_dpi is not None, "PDF/.ai savefig() must pass an explicit dpi (this was the bug)"
    assert png_dpi is not None
    assert pdf_dpi == png_dpi, (
        "PDF/.ai and PNG must render at the same dpi, otherwise one silently "
        f"downsamples relative to the other (got pdf={pdf_dpi}, png={png_dpi})"
    )

    # Independently reload the same crop the panel actually used and confirm
    # the dpi both saves received is enough to hold its full native pixel size.
    manifest_row = manifest_df.iloc[0]
    crop = figure_panel.load_nucleus_crop(run_dir, config, ASSAY, manifest_row, nucleus_id=1)
    native_px = crop.dapi.shape[0]
    assert figure_panel.TILE_IN * pdf_dpi >= native_px, (
        f"tile at {pdf_dpi} dpi ({figure_panel.TILE_IN * pdf_dpi:.0f}px) is smaller than "
        f"the crop's native resolution ({native_px}px) -- this is exactly the downsampling bug"
    )

    ai_path = out_path.with_suffix(".ai")
    assert ai_path.exists()
    assert ai_path.read_bytes() == out_path.with_suffix(".pdf").read_bytes()

    svg_path = variant.step_dir(run_dir, "panels") / "svg" / f"{ASSAY}_representative_panel.svg"
    assert svg_path.exists()
    tiff_path = (
        variant.step_dir(run_dir, "panels") / "svg" / f"{ASSAY}_representative_panel_images"
        / "Rep1_VEH_DAPI.tif"
    )
    linked = tifffile.imread(tiff_path)
    assert linked.shape[:2] == (native_px, native_px), (
        "the SVG's linked TIFF must be the crop's own native pixel size, not a re-raster"
    )
