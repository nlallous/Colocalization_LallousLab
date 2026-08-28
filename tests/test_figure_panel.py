"""pytest tests for pipeline/figure_panel.py's native-resolution guarantee.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Covers required_tile_dpi() (the function that decides how many dots per inch
a panel needs so no crop is ever downsampled below its own native pixel
resolution) and that save_representative_panel() actually renders at
whatever dpi it's given, since that's the whole mechanism the native-
resolution guarantee rests on.
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pytest
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline.figure_panel import (  # noqa: E402
    EXPORT_DPI,
    TILE_IN,
    NucleusCrop,
    required_tile_dpi,
    save_representative_panel,
)


def _make_crop(side: int) -> NucleusCrop:
    arr = np.zeros((side, side), dtype=np.uint16)
    mask = np.zeros((side, side), dtype=bool)
    mask[side // 4 : 3 * side // 4, side // 4 : 3 * side // 4] = True
    arr[mask] = 1000
    return NucleusCrop(
        dapi=arr, gfp=arr, partner=arr, nucleus_mask=mask,
        gfp_foci=np.zeros((side, side), dtype=bool),
        partner_foci=np.zeros((side, side), dtype=bool),
        pixel_size_um=0.0788,
    )


def test_required_tile_dpi_never_below_floor_for_small_native_crops():
    crops = [_make_crop(60)]  # 60px native, tiny relative to any real dataset
    dpi = required_tile_dpi(crops, tile_in=TILE_IN, floor_dpi=EXPORT_DPI)
    assert dpi == EXPORT_DPI


def test_required_tile_dpi_matches_this_dataset_native_crop_size():
    # The real MED1_IF crop size confirmed against a live run: 25um / 0.0788um/px
    # rounds to a 318x318 native crop, comfortably under EXPORT_DPI's own
    # 1.6in * 300dpi = 480px tile, so today's floor already covers it.
    crops = [_make_crop(318)]
    dpi = required_tile_dpi(crops, tile_in=TILE_IN, floor_dpi=EXPORT_DPI)
    assert dpi == EXPORT_DPI
    assert TILE_IN * dpi >= 318


def test_required_tile_dpi_scales_up_for_large_native_crops():
    # A future dataset with a finer pixel size or a larger crop window must
    # never be silently downsampled -- dpi has to scale up to compensate.
    crops = [_make_crop(2000)]
    dpi = required_tile_dpi(crops, tile_in=TILE_IN, floor_dpi=EXPORT_DPI)
    assert dpi > EXPORT_DPI
    assert TILE_IN * dpi >= 2000


def test_required_tile_dpi_uses_the_largest_crop_not_the_first_or_smallest():
    crops = [_make_crop(200), _make_crop(3000), _make_crop(500)]
    dpi = required_tile_dpi(crops, tile_in=TILE_IN, floor_dpi=EXPORT_DPI)
    assert TILE_IN * dpi >= 3000


def test_required_tile_dpi_empty_crops_returns_floor():
    assert required_tile_dpi([], tile_in=TILE_IN, floor_dpi=EXPORT_DPI) == EXPORT_DPI


@pytest.mark.parametrize("dpi", [150.0, 300.0, 723.0])
def test_save_representative_panel_actually_renders_at_the_given_dpi(tmp_path, dpi):
    fig = plt.figure(figsize=(2.0, 2.0))
    ax = fig.add_subplot(1, 1, 1)
    ax.imshow(np.zeros((10, 10)))
    out_path = tmp_path / "panel.png"

    save_representative_panel(fig, out_path, dpi=dpi)

    assert out_path.exists()
    im = Image.open(out_path)
    saved_dpi = im.info.get("dpi")
    assert saved_dpi is not None
    assert saved_dpi[0] == pytest.approx(dpi, rel=0.01)
    assert saved_dpi[1] == pytest.approx(dpi, rel=0.01)


def test_save_representative_panel_default_dpi_is_export_dpi_floor(tmp_path):
    fig = plt.figure(figsize=(2.0, 2.0))
    fig.add_subplot(1, 1, 1).imshow(np.zeros((10, 10)))
    out_path = tmp_path / "panel.png"

    save_representative_panel(fig, out_path)  # no dpi given -> EXPORT_DPI

    im = Image.open(out_path)
    assert im.info["dpi"][0] == pytest.approx(EXPORT_DPI, rel=0.01)
