"""pytest tests for pipeline/figure_panel_svg.py.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import pytest
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline.figure_panel import NucleusCrop, RepresentativeNucleus  # noqa: E402
from pipeline.figure_panel_svg import SVG_NS, XLINK_NS, build_representative_panel_svg  # noqa: E402

SIZE = 24


def _make_crop(seed: int) -> NucleusCrop:
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:SIZE, 0:SIZE]
    mask = (yy - SIZE / 2) ** 2 + (xx - SIZE / 2) ** 2 <= (SIZE / 3) ** 2
    dapi = rng.integers(0, 4000, size=(SIZE, SIZE)).astype(np.uint16)
    gfp = rng.integers(0, 4000, size=(SIZE, SIZE)).astype(np.uint16)
    partner = rng.integers(0, 4000, size=(SIZE, SIZE)).astype(np.uint16)
    gfp_foci = np.zeros((SIZE, SIZE), dtype=bool)
    gfp_foci[10:12, 10:12] = True
    partner_foci = np.zeros((SIZE, SIZE), dtype=bool)
    partner_foci[11:13, 11:13] = True
    return NucleusCrop(
        dapi=dapi, gfp=gfp, partner=partner, nucleus_mask=mask,
        gfp_foci=gfp_foci, partner_foci=partner_foci, pixel_size_um=0.0788,
    )


def _make_rep(replicate: int, treatment: str) -> RepresentativeNucleus:
    return RepresentativeNucleus(
        sample_id=f"TEST_{replicate}_{treatment}_0001", nucleus_id=1, replicate=replicate,
        treatment=treatment, m1=0.5, m2=0.4, m1_percentile=50.0, m2_percentile=50.0,
        z_distance=0.1, n_candidates=10,
    )


@pytest.fixture()
def two_reps():
    reps = [_make_rep(1, "VEH"), _make_rep(1, "DHT")]
    crops = [_make_crop(1), _make_crop(2)]
    return reps, crops


def test_svg_is_well_formed_and_has_expected_image_count(two_reps, tmp_path):
    reps, crops = two_reps
    images_dir = tmp_path / "panel_images"
    svg_text, tiff_paths = build_representative_panel_svg(reps, crops, "MED1", images_dir)

    root = ET.fromstring(svg_text)
    assert root.tag == f"{{{SVG_NS}}}svg"
    images = root.findall(f".//{{{SVG_NS}}}image")
    # 1 replicate x 2 treatments x 4 default columns (DAPI, GFP, Red, Merged) = 8
    assert len(images) == 8
    assert len(tiff_paths) == 8


def test_image_hrefs_are_relative_and_resolve_to_real_written_tiffs(two_reps, tmp_path):
    reps, crops = two_reps
    images_dir = tmp_path / "panel_images"
    svg_text, tiff_paths = build_representative_panel_svg(reps, crops, "MED1", images_dir)
    root = ET.fromstring(svg_text)

    for img in root.findall(f".//{{{SVG_NS}}}image"):
        href = img.attrib["href"]
        assert href == img.attrib[f"{{{XLINK_NS}}}href"]  # both set, same value
        assert href.startswith("panel_images/")
        resolved = tmp_path / href
        assert resolved.exists()
        assert resolved in tiff_paths


def test_written_tiffs_are_valid_rgb_uint8_at_native_crop_resolution(two_reps, tmp_path):
    reps, crops = two_reps
    images_dir = tmp_path / "panel_images"
    build_representative_panel_svg(reps, crops, "MED1", images_dir)
    arr = tifffile.imread(images_dir / "Rep1_VEH_DAPI.tif")
    assert arr.shape == (SIZE, SIZE, 3)
    assert arr.dtype == np.uint8


def test_missing_treatment_renders_blank_tile_no_image_no_crash(tmp_path):
    """Replicate 1 has only a VEH representative — DHT's 4 tiles must render
    as blank (no <image>, no outline) rather than raising or skipping the
    column entirely (grid must stay aligned — see figure_panel.py's own
    _blank_tile for the PNG-side equivalent).
    """
    reps = [_make_rep(1, "VEH"), _make_rep(2, "VEH"), _make_rep(2, "DHT")]
    crops = [_make_crop(1), _make_crop(2), _make_crop(3)]
    images_dir = tmp_path / "panel_images"
    svg_text, tiff_paths = build_representative_panel_svg(reps, crops, "MED1", images_dir)

    root = ET.fromstring(svg_text)
    images = root.findall(f".//{{{SVG_NS}}}image")
    # 2 replicates x 2 treatments x 4 columns = 16 tile slots, but Rep1/DHT
    # has no representative -> only 3 real (rep,treatment) entries x 4 = 12.
    assert len(images) == 12
    assert len(tiff_paths) == 12
    rects = root.findall(f".//{{{SVG_NS}}}g/{{{SVG_NS}}}rect")
    assert len(rects) == 16  # every tile still gets its black background rect


def test_include_coloc_adds_a_fifth_column(two_reps, tmp_path):
    reps, crops = two_reps
    images_dir = tmp_path / "panel_images"
    svg_text, _ = build_representative_panel_svg(reps, crops, "MED1", images_dir, include_coloc=True)
    root = ET.fromstring(svg_text)
    images = root.findall(f".//{{{SVG_NS}}}image")
    assert len(images) == 10  # 1 rep x 2 treatments x 5 columns


def test_panel_letter_adds_extra_text_element(two_reps, tmp_path):
    reps, crops = two_reps
    without = build_representative_panel_svg(reps, crops, "MED1", tmp_path / "a")[0]
    with_letter = build_representative_panel_svg(reps, crops, "MED1", tmp_path / "b", panel_letter="A")[0]
    n_without = len(ET.fromstring(without).findall(f".//{{{SVG_NS}}}text"))
    n_with = len(ET.fromstring(with_letter).findall(f".//{{{SVG_NS}}}text"))
    assert n_with == n_without + 1


def test_no_nucleus_outline_polyline_drawn(two_reps, tmp_path):
    """The yellow nucleus-outline polyline was removed from representative
    panels entirely (PNG and SVG); the SVG must never emit a <polyline>.
    """
    reps, crops = two_reps
    svg_text, _ = build_representative_panel_svg(reps, crops, "MED1", tmp_path / "imgs")
    root = ET.fromstring(svg_text)
    polylines = root.findall(f".//{{{SVG_NS}}}polyline")
    assert len(polylines) == 0


def test_log_fn_called_for_missing_representative(tmp_path):
    # DHT is present overall (replicate 2 has one) but MISSING for replicate
    # 1 specifically — that's the actual "blank tile" scenario this logs;
    # a dataset with no DHT anywhere never even considers a DHT column (see
    # test_missing_treatment_renders_blank_tile_no_image_no_crash's own
    # rep/treatment shape).
    reps = [_make_rep(1, "VEH"), _make_rep(2, "VEH"), _make_rep(2, "DHT")]
    crops = [_make_crop(1), _make_crop(2), _make_crop(3)]
    messages = []
    build_representative_panel_svg(reps, crops, "MED1", tmp_path / "imgs", log_fn=messages.append)
    assert any("no DHT representative for replicate 1" in m for m in messages)
