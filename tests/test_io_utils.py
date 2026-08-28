#!/usr/bin/env python3
"""Sanity tests for pipeline/io_utils.py's load_tiff() shape/dtype validation.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_io_utils.py

Covers the variable-field-size contract: load_tiff() must accept any square,
3-channel, uint16 field within a plausible size range (512x512, 1024x1024,
2048x2048, 4096x4096 have all been seen in real data — see the config.yaml
comment this replaced a fixed expected_shape constant with) and still
fail loudly on a genuinely malformed file (wrong channel count, non-square,
implausible size, wrong dtype).
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import io_utils  # noqa: E402

CONFIG = {
    "imaging": {
        "channels": {"dapi": 0, "gfp": 1, "partner": 2},
        "use_ome_pixel_size": True,
        "pixel_size_um": 0.078768133004085,
    },
    "filename_pattern": r"(?P<treatment>VEH|DHT)(?:_(?P<image_num>\d{4}))?",
}


def _write_tiff(shape: tuple[int, ...], dtype=np.uint16) -> Path:
    tmp_dir = Path(tempfile.mkdtemp())
    path = tmp_dir / "VEH_0001.tif"  # must match CONFIG["filename_pattern"]
    tifffile.imwrite(path, np.zeros(shape, dtype=dtype), photometric="minisblack")
    return path


def test_load_tiff_accepts_1024_field():
    path = _write_tiff((3, 1024, 1024))
    loaded = io_utils.load_tiff(path, CONFIG, "MED1_IF", 1)
    assert loaded.array.shape == (3, 1024, 1024), loaded.array.shape
    print("test_load_tiff_accepts_1024_field: PASS")


def test_load_tiff_accepts_2048_field():
    """The case this test suite exists for: a genuine larger-field-of-view scan
    (same physical pixel size, more pixels) must load, not be hard-rejected
    just because it doesn't match some OTHER image's field size.
    """
    path = _write_tiff((3, 2048, 2048))
    loaded = io_utils.load_tiff(path, CONFIG, "PLA", 3)
    assert loaded.array.shape == (3, 2048, 2048), loaded.array.shape
    print("test_load_tiff_accepts_2048_field: PASS")


def test_load_tiff_accepts_512_and_4096_fields():
    for size in (512, 4096):
        path = _write_tiff((3, size, size))
        loaded = io_utils.load_tiff(path, CONFIG, "MED1_IF", 1)
        assert loaded.array.shape == (3, size, size), loaded.array.shape
    print("test_load_tiff_accepts_512_and_4096_fields: PASS")


def test_load_tiff_rejects_non_square_field():
    path = _write_tiff((3, 1024, 2048))
    try:
        io_utils.load_tiff(path, CONFIG, "MED1_IF", 1)
        raise AssertionError("expected ValueError, none was raised")
    except ValueError as exc:
        assert "square" in str(exc), exc
    print("test_load_tiff_rejects_non_square_field: PASS")


def test_load_tiff_rejects_wrong_channel_count():
    path = _write_tiff((4, 1024, 1024))
    try:
        io_utils.load_tiff(path, CONFIG, "MED1_IF", 1)
        raise AssertionError("expected ValueError, none was raised")
    except ValueError as exc:
        assert "shape" in str(exc), exc
    print("test_load_tiff_rejects_wrong_channel_count: PASS")


def test_load_tiff_rejects_implausibly_small_field():
    """Bounds exist to still catch a genuinely corrupt/garbage file — a 3x3
    field is not a legitimate different zoom level, it's broken data.
    """
    path = _write_tiff((3, 3, 3))
    try:
        io_utils.load_tiff(path, CONFIG, "MED1_IF", 1)
        raise AssertionError("expected ValueError, none was raised")
    except ValueError as exc:
        assert "plausible range" in str(exc), exc
    print("test_load_tiff_rejects_implausibly_small_field: PASS")


def test_load_tiff_rejects_wrong_dtype():
    path = _write_tiff((3, 1024, 1024), dtype=np.uint8)
    try:
        io_utils.load_tiff(path, CONFIG, "MED1_IF", 1)
        raise AssertionError("expected ValueError, none was raised")
    except ValueError as exc:
        assert "dtype" in str(exc), exc
    print("test_load_tiff_rejects_wrong_dtype: PASS")


if __name__ == "__main__":
    test_load_tiff_accepts_1024_field()
    test_load_tiff_accepts_2048_field()
    test_load_tiff_accepts_512_and_4096_fields()
    test_load_tiff_rejects_non_square_field()
    test_load_tiff_rejects_wrong_channel_count()
    test_load_tiff_rejects_implausibly_small_field()
    test_load_tiff_rejects_wrong_dtype()
    print("\nAll io_utils load_tiff sanity tests passed.")
