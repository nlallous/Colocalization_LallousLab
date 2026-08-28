#!/usr/bin/env python3
"""Cross-platform Excel-safety checks for step4_aggregate.py's workbook
(build_workbook), covering both MOC-only and --runFull metric sets.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

These assert the properties Excel itself requires rather than assuming them:
sheet-name length/characters/collisions, no control characters in any cell,
no cell anywhere beginning with "=" (the workbook is three sheets of plain
values now, no formulas at all), and that the workbook is
saved with fullCalcOnLoad set (both via openpyxl's own reload and by
inspecting the raw xl/workbook.xml it wrote).
"""

from __future__ import annotations

import re
import sys
import zipfile
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import step4_aggregate as s4  # noqa: E402
from pipeline import aggregate  # noqa: E402

# Characters Excel forbids anywhere in a sheet name.
_FORBIDDEN_SHEET_CHARS = set("[]:*?/\\")


def _make_nucleus_df(metrics: list[str]) -> pd.DataFrame:
    rows = []
    nucleus_id = 0
    for replicate in (1, 2):
        for treatment in ("VEH", "DHT"):
            for image_num in (1, 2):
                for _ in range(3):
                    nucleus_id += 1
                    row = {
                        "sample_id": f"TEST_{replicate}_{treatment}_{image_num:04d}",
                        "replicate": replicate,
                        "treatment": treatment,
                        "image_num": image_num,
                        "nucleus_id": nucleus_id,
                    }
                    for k, metric in enumerate(metrics):
                        row[metric] = 0.1 * nucleus_id + 0.01 * k + (0.05 if treatment == "DHT" else 0.0)
                    rows.append(row)
    return pd.DataFrame(rows)


def _build_test_workbook(tmp_path: Path, metrics: list[str]) -> Path:
    nucleus_df = _make_nucleus_df(metrics)
    image_df = aggregate.aggregate_per_image(nucleus_df, metrics=metrics)
    test_results = aggregate.welch_ttest_veh_vs_dht(image_df, metrics=metrics)
    out_path = tmp_path / "TEST_colocalization_summary.xlsx"
    s4.build_workbook(nucleus_df, test_results, out_path, metrics=metrics)
    return out_path


def _all_cell_strings(wb) -> list[str]:
    values = []
    for ws in wb.worksheets:
        for row in ws.iter_rows():
            for cell in row:
                if isinstance(cell.value, str):
                    values.append(cell.value)
    return values


def _check_workbook(out_path: Path) -> None:
    wb = load_workbook(out_path)

    sheet_names = wb.sheetnames
    assert sheet_names == [
        "MOC random vs observed",
        "Raw Data (Per Nucleus)",
        "VEH vs DHT Stats",
    ]
    for name in sheet_names:
        assert len(name) <= 31, f"sheet name too long for Excel: {name!r}"
        assert not (set(name) & _FORBIDDEN_SHEET_CHARS), f"sheet name has a forbidden character: {name!r}"
    folded = [name.casefold() for name in sheet_names]
    assert len(folded) == len(set(folded)), f"sheet names collide after case-folding: {sheet_names}"

    for value in _all_cell_strings(wb):
        assert not any(ord(ch) < 32 and ch not in "\t\n\r" for ch in value), (
            f"cell contains an ASCII control character: {value!r}"
        )
        # No formulas anywhere in this workbook at all now, not just none
        # needing an _xlfn. prefix or a whole-column range: every cell is a
        # plain value.
        assert not value.startswith("="), f"formula cell in a values-only workbook: {value!r}"

    # fullCalcOnLoad via openpyxl's own reload...
    assert wb.calculation.fullCalcOnLoad is True
    # ...and independently, in the raw XML the file was actually written with
    # (openpyxl's reload is trusted less than the bytes on disk for something
    # this load-bearing, Windows/Mac Excel both read xl/workbook.xml directly).
    with zipfile.ZipFile(out_path) as zf:
        workbook_xml = zf.read("xl/workbook.xml").decode("utf-8")
    assert re.search(r'<calcPr\b[^>]*\bfullCalcOnLoad="1"', workbook_xml), (
        "xl/workbook.xml does not contain <calcPr .../> with fullCalcOnLoad=\"1\""
    )


def test_workbook_excel_safety_moc_only(tmp_path) -> None:
    out_path = _build_test_workbook(tmp_path, s4.MOC_ONLY_METRICS)
    _check_workbook(out_path)


def test_workbook_excel_safety_run_full(tmp_path) -> None:
    out_path = _build_test_workbook(tmp_path, aggregate.KEY_METRICS)
    _check_workbook(out_path)
