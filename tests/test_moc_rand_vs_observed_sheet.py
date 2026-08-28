"""pytest tests for step4_aggregate.py's "MOC random vs observed" workbook
sheet: the pairing helper it shares with the figure it mirrors, the sheet
data builder, and the sheet writer itself.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
from openpyxl import Workbook

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import step4_aggregate as s4  # noqa: E402


def _rand_df() -> pd.DataFrame:
    # Deliberately out of (replicate, image_num, nucleus_id) order, and with
    # one row (replicate 2, image 5, nucleus 2) missing moc_observed only,
    # to check that row is dropped from BOTH columns, not just one.
    rows = [
        {"replicate": 1, "treatment": "VEH", "image_num": 2, "nucleus_id": 1, "moc_observed": 0.30, "moc_null_mean": 0.10},
        {"replicate": 1, "treatment": "VEH", "image_num": 1, "nucleus_id": 2, "moc_observed": 0.20, "moc_null_mean": 0.05},
        {"replicate": 1, "treatment": "VEH", "image_num": 1, "nucleus_id": 1, "moc_observed": 0.25, "moc_null_mean": 0.08},
        {"replicate": 2, "treatment": "DHT", "image_num": 5, "nucleus_id": 2, "moc_observed": None, "moc_null_mean": 0.40},
        {"replicate": 2, "treatment": "DHT", "image_num": 5, "nucleus_id": 1, "moc_observed": 0.55, "moc_null_mean": 0.35},
        {"replicate": 1, "treatment": "DHT", "image_num": 3, "nucleus_id": 1, "moc_observed": 0.60, "moc_null_mean": 0.45},
    ]
    return pd.DataFrame(rows)


def test_paired_rows_sorted_and_pairing_preserved():
    df = _rand_df()
    paired = s4._paired_observed_vs_random_nucleus_rows(df, "moc_observed", "moc_null_mean", "VEH")

    # Sorted by (replicate, image_num, nucleus_id): (1,1,1), (1,1,2), (1,2,1).
    assert paired[["replicate", "image_num", "nucleus_id"]].to_dict("records") == [
        {"replicate": 1, "image_num": 1, "nucleus_id": 1},
        {"replicate": 1, "image_num": 1, "nucleus_id": 2},
        {"replicate": 1, "image_num": 2, "nucleus_id": 1},
    ]
    assert paired["moc_observed"].tolist() == [0.25, 0.20, 0.30]
    assert paired["moc_null_mean"].tolist() == [0.08, 0.05, 0.10]


def test_paired_rows_drops_row_missing_either_value():
    df = _rand_df()
    paired = s4._paired_observed_vs_random_nucleus_rows(df, "moc_observed", "moc_null_mean", "DHT")

    # 3 DHT rows in the fixture, one has moc_observed=None: must be absent
    # from both columns, not just moc_observed.
    assert len(paired) == 2
    assert (2, 5, 2) not in list(paired[["replicate", "image_num", "nucleus_id"]].itertuples(index=False, name=None))


def test_sheet_columns_builder_uses_same_pairing():
    df = _rand_df()
    columns = s4._moc_rand_vs_observed_sheet_columns(df)

    assert list(columns.keys()) == ["VEH random", "VEH observed", "DHT random", "DHT observed"]
    assert columns["VEH observed"].tolist() == [0.25, 0.20, 0.30]
    assert columns["VEH random"].tolist() == [0.08, 0.05, 0.10]
    # DHT: the None-observed row is dropped, 2 rows survive, sorted by
    # (replicate, image_num, nucleus_id): (1,3,1) then (2,5,1).
    assert columns["DHT observed"].tolist() == [0.60, 0.55]
    assert columns["DHT random"].tolist() == [0.45, 0.35]


def test_write_sheet_is_first_values_only_and_pads_with_empty_not_zero():
    wb = Workbook()
    columns = {
        "VEH random": [0.1, 0.2],
        "VEH observed": [0.3, 0.4],
        "DHT random": [0.5],
        "DHT observed": [0.6],
    }
    s4.write_moc_rand_vs_observed_sheet(wb, columns, None)
    # A second sheet, so the new sheet's position is actually exercised
    # (wb.active alone would trivially be "first" with only one sheet ever
    # created).
    wb.create_sheet("Something Else")

    assert wb.sheetnames[0] == "MOC random vs observed"
    ws = wb["MOC random vs observed"]
    assert [ws.cell(row=1, column=j).value for j in range(1, 5)] == [
        "VEH random", "VEH observed", "DHT random", "DHT observed",
    ]
    assert ws["A1"].font.bold is True
    assert ws["C1"].font.bold is True

    assert ws["A2"].value == 0.1
    assert ws["A3"].value == 0.2
    assert ws["B2"].value == 0.3
    assert ws["C2"].value == 0.5
    assert ws["D2"].value == 0.6

    # DHT columns are shorter (1 value vs VEH's 2): row 3 must be genuinely
    # empty, never 0 and never "".
    assert ws["C3"].value is None
    assert ws["D3"].value is None

    for row in ws.iter_rows():
        for cell in row:
            if isinstance(cell.value, str):
                assert not cell.value.startswith("="), f"formula cell on a values-only sheet: {cell.coordinate}"


def test_write_sheet_missing_message_when_no_columns():
    wb = Workbook()
    s4.write_moc_rand_vs_observed_sheet(
        wb, None, "randomization did not run for this condition (looked for foo.csv, not found)."
    )
    ws = wb.active
    assert ws.title == "MOC random vs observed"
    assert ws["A1"].value == "randomization did not run for this condition (looked for foo.csv, not found)."
    # Nothing else on the sheet.
    assert ws["B1"].value is None
    assert ws["A2"].value is None
