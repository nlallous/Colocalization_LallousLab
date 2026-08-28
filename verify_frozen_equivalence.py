#!/usr/bin/env python3
"""Compare two run folders' numeric outputs for exact equivalence.

Release gate for the packaged app: a frozen-app run and a source-checkout run
on the same DATA and seed must produce identical numbers. Compares the
per-nucleus CSVs (sorted on stable keys, all columns, exact equality) and the
Excel workbook cell values. Timing/log files are expected to differ and are
not compared.

Usage:
    python verify_frozen_equivalence.py <run_dir_a> <run_dir_b>

Each argument is one assay's run folder (the folder holding step1_nuclei/,
step3_coloc/, ...). Exit code 0 = equivalent.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

import pandas as pd
from openpyxl import load_workbook

CSV_TARGETS = [
    ("step1_nuclei/nucleus_counts_summary.csv", ["sample_id"]),
    ("step2_foci/foci_properties.csv", ["sample_id", "nucleus_id", "channel", "focus_id"]),
    ("step3_coloc/colocalization_per_nucleus.csv", ["sample_id", "nucleus_id"]),
    ("step3_randomization/randomization_per_nucleus.csv", ["sample_id", "nucleus_id"]),
    ("step4_summary/per_image_summary.csv", ["sample_id"]),
    ("step4_summary/per_group_summary.csv", ["replicate", "treatment"]),
]


def _compare_csv(rel: str, sort_keys: list[str], dir_a: Path, dir_b: Path) -> list[str]:
    path_a, path_b = dir_a / rel, dir_b / rel
    if not path_a.exists() and not path_b.exists():
        return [f"SKIP {rel}: absent in both runs"]
    if not path_a.exists() or not path_b.exists():
        return [f"FAIL {rel}: present in only one run"]
    df_a = pd.read_csv(path_a, encoding="utf-8")
    df_b = pd.read_csv(path_b, encoding="utf-8")
    if list(df_a.columns) != list(df_b.columns):
        return [f"FAIL {rel}: column sets differ: {sorted(set(df_a) ^ set(df_b))}"]
    keys = [k for k in sort_keys if k in df_a.columns]
    df_a = df_a.sort_values(keys).reset_index(drop=True)
    df_b = df_b.sort_values(keys).reset_index(drop=True)
    if len(df_a) != len(df_b):
        return [f"FAIL {rel}: row counts differ: {len(df_a)} vs {len(df_b)}"]
    try:
        pd.testing.assert_frame_equal(df_a, df_b, check_exact=True)
    except AssertionError as exc:
        return [f"FAIL {rel}: values differ — {str(exc).splitlines()[-1]}"]
    return [f"OK   {rel}: {len(df_a)} rows identical"]


def _compare_workbook(dir_a: Path, dir_b: Path) -> list[str]:
    books_a = sorted((dir_a / "step4_summary").glob("*.xlsx"))
    books_b = sorted((dir_b / "step4_summary").glob("*.xlsx"))
    if not books_a or not books_b:
        return ["FAIL workbook: missing in one or both runs"]
    wb_a = load_workbook(books_a[0], read_only=True)
    wb_b = load_workbook(books_b[0], read_only=True)
    if wb_a.sheetnames != wb_b.sheetnames:
        return [f"FAIL workbook: sheet names differ: {wb_a.sheetnames} vs {wb_b.sheetnames}"]
    diffs = 0
    for name in wb_a.sheetnames:
        rows_a = [[c.value for c in row] for row in wb_a[name].iter_rows()]
        rows_b = [[c.value for c in row] for row in wb_b[name].iter_rows()]
        if rows_a != rows_b:
            diffs += 1
    if diffs:
        return [f"FAIL workbook: {diffs} sheet(s) differ"]
    return [f"OK   workbook: {len(wb_a.sheetnames)} sheets identical"]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run_dir_a", type=Path)
    parser.add_argument("run_dir_b", type=Path)
    args = parser.parse_args()

    lines: list[str] = []
    for rel, keys in CSV_TARGETS:
        lines += _compare_csv(rel, keys, args.run_dir_a, args.run_dir_b)
    lines += _compare_workbook(args.run_dir_a, args.run_dir_b)

    failed = any(line.startswith("FAIL") for line in lines)
    print(f"Equivalence check: {args.run_dir_a} vs {args.run_dir_b}")
    for line in lines:
        print(f"  {line}")
    print("RESULT:", "NOT EQUIVALENT" if failed else "EQUIVALENT")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
