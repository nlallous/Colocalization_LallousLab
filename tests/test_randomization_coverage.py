#!/usr/bin/env python3
"""Sanity tests for step3_randomization.py's per-nucleus coverage accounting:
every nucleus gets exactly one row (foci_flag), no silent skips.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_randomization_coverage.py

Covers: foci_flag classification (ok / low_n / no_gfp / no_partner / no_either),
None-safe _null_stats_row/_costes_row (used to build placeholder rows for
skipped/errored nuclei), _placeholder_row's schema completeness,
_blank_null_test_columns nulling only the derived comparison columns (not the
raw observed ones), and coverage_table/format_coverage_table's per-group
accounting (total always equals the sum of every flag's count).
"""

from __future__ import annotations

import math
import sys
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import step3_randomization as s3r  # noqa: E402


def _is_nan(v) -> bool:
    return isinstance(v, float) and math.isnan(v)


def test_foci_flag_classification():
    assert s3r._foci_flag(0, 0, low_n_threshold=5) == "no_foci_either_channel"
    assert s3r._foci_flag(0, 12, low_n_threshold=5) == "no_gfp_foci"
    assert s3r._foci_flag(12, 0, low_n_threshold=5) == "no_partner_foci"
    assert s3r._foci_flag(1, 12, low_n_threshold=5) == "low_n_gfp_foci"
    assert s3r._foci_flag(4, 12, low_n_threshold=5) == "low_n_gfp_foci"
    assert (
        s3r._foci_flag(5, 12, low_n_threshold=5) == "ok"
    )  # boundary: == threshold is NOT low
    assert s3r._foci_flag(50, 50, low_n_threshold=5) == "ok"
    print("test_foci_flag_classification: PASS")


def test_null_stats_row_and_costes_row_handle_none():
    row = s3r._null_stats_row("moc", None)
    expected_keys = {
        "moc_observed",
        "moc_null_mean",
        "moc_null_sd",
        "moc_z",
        "moc_p",
        "moc_enrichment",
    }
    assert set(row.keys()) == expected_keys, row.keys()
    assert all(_is_nan(v) for v in row.values())

    costes_row = s3r._costes_row("M1", None)
    assert _is_nan(costes_row["M1_costes_p"])
    assert costes_row["M1_costes_significant"] is False
    print("test_null_stats_row_and_costes_row_handle_none: PASS")


def test_placeholder_row_has_full_schema_and_correct_identity():
    class FakeJob:
        assay_name = "PLA"
        sample_id = "PLA_1_DHT_0042"
        replicate = 1
        treatment = "DHT"
        image_num = 42

    row = s3r._placeholder_row(FakeJob(), nucleus_id=3, red_label="PLA", flag="error")
    assert row["sample_id"] == "PLA_1_DHT_0042"
    assert row["nucleus_id"] == 3
    assert row["foci_flag"] == "error"
    assert row["replicate"] == 1 and row["treatment"] == "DHT"
    # Every null-tested + Costes column must be present (NaN), so a
    # placeholder row never produces a ragged CSV when concatenated with real
    # rows from other nuclei/images.
    for prefix in s3r.NULL_TEST_PREFIXES:
        for suffix in ("observed", "null_mean", "null_sd", "z", "p", "enrichment"):
            key = f"{prefix}_{suffix}"
            assert key in row, f"missing {key}"
            assert _is_nan(row[key]), f"{key} should be NaN, got {row[key]}"
    for prefix in s3r.COSTES_PREFIXES:
        assert _is_nan(row[f"{prefix}_costes_p"])
    print("test_placeholder_row_has_full_schema_and_correct_identity: PASS")


def test_blank_null_test_columns_keeps_observed_nulls_derived():
    """The bug this whole feature exists to fix: with 0 partner foci, MOC and
    Pearson's r are still mathematically defined against that channel's raw
    background intensity — a real-looking but meaningless number. Blanking
    must null the DERIVED comparison (null_mean/null_sd/z/p/enrichment) while
    leaving the raw observed value alone, so the analyst can still see what
    was measured without it being silently treated as a real null-test result.
    """
    row = {
        "moc_observed": 0.587471,
        "moc_null_mean": 0.4,
        "moc_null_sd": 0.1,
        "moc_z": 1.87,
        "moc_p": 0.864068,
        "moc_enrichment": 0.805761,
        "obj_overlap_observed": 0.0,
        "obj_overlap_p": 1.0,
        "obj_overlap_enrichment": float("nan"),
        "pearson_r_costes_observed": 0.3,
        "pearson_r_costes_p": 0.5,
        "pearson_r_costes_significant": True,
    }
    s3r._blank_null_test_columns(row)
    assert row["moc_observed"] == 0.587471  # untouched — genuine diagnostic value
    assert _is_nan(row["moc_p"])
    assert _is_nan(row["moc_enrichment"])
    assert row["obj_overlap_observed"] == 0.0  # untouched
    assert _is_nan(row["obj_overlap_p"])  # was a misleading 1.0, now NaN
    assert row["pearson_r_costes_observed"] == 0.3  # untouched
    assert _is_nan(row["pearson_r_costes_p"])
    assert row["pearson_r_costes_significant"] is False
    print("test_blank_null_test_columns_keeps_observed_nulls_derived: PASS")


def test_coverage_table_accounts_for_every_row():
    rows = []
    plan = [
        (1, "VEH", "ok", 3),
        (1, "VEH", "low_n_gfp_foci", 1),
        (1, "DHT", "no_partner_foci", 2),
        (2, "VEH", "error", 1),
        (2, "VEH", "missing_step2_masks", 1),
    ]
    for rep, treat, flag, n in plan:
        for _ in range(n):
            rows.append({"replicate": rep, "treatment": treat, "foci_flag": flag})
    df = pd.DataFrame(rows)

    table = s3r.coverage_table(df)
    assert table["total"].sum() == len(df)
    for _, row in table.iterrows():
        # total must equal the sum of every flag column, per row too, not
        # just in aggregate — this is the core "randomized + flagged = total"
        # guarantee the coverage table exists to prove.
        assert row["total"] == sum(row[f] for f in s3r.COVERAGE_FLAGS)

    rendered = s3r.format_coverage_table(table)
    assert "ALL" in rendered
    assert str(len(df)) in rendered  # the grand total appears somewhere
    print("test_coverage_table_accounts_for_every_row: PASS")


def test_coverage_table_empty_input():
    empty = pd.DataFrame(columns=["replicate", "treatment", "foci_flag"])
    table = s3r.coverage_table(empty)
    assert table.empty
    rendered = s3r.format_coverage_table(table)
    assert "no nuclei processed" in rendered
    print("test_coverage_table_empty_input: PASS")


if __name__ == "__main__":
    test_foci_flag_classification()
    test_null_stats_row_and_costes_row_handle_none()
    test_placeholder_row_has_full_schema_and_correct_identity()
    test_blank_null_test_columns_keeps_observed_nulls_derived()
    test_coverage_table_accounts_for_every_row()
    test_coverage_table_empty_input()
    print("\nAll randomization-coverage sanity tests passed.")
