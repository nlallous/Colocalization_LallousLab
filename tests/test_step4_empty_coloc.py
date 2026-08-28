#!/usr/bin/env python3
"""Regression test: step4_aggregate must SKIP (not crash) an assay whose Step 3
output has zero nuclei — e.g. every image was skipped at Step 2 because its
overlay exports were missing/misnamed, which wrote a fully empty
colocalization_per_nucleus.csv that pandas raises EmptyDataError on.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import step4_aggregate
from pipeline import foci_source


def _variant() -> foci_source.FociSourceVariant:
    (variant,) = foci_source.resolve_variants({"gfp": "cellsens", "partner": "cellsens"})
    return variant


def test_empty_coloc_csv_skips_instead_of_crashing(tmp_path) -> None:
    run_dir = tmp_path
    (run_dir / "step3_coloc").mkdir()
    (run_dir / "step3_coloc" / "colocalization_per_nucleus.csv").write_text("", encoding="utf-8")
    log_path = run_dir / "run_log.txt"
    log_path.write_text("", encoding="utf-8")

    result = step4_aggregate._aggregate_one_variant({}, run_dir, log_path, "RNAPOLII_IF", _variant())

    assert result is None
    assert "SKIPPED step4" in log_path.read_text(encoding="utf-8")
    assert not (run_dir / "step4_summary").exists()


def test_zero_row_coloc_csv_skips_instead_of_crashing(tmp_path) -> None:
    run_dir = tmp_path
    (run_dir / "step3_coloc").mkdir()
    (run_dir / "step3_coloc" / "colocalization_per_nucleus.csv").write_text(
        "sample_id,nucleus_id,red_channel_label\n", encoding="utf-8"
    )
    log_path = run_dir / "run_log.txt"
    log_path.write_text("", encoding="utf-8")

    result = step4_aggregate._aggregate_one_variant({}, run_dir, log_path, "RNAPOLII_IF", _variant())

    assert result is None
    assert "SKIPPED step4" in log_path.read_text(encoding="utf-8")
