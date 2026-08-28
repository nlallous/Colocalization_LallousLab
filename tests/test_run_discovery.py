#!/usr/bin/env python3
"""Sanity tests for pipeline/run_discovery.py's latest_runs_by_assay().
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_run_discovery.py

Covers both run-dir shapes it must discover: a flat single-assay run
(results_root/YYMMDD_HHMMSS_LABEL/step1_nuclei/...) and a run.py-produced
nested combined run (results_root/YYMMDD_HHMMSS_LABELS/<assay_label>/
step1_nuclei/...) — plus that "newest wins" holds across a mix of both.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from pipeline.run_discovery import latest_runs_by_assay  # noqa: E402

FAILURES: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        FAILURES.append(message)
        print(f"FAIL: {message}")
    else:
        print(f"ok: {message}")


def _make_completed_run(run_dir: Path, assay: str) -> None:
    (run_dir / "step1_nuclei").mkdir(parents=True, exist_ok=True)
    (run_dir / "step3_coloc").mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"assay": [assay], "sample_id": ["x"]}).to_csv(
        run_dir / "step1_nuclei" / "sample_manifest.csv", index=False, encoding="utf-8"
    )
    pd.DataFrame({"sample_id": ["x"], "M1": [0.1]}).to_csv(
        run_dir / "step3_coloc" / "colocalization_per_nucleus.csv", index=False, encoding="utf-8"
    )


def _make_incomplete_run(run_dir: Path, assay: str) -> None:
    (run_dir / "step1_nuclei").mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"assay": [assay], "sample_id": ["x"]}).to_csv(
        run_dir / "step1_nuclei" / "sample_manifest.csv", index=False, encoding="utf-8"
    )
    # No step3_coloc/colocalization_per_nucleus.csv -> not "completed" yet.


def test_empty_results_root() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        results_root = Path(tmp) / "does_not_exist"
        check(latest_runs_by_assay(results_root) == {}, "nonexistent results_root returns {}")


def test_flat_run_discovered() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        results_root = Path(tmp)
        run_dir = results_root / "260101_000000_PLA"
        _make_completed_run(run_dir, "PLA")
        found = latest_runs_by_assay(results_root)
        check(found.get("PLA") == run_dir, f"flat run discovered at its own path (got {found})")


def test_nested_run_discovered() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        results_root = Path(tmp)
        combined_dir = results_root / "260101_000000_IF-MED1_PLA"
        med1_dir = combined_dir / "IF-MED1"
        pla_dir = combined_dir / "PLA"
        _make_completed_run(med1_dir, "MED1_IF")
        _make_completed_run(pla_dir, "PLA")
        found = latest_runs_by_assay(results_root)
        check(found.get("MED1_IF") == med1_dir, f"nested MED1_IF subfolder discovered (got {found.get('MED1_IF')})")
        check(found.get("PLA") == pla_dir, f"nested PLA subfolder discovered (got {found.get('PLA')})")


def test_incomplete_run_not_discovered() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        results_root = Path(tmp)
        run_dir = results_root / "260101_000000_PLA"
        _make_incomplete_run(run_dir, "PLA")
        found = latest_runs_by_assay(results_root)
        check("PLA" not in found, "a run missing colocalization_per_nucleus.csv is not treated as completed")


def test_newest_wins_across_flat_and_nested() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        results_root = Path(tmp)
        old_flat = results_root / "260101_000000_PLA"
        _make_completed_run(old_flat, "PLA")
        new_nested = results_root / "260102_000000_IF-MED1_PLA" / "PLA"
        _make_completed_run(new_nested, "PLA")
        found = latest_runs_by_assay(results_root)
        check(
            found.get("PLA") == new_nested,
            f"newer nested run wins over an older flat run for the same assay (got {found.get('PLA')})",
        )


def main() -> None:
    test_empty_results_root()
    test_flat_run_discovered()
    test_nested_run_discovered()
    test_incomplete_run_not_discovered()
    test_newest_wins_across_flat_and_nested()
    if FAILURES:
        print(f"\n{len(FAILURES)} failure(s)")
        sys.exit(1)
    print("\nAll tests passed")


if __name__ == "__main__":
    main()
