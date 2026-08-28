#!/usr/bin/env python3
"""Sanity tests for pipeline/logging_utils.py's new_run_dir() naming contract.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_logging_utils.py

Covers the assay-labelled run-folder naming: single-assay runs get
YYMMDD_HHMMSS_<LABEL>, multi-assay runs (render_combined.py) get every
present assay's label joined with "_" (not "+" — awkward on Windows/URLs),
and a run never overwrites a prior one even within the
same second (parents=True, exist_ok=False raises).
"""

from __future__ import annotations

import re
import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from pipeline import logging_utils  # noqa: E402

FAILURES: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        FAILURES.append(message)
        print(f"FAIL: {message}")
    else:
        print(f"ok: {message}")


def test_single_assay_label() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        run_dir = logging_utils.new_run_dir(Path(tmp), "IF-MED1")
        check(
            re.fullmatch(r"\d{6}_\d{6}_IF-MED1", run_dir.name) is not None,
            f"single-assay run dir name matches YYMMDD_HHMMSS_IF-MED1 (got {run_dir.name!r})",
        )
        check(run_dir.exists(), "single-assay run dir was actually created")


def test_multi_assay_label_sorted_and_joined() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        run_dir = logging_utils.new_run_dir(Path(tmp), ["PLA", "IF-MED1", "IF-RNAPOLII"])
        check(
            run_dir.name.endswith("_IF-MED1_IF-RNAPOLII_PLA"),
            f"multi-assay labels are sorted and '_'-joined (got {run_dir.name!r})",
        )


def test_empty_labels_rejected() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        try:
            logging_utils.new_run_dir(Path(tmp), [])
            check(False, "empty assay_labels raises ValueError")
        except ValueError:
            check(True, "empty assay_labels raises ValueError")


def test_never_overwrites_prior_run() -> None:
    with tempfile.TemporaryDirectory() as tmp:
        run_dir = logging_utils.new_run_dir(Path(tmp), "PLA")
        try:
            # Same second, same label -> same folder name -> must not silently reuse it.
            run_dir.rmdir()  # clean up before re-creating so only the guard is tested
            run_dir.mkdir()  # pre-create it to simulate a prior run already existing
            logging_utils.new_run_dir(Path(tmp), "PLA")
            check(False, "re-creating an existing run dir name raises")
        except FileExistsError:
            check(True, "re-creating an existing run dir name raises")


def main() -> None:
    test_single_assay_label()
    test_multi_assay_label_sorted_and_joined()
    test_empty_labels_rejected()
    test_never_overwrites_prior_run()
    if FAILURES:
        print(f"\n{len(FAILURES)} failure(s)")
        sys.exit(1)
    print("\nAll tests passed")


if __name__ == "__main__":
    main()
