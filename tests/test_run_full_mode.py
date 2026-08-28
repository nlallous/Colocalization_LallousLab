#!/usr/bin/env python3
"""Tests for the MOC-only-by-default / --runFull mode switch (config.yaml's
run.full, run.py's resolve_run_full, and the column-stripping helpers it
drives in step3_randomization.py).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

These cover the mode-resolution and column-filtering logic in isolation —
pure functions with no file/image I/O. The actual per-nucleus output of
step3_colocalization.py/step3_randomization.py/step4_aggregate.py in each
mode (including that MOC's own numbers are byte-identical between modes) is
verified against real data by running the pipeline end to end in both modes,
not re-created here as a synthetic fixture (see README.md).
"""

from __future__ import annotations

import sys
from argparse import Namespace
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import run  # noqa: E402
import step3_randomization as s3r  # noqa: E402
import step4_aggregate as s4  # noqa: E402
from pipeline import config as config_mod  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent


def _args(run_full: bool = False, mode: "str | None" = None) -> Namespace:
    return Namespace(run_full=run_full, mode=mode)


def test_resolve_run_full_default_is_moc_only() -> None:
    config = {"run": {"full": False}}
    assert run.resolve_run_full(_args(), config) is False


def test_resolve_run_full_config_default_true() -> None:
    config = {"run": {"full": True}}
    assert run.resolve_run_full(_args(), config) is True


def test_resolve_run_full_cli_flag_overrides_config() -> None:
    config = {"run": {"full": False}}
    assert run.resolve_run_full(_args(run_full=True), config) is True


def test_resolve_run_full_bare_positional_overrides_config() -> None:
    config = {"run": {"full": False}}
    assert run.resolve_run_full(_args(mode="runFull"), config) is True


def test_config_yaml_defaults_to_moc_only() -> None:
    """The shipped config.yaml itself must default to MOC-only — a default
    `python3 run.py` with no flags must be MOC-only, not opt-in.
    """
    config = config_mod.load_config(REPO_ROOT / "config.yaml")
    assert config["run"]["full"] is False


# ── run.py's Windows path-length warning ───────────────────────────────────


def test_warn_if_run_dir_path_long_fires_past_threshold() -> None:
    messages = []
    long_dir = Path("/" + "x" * (run.RUN_DIR_PATH_WARNING_THRESHOLD + 1))
    run.warn_if_run_dir_path_long(long_dir, messages.append)
    assert len(messages) == 1
    assert "WARNING" in messages[0]
    assert "260" in messages[0]


def test_warn_if_run_dir_path_long_silent_under_threshold() -> None:
    messages = []
    short_dir = Path("/results/260807_120000_IF-MED1")
    run.warn_if_run_dir_path_long(short_dir, messages.append)
    assert messages == []


# ── step3_randomization.py's row-column filtering ─────────────────────────

_FULL_SCHEMA_ROW: dict = {
    # Always-present base columns.
    "assay": "MED1_IF",
    "sample_id": "MED1_IF_1_VEH_0001",
    "nucleus_id": 1,
    "foci_flag": "ok",
    "n_gfp_foci": 5,
    "n_partner_foci": 3,
    "moc_observed": 0.42,
    "forced_overlap_flag": False,
    # Non-MOC base columns — must be stripped in MOC-only mode.
    "M1": 0.5,
    "M2": 0.6,
    "pearson_r": 0.1,
    "nn_green_to_red_mean_um": 0.2,
    "nn_red_to_red_mean_um": 0.3,
}
for _prefix in s3r.NULL_TEST_PREFIXES:
    for _suffix in ("observed", "null_mean", "null_sd", "z", "p", "enrichment"):
        _FULL_SCHEMA_ROW[f"{_prefix}_{_suffix}"] = 1.0
for _prefix in s3r.COSTES_PREFIXES:
    for _suffix in ("costes_observed", "costes_null_mean", "costes_null_sd", "costes_z", "costes_p"):
        _FULL_SCHEMA_ROW[f"{_prefix}_{_suffix}"] = 1.0
    _FULL_SCHEMA_ROW[f"{_prefix}_costes_significant"] = True


def test_moc_only_row_keeps_base_and_moc_columns() -> None:
    stripped = s3r._moc_only_row(_FULL_SCHEMA_ROW)
    for key in ("assay", "sample_id", "nucleus_id", "foci_flag", "n_gfp_foci", "n_partner_foci",
                "moc_observed", "forced_overlap_flag"):
        assert key in stripped, f"base column {key!r} must survive MOC-only filtering"
    for suffix in ("observed", "null_mean", "null_sd", "z", "p", "enrichment"):
        assert f"moc_{suffix}" in stripped, f"moc_{suffix} must survive MOC-only filtering"


def test_moc_only_row_drops_every_non_moc_column() -> None:
    stripped = s3r._moc_only_row(_FULL_SCHEMA_ROW)
    for key in ("M1", "M2", "pearson_r", "nn_green_to_red_mean_um", "nn_red_to_red_mean_um"):
        assert key not in stripped, f"non-MOC base column {key!r} must be dropped in MOC-only mode"
    for prefix in s3r.NULL_TEST_PREFIXES:
        if prefix == "moc":
            continue
        for suffix in ("observed", "null_mean", "null_sd", "z", "p", "enrichment"):
            assert f"{prefix}_{suffix}" not in stripped, f"{prefix}_{suffix} must be dropped in MOC-only mode"
    for prefix in s3r.COSTES_PREFIXES:
        for suffix in ("costes_observed", "costes_null_mean", "costes_null_sd", "costes_z", "costes_p",
                       "costes_significant"):
            assert f"{prefix}_{suffix}" not in stripped, f"{prefix}_{suffix} must be dropped in MOC-only mode"


def test_moc_only_row_never_changes_a_kept_value() -> None:
    stripped = s3r._moc_only_row(_FULL_SCHEMA_ROW)
    for key, value in stripped.items():
        assert _FULL_SCHEMA_ROW[key] == value, f"{key} value changed by filtering — flag decides output only"


def test_finalize_row_full_mode_is_unfiltered() -> None:
    assert s3r._finalize_row(_FULL_SCHEMA_ROW, run_full=True) == _FULL_SCHEMA_ROW


def test_finalize_row_moc_only_mode_matches_moc_only_row() -> None:
    assert s3r._finalize_row(_FULL_SCHEMA_ROW, run_full=False) == s3r._moc_only_row(_FULL_SCHEMA_ROW)


# ── step4_aggregate.py's MOC-only metric lists ─────────────────────────────


def test_step4_moc_only_metrics_is_just_moc() -> None:
    assert s4.MOC_ONLY_METRICS == ["moc"]
    assert "moc" in s4.aggregate.KEY_METRICS


def test_step4_moc_only_randomization_metrics_are_a_subset() -> None:
    assert set(s4.MOC_ONLY_RANDOMIZATION_METRICS) <= set(s4.RANDOMIZATION_METRICS)
    assert set(s4.MOC_ONLY_RANDOMIZATION_METRICS) == {"moc_enrichment", "moc_z"}


def test_step4_randomization_base_metrics_has_moc_entry() -> None:
    # step4_aggregate._aggregate_one_variant slices {"moc": RANDOMIZATION_BASE_METRICS["moc"]}
    # directly — this must never KeyError.
    assert "moc" in s4.RANDOMIZATION_BASE_METRICS


if __name__ == "__main__":
    import pytest

    raise SystemExit(pytest.main([__file__, "-v"]))
