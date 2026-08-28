"""pytest tests for pipeline/collect_results.py.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
from pathlib import Path

import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline.collect_results import collect_results  # noqa: E402


def _base_config(run_full: bool, foci_source_cfg=None) -> dict:
    return {
        "run": {"full": run_full},
        "assays": {
            "MED1_IF": {"red_label": "MED1", "folder_label": "IF-MED1"},
            "PLA": {"red_label": "PLA", "folder_label": "PLA"},
        },
        "filename_pattern": "(?P<treatment>VEH|DHT)",
        "overlay_suffixes": {"green": "_GREEN.png", "red": "_RED.png", "ref_nuc": "_NUC.png"},
        "foci_source": foci_source_cfg or {"gfp": "cellsens", "partner": "cellsens"},
    }


def _write_coloc_csv(run_dir: Path, folder_label: str, suffix: str, treatments: list[str]) -> None:
    step3 = run_dir / folder_label / f"step3_coloc{suffix}"
    step3.mkdir(parents=True)
    pd.DataFrame({"treatment": treatments}).to_csv(step3 / "colocalization_per_nucleus.csv", index=False)


def _write_deliverables(
    run_dir: Path,
    folder_label: str,
    assay_name: str,
    suffix: str = "",
    treatments: list[str] = ("VEH", "DHT"),
    include_moc_png: bool = True,
) -> None:
    graphs = run_dir / folder_label / f"graphs{suffix}" / "combined_replicates"
    step4 = run_dir / folder_label / f"step4_summary{suffix}"
    graphs.mkdir(parents=True)
    step4.mkdir(parents=True)
    if include_moc_png:
        (graphs / "moc.png").write_bytes(b"fake-moc-png")
    for treatment in treatments:
        (graphs / f"moc_obs_vs_random_{treatment}.png").write_bytes(f"fake-obs-vs-random-{treatment}".encode())
        (graphs / f"moc_obs_vs_random_{treatment}.svg").write_bytes(f"fake-obs-vs-random-{treatment}-svg".encode())
    (step4 / f"{assay_name}_colocalization_summary.xlsx").write_bytes(b"fake-xlsx")
    _write_coloc_csv(run_dir, folder_label, suffix, list(treatments) * 3)


def _log(messages):
    return messages.append


def test_collect_results_run_full_includes_moc_png(tmp_path):
    run_dir = tmp_path / "run"
    _write_deliverables(run_dir, "IF-MED1", "MED1_IF")
    _write_deliverables(run_dir, "PLA", "PLA")
    config = _base_config(run_full=True)
    folder_label_by_assay = {"MED1_IF": "IF-MED1", "PLA": "PLA"}
    messages = []

    results_dir, missing = collect_results(config, run_dir, ["MED1_IF", "PLA"], folder_label_by_assay, _log(messages))

    assert missing == []
    names = sorted(p.name for p in results_dir.iterdir() if p.is_file())
    assert names == [
        "MED1 colocalization summary.xlsx",
        "MED1 moc.png",
        "MED1 moc_obs_vs_random_DHT.png",
        "MED1 moc_obs_vs_random_DHT.svg",
        "MED1 moc_obs_vs_random_VEH.png",
        "MED1 moc_obs_vs_random_VEH.svg",
        "MOC legend.png",
        "MOC legend.svg",
        "PLA colocalization summary.xlsx",
        "PLA moc.png",
        "PLA moc_obs_vs_random_DHT.png",
        "PLA moc_obs_vs_random_DHT.svg",
        "PLA moc_obs_vs_random_VEH.png",
        "PLA moc_obs_vs_random_VEH.svg",
        "README.txt",
    ]
    assert (results_dir / "MED1 moc.png").read_bytes() == b"fake-moc-png"
    # VEH before DHT, matching every other treatment-ordering convention.
    assert (results_dir / "MED1 moc_obs_vs_random_VEH.png").read_bytes() == b"fake-obs-vs-random-VEH"
    assert (results_dir / "MED1 moc_obs_vs_random_VEH.svg").read_bytes() == b"fake-obs-vs-random-VEH-svg"
    readme = (results_dir / "README.txt").read_text(encoding="utf-8")
    assert "six files" in readme
    assert "<partner> moc.png" in readme
    assert any("15 file(s) collected" in message for message in messages)


def test_collect_results_default_mode_has_no_moc_png_and_no_missing_note(tmp_path):
    run_dir = tmp_path / "run"
    # step4_aggregate.py never writes moc.png in default mode, so the
    # fixture does not either: this is what a genuine default run's own
    # graphs/combined_replicates/ actually looks like.
    _write_deliverables(run_dir, "IF-MED1", "MED1_IF", include_moc_png=False)
    config = _base_config(run_full=False)
    messages = []

    results_dir, missing = collect_results(config, run_dir, ["MED1_IF"], {"MED1_IF": "IF-MED1"}, _log(messages))

    assert missing == []
    names = sorted(p.name for p in results_dir.iterdir() if p.is_file())
    assert names == [
        "MED1 colocalization summary.xlsx",
        "MED1 moc_obs_vs_random_DHT.png",
        "MED1 moc_obs_vs_random_DHT.svg",
        "MED1 moc_obs_vs_random_VEH.png",
        "MED1 moc_obs_vs_random_VEH.svg",
        "MOC legend.png",
        "MOC legend.svg",
        "README.txt",
    ]
    assert not any("moc.png" in note for note in missing)
    assert not any("missing" in m for m in messages)
    readme = (results_dir / "README.txt").read_text(encoding="utf-8")
    assert "five files" in readme
    assert "<partner> moc.png" not in readme
    assert any("8 file(s) collected" in message for message in messages)


def test_collect_results_records_missing_files(tmp_path):
    run_dir = tmp_path / "run"
    graphs = run_dir / "IF-MED1" / "graphs" / "combined_replicates"
    step4 = run_dir / "IF-MED1" / "step4_summary"
    graphs.mkdir(parents=True)
    step4.mkdir(parents=True)
    (graphs / "moc.png").write_bytes(b"fake-moc-png")
    # moc_obs_vs_random_<treatment>.png deliberately absent (e.g. randomization never ran)
    (step4 / "MED1_IF_colocalization_summary.xlsx").write_bytes(b"fake-xlsx")
    _write_coloc_csv(run_dir, "IF-MED1", "", ["VEH", "DHT"] * 3)
    config = _base_config(run_full=True)
    messages = []

    results_dir, missing = collect_results(config, run_dir, ["MED1_IF"], {"MED1_IF": "IF-MED1"}, _log(messages))

    assert len(missing) == 4
    assert any("moc_obs_vs_random_VEH.png" in note for note in missing)
    assert any("moc_obs_vs_random_VEH.svg" in note for note in missing)
    assert any("moc_obs_vs_random_DHT.png" in note for note in missing)
    assert any("moc_obs_vs_random_DHT.svg" in note for note in missing)
    assert (results_dir / "MED1 moc.png").exists()
    assert not (results_dir / "MED1 moc_obs_vs_random_VEH.png").exists()
    assert not (results_dir / "MED1 moc_obs_vs_random_VEH.svg").exists()
    readme = (results_dir / "README.txt").read_text(encoding="utf-8")
    assert "Missing from this run" in readme
    assert missing[0] in readme
    assert any("missing" in m for m in messages)


@pytest.mark.parametrize("empty_csv", ["", "treatment\n"])
def test_collect_results_empty_assay_does_not_abort_completed_assays(tmp_path, empty_csv):
    run_dir = tmp_path / "run"
    _write_deliverables(run_dir, "IF-MED1", "MED1_IF", include_moc_png=False)
    rnapii_step3 = run_dir / "IF-RNAPOLII" / "step3_coloc"
    rnapii_step3.mkdir(parents=True)
    (rnapii_step3 / "colocalization_per_nucleus.csv").write_text(empty_csv, encoding="utf-8")
    config = _base_config(run_full=False)
    config["assays"]["RNAPOLII_IF"] = {
        "red_label": "RNAPOLII",
        "folder_label": "IF-RNAPOLII",
    }
    messages = []

    results_dir, missing = collect_results(
        config,
        run_dir,
        ["MED1_IF", "RNAPOLII_IF"],
        {"MED1_IF": "IF-MED1", "RNAPOLII_IF": "IF-RNAPOLII"},
        _log(messages),
    )

    assert (results_dir / "MED1 colocalization summary.xlsx").exists()
    assert len(missing) == 1
    assert "RNAPOLII: colocalization summary.xlsx not found" in missing[0]
    assert any("RNAPOLII: colocalization summary.xlsx not found" in message for message in messages)


def test_collect_results_third_treatment_gets_its_own_file(tmp_path):
    run_dir = tmp_path / "run"
    _write_deliverables(run_dir, "IF-MED1", "MED1_IF", treatments=["VEH", "DHT", "SHAM"])
    config = _base_config(run_full=True)
    messages = []

    results_dir, missing = collect_results(config, run_dir, ["MED1_IF"], {"MED1_IF": "IF-MED1"}, _log(messages))

    assert missing == []
    names = sorted(p.name for p in results_dir.iterdir() if p.is_file())
    assert "MED1 moc_obs_vs_random_SHAM.png" in names
    # SHAM is neither VEH nor DHT, so it sorts after them, alphabetically.
    assert names.index("MED1 moc_obs_vs_random_SHAM.png") > names.index("MED1 moc_obs_vs_random_DHT.png")


def test_collect_results_both_variants_get_distinct_names(tmp_path):
    run_dir = tmp_path / "run"
    _write_deliverables(run_dir, "IF-MED1", "MED1_IF", suffix="_cellsens")
    _write_deliverables(run_dir, "IF-MED1", "MED1_IF", suffix="_detected")
    config = _base_config(run_full=True, foci_source_cfg={"gfp": "both", "partner": "cellsens"})
    messages = []

    results_dir, missing = collect_results(config, run_dir, ["MED1_IF"], {"MED1_IF": "IF-MED1"}, _log(messages))

    assert missing == []
    names = sorted(p.name for p in results_dir.iterdir() if p.is_file() and p.name != "README.txt")
    assert names == [
        "MED1 cellsens colocalization summary.xlsx",
        "MED1 cellsens moc.png",
        "MED1 cellsens moc_obs_vs_random_DHT.png",
        "MED1 cellsens moc_obs_vs_random_DHT.svg",
        "MED1 cellsens moc_obs_vs_random_VEH.png",
        "MED1 cellsens moc_obs_vs_random_VEH.svg",
        "MED1 detected colocalization summary.xlsx",
        "MED1 detected moc.png",
        "MED1 detected moc_obs_vs_random_DHT.png",
        "MED1 detected moc_obs_vs_random_DHT.svg",
        "MED1 detected moc_obs_vs_random_VEH.png",
        "MED1 detected moc_obs_vs_random_VEH.svg",
        "MOC legend.png",
        "MOC legend.svg",
    ]
    assert any("2 foci-source variants" in m for m in messages)
