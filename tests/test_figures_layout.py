"""pytest tests for pipeline/figures_layout.py.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline.figures_layout import organize_graphs_by_metric, organize_panels_by_assay  # noqa: E402


@pytest.fixture()
def fake_assay_run_dir(tmp_path) -> Path:
    """A minimal stand-in for one assay's own run_dir: a few per_assay +
    combined_replicates graph files (stats + _clean, png + svg) covering
    more than one metric group, plus a stray non-graph CSV that must NOT be
    swept into figures/graphs/ (it's not a single metric's own graph), plus
    a panels/ folder (png, pdf, ai, svg + linked-tiff images subfolder).
    """
    run_dir = tmp_path / "assay_run"
    per_assay = run_dir / "graphs" / "per_assay"
    combined = run_dir / "graphs" / "combined_replicates"
    per_assay.mkdir(parents=True)
    combined.mkdir(parents=True)

    for name in ["moc.png", "moc.svg", "moc_clean.png", "moc_obs_vs_random.png", "M1.png"]:
        (per_assay / name).write_bytes(b"fake")
    for name in ["combined__moc.png", "combined__moc_clean.svg", "combined__M2.png"]:
        (combined / name).write_bytes(b"fake")
    (per_assay / "notes.csv").write_text("x,y\n1,2\n", encoding="utf-8")

    panels = run_dir / "panels"
    panels.mkdir()
    (panels / "TESTASSAY_representative_panel.png").write_bytes(b"fake-png")
    (panels / "TESTASSAY_representative_panel.pdf").write_bytes(b"fake-pdf")
    (panels / "TESTASSAY_representative_panel.ai").write_bytes(b"fake-pdf")
    (panels / "README.txt").write_text("readme", encoding="utf-8")
    svg_dir = panels / "svg"
    images_dir = svg_dir / "TESTASSAY_representative_panel_images"
    images_dir.mkdir(parents=True)
    (svg_dir / "TESTASSAY_representative_panel.svg").write_text("<svg></svg>", encoding="utf-8")
    (images_dir / "Rep1_VEH_DAPI.tif").write_bytes(b"fake-tiff")

    return run_dir


def test_organize_graphs_by_metric_groups_correctly_and_prefixes_filenames(fake_assay_run_dir, tmp_path):
    figures_dir = tmp_path / "figures"
    log_messages = []
    n = organize_graphs_by_metric(fake_assay_run_dir, "TESTASSAY", figures_dir, log_messages.append)

    # moc.png, moc.svg, moc_clean.png, moc_obs_vs_random.png (per_assay) +
    # combined__moc.png, combined__moc_clean.svg (combined_replicates) = 6
    moc_files = sorted(p.name for p in (figures_dir / "graphs" / "moc").iterdir())
    assert moc_files == [
        "TESTASSAY__combined__moc.png",
        "TESTASSAY__combined__moc_clean.svg",
        "TESTASSAY__moc.png",
        "TESTASSAY__moc.svg",
        "TESTASSAY__moc_clean.png",
        "TESTASSAY__moc_obs_vs_random.png",
    ]
    assert n == 8  # 6 moc + M1.png (m1/) + combined__M2.png (m2/)

    m1_files = [p.name for p in (figures_dir / "graphs" / "m1").iterdir()]
    assert m1_files == ["TESTASSAY__M1.png"]
    m2_files = [p.name for p in (figures_dir / "graphs" / "m2").iterdir()]
    assert m2_files == ["TESTASSAY__combined__M2.png"]

    assert any("TESTASSAY" in m for m in log_messages)


def test_organize_graphs_by_metric_never_copies_non_graph_files(fake_assay_run_dir, tmp_path):
    figures_dir = tmp_path / "figures"
    organize_graphs_by_metric(fake_assay_run_dir, "TESTASSAY", figures_dir, lambda _m: None)
    all_copied = [p.name for p in figures_dir.rglob("*") if p.is_file()]
    assert not any("notes" in name for name in all_copied)


def test_organize_graphs_by_metric_two_assays_never_collide(fake_assay_run_dir, tmp_path):
    figures_dir = tmp_path / "figures"
    organize_graphs_by_metric(fake_assay_run_dir, "AssayA", figures_dir, lambda _m: None)
    organize_graphs_by_metric(fake_assay_run_dir, "AssayB", figures_dir, lambda _m: None)
    moc_files = sorted(p.name for p in (figures_dir / "graphs" / "moc").iterdir())
    assert any(n.startswith("AssayA__") for n in moc_files)
    assert any(n.startswith("AssayB__") for n in moc_files)
    assert len(moc_files) == 12  # 6 each, no overwrite


def test_organize_panels_by_assay_copies_whole_tree_including_linked_tiffs(fake_assay_run_dir, tmp_path):
    figures_dir = tmp_path / "figures"
    log_messages = []
    n = organize_panels_by_assay(fake_assay_run_dir, "TESTASSAY", figures_dir, log_messages.append)

    dest = figures_dir / "panels" / "TESTASSAY"
    assert (dest / "TESTASSAY_representative_panel.png").exists()
    assert (dest / "TESTASSAY_representative_panel.pdf").exists()
    assert (dest / "TESTASSAY_representative_panel.ai").exists()
    assert (dest / "README.txt").exists()
    assert (dest / "svg" / "TESTASSAY_representative_panel.svg").exists()
    assert (dest / "svg" / "TESTASSAY_representative_panel_images" / "Rep1_VEH_DAPI.tif").exists()
    assert n == 6
    assert any("TESTASSAY" in m for m in log_messages)


def test_organize_panels_by_assay_missing_panels_dir_is_a_noop(tmp_path):
    empty_run_dir = tmp_path / "no_panels_here"
    empty_run_dir.mkdir()
    n = organize_panels_by_assay(empty_run_dir, "TESTASSAY", tmp_path / "figures", lambda _m: None)
    assert n == 0
    assert not (tmp_path / "figures").exists()
