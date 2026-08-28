#!/usr/bin/env python3
"""Tests for gui_app.py's non-widget logic and widget construction.

The GUI is a thin wrapper over run.py; what must not silently break are the
pieces the lab relies on without seeing: the session config it writes (paths
must be absolute and foci_params must point into the bundle), the stdout
markers it parses for progress, and that the whole widget tree constructs.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest
import yaml

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import gui_app  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_session_config_paths_absolute_and_loadable(tmp_path, monkeypatch) -> None:
    monkeypatch.setattr(gui_app, "_settings_dir", lambda: tmp_path)
    data = tmp_path / "DATA"
    results = tmp_path / "results"
    data.mkdir()
    out = gui_app._write_session_config(data, results)

    raw = yaml.safe_load(out.read_text(encoding="utf-8"))
    assert Path(raw["paths"]["data_root"]) == data
    assert Path(raw["paths"]["results_root"]) == results
    assert Path(raw["paths"]["foci_params"]) == REPO_ROOT / "foci_params.yaml"

    # The real loader must accept it exactly as run.py will receive it.
    from pipeline import config as config_mod

    config = config_mod.load_config(out)
    assert config["paths"]["data_root"] == data


def test_progress_regexes_match_real_log_lines() -> None:
    run_line = "[2026-08-13T22:14:50] [run] step1_extract_nuclei.py --config x --assay MED1_IF"
    skip_line = "[2026-08-13T22:14:50] [skip] step2_ingest_foci.py (MED1_IF): exists"
    progress_line = "[2026-08-13T23:23:16] [default] progress: 36/90 images (0.22 img/s, ~247s remaining, 1 nuclei this image)"
    assert gui_app._RE_STEP.search(run_line).groups() == ("run", "step1_extract_nuclei.py")
    assert gui_app._RE_STEP.search(skip_line).groups() == ("skip", "step2_ingest_foci.py")
    assert gui_app._RE_PROGRESS.search(progress_line).groups() == ("36", "90")
    assert gui_app._RE_RUN_FOLDER.match("Run folder: C:\\x\\results\\260813_1_IF-MED1").group(1)
    assert gui_app._RE_VIEWER.match("Combined viewer: none (MOC-only mode)").group(1).startswith("none")


def test_step_weights_cover_every_step_script() -> None:
    for script in [
        "step1_extract_nuclei.py", "step2_ingest_foci.py", "step3_colocalization.py",
        "step3_randomization.py", "step4_aggregate.py",
        "build_representative_panels.py", "render_combined.py",
    ]:
        assert script in gui_app._STEP_WEIGHTS


def test_widget_tree_constructs_and_progress_math_works() -> None:
    import tkinter as tk

    try:
        root = tk.Tk()
    except tk.TclError:
        pytest.skip("no display available")
    root.withdraw()
    try:
        app = gui_app.App(root)
        app._progress_total = 17.0
        app._current_step = "step3_randomization.py"
        app._progress_done = 5.0
        app._update_bar(0.5)
        value = app.progress.cget("value")
        assert 0 < value < 1000
        app._handle_line("[2026-08-13T22:14:50] [run] step4_aggregate.py --run-dir x")
        assert app._current_step == "step4_aggregate.py"
        app._handle_line("Run folder: C:\\somewhere\\260814_1_IF-MED1")
        assert app.run_folder == Path("C:\\somewhere\\260814_1_IF-MED1")
    finally:
        root.destroy()


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
