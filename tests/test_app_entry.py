#!/usr/bin/env python3
"""Tests for app_entry.py's frozen-app dispatcher (runs unfrozen here).

The dispatcher is what makes the packaged app run pipeline scripts without
modifying them: bare names resolve against the bundle, outside paths are
refused, and dispatch imports the script's module and calls its main() —
module-import dispatch (never runpy-as-__main__) is what keeps
ProcessPoolExecutor-pickled worker functions resolvable in spawn children.
"""

from __future__ import annotations

import sys
from pathlib import Path

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

import app_entry  # noqa: E402

REPO_ROOT = Path(__file__).resolve().parent.parent


def test_resource_root_unfrozen_is_repo_root() -> None:
    assert app_entry.resource_root() == REPO_ROOT


def test_dispatch_refuses_script_outside_bundle(tmp_path) -> None:
    rogue = tmp_path / "rogue.py"
    rogue.write_text("raise RuntimeError('must never run')\n", encoding="utf-8")
    with pytest.raises(SystemExit, match="outside the app bundle"):
        app_entry._dispatch_script(str(rogue), [])


def test_dispatch_refuses_missing_bundled_script() -> None:
    with pytest.raises(SystemExit, match="not found"):
        app_entry._dispatch_script("no_such_script.py", [])


def test_dispatch_accepts_symlinked_bundle_script(tmp_path, monkeypatch) -> None:
    # macOS .app bundles symlink files between Contents/Frameworks (the root)
    # and Contents/Resources; resolve() follows the link outside the root.
    root = tmp_path / "Frameworks"
    resources = tmp_path / "Resources"
    root.mkdir()
    resources.mkdir()
    real = resources / "fake_bundled_script.py"
    real.write_text("def main():\n    raise SystemExit(0)\n", encoding="utf-8")
    (root / "fake_bundled_script.py").symlink_to(real)
    monkeypatch.setattr(app_entry, "resource_root", lambda: root)
    monkeypatch.syspath_prepend(str(root))
    with pytest.raises(SystemExit) as excinfo:
        app_entry._dispatch_script(str(root / "fake_bundled_script.py"), [])
    assert excinfo.value.code == 0


def test_dispatch_bare_name_runs_bundled_script_main(monkeypatch) -> None:
    # argparse --help exits 0 — proof the script's own main() ran with our argv.
    monkeypatch.setattr(sys, "argv", ["placeholder"])
    with pytest.raises(SystemExit) as excinfo:
        app_entry._dispatch_script("run.py", ["--help"])
    assert excinfo.value.code in (0, None)
    assert sys.argv[0].endswith("run.py")
    assert sys.argv[1:] == ["--help"]


def test_every_bundled_script_has_callable_main() -> None:
    # Import-dispatch calls <module>.main(); a script without one would only
    # fail at run time inside the packaged app, so pin it here instead.
    import importlib

    for stem in [
        "run", "run_all", "check_inputs",
        "step1_extract_nuclei", "step2_ingest_foci", "step3_colocalization",
        "step3_randomization", "step4_aggregate",
        "build_representative_panels", "render", "render_combined",
        "validate_cellsens_ingest",
    ]:
        module = importlib.import_module(stem)
        assert callable(getattr(module, "main", None)), f"{stem}.main() missing"


if __name__ == "__main__":
    pytest.main([__file__, "-v"])
