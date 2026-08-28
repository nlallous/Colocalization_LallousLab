#!/usr/bin/env python3
"""Frozen-app entry point: multiprocessing bootstrap, script dispatch, GUI launch.

This is the ONLY executable inside the packaged app (PyInstaller). It exists so
the pipeline's own code runs byte-identical to a source checkout:

1. `multiprocessing.freeze_support()` is called before anything else, so
   step3_randomization.py's ProcessPoolExecutor workers (spawned by re-invoking
   this same executable) bootstrap correctly on Windows/macOS.
2. run.py's `run_step()` launches each step as
   `[sys.executable, <bundle>/stepN_*.py, args...]`. In the frozen app,
   sys.executable IS this binary, so argv[1] arrives here as a path to a
   bundled .py file. The script is dispatched as an IMPORTED MODULE whose
   `main()` is called (every pipeline script's __main__ guard is exactly
   `main()`), never via runpy-as-__main__: functions a worker pool pickles
   (e.g. step3_randomization._process_one_image) must carry a stable,
   importable module name for spawn children to resolve. No pipeline file is
   modified to make this work.
3. With no script argument, the GUI (gui_app.py) is shown.

`--smoke-test` verifies the frozen bundle (imports + bundled data files) and
exits; used by CI on every build.
"""

from __future__ import annotations

import importlib
import multiprocessing
import os
import sys
from pathlib import Path


def resource_root() -> Path:
    """Folder holding the bundled pipeline sources (repo root when unfrozen)."""
    if getattr(sys, "frozen", False):
        return Path(sys._MEIPASS)  # type: ignore[attr-defined]  # noqa: SLF001
    return Path(__file__).resolve().parent


def _dispatch_script(script_arg: str, rest: list[str]) -> None:
    """Run a bundled pipeline script by importing it and calling its main()."""
    root = resource_root().resolve()
    candidate = Path(script_arg)
    if candidate.name == script_arg:
        # Bare names ("run.py") always resolve against the bundle, never the CWD.
        script = (root / script_arg).resolve()
    else:
        script = candidate.resolve()
    if root not in script.parents:
        # macOS .app bundles symlink bundled files between Contents/Frameworks
        # (sys._MEIPASS) and Contents/Resources, so resolve() can land outside
        # root. Accept the path only if it is the bundle's own copy.
        bundled = root / script.name
        if not (bundled.is_file() and bundled.resolve() == script):
            raise SystemExit(f"refusing to run script outside the app bundle: {script_arg}")
    if not script.is_file():
        raise SystemExit(f"bundled script not found: {script_arg}")
    sys.argv = [str(script), *rest]
    # Pipeline scripts import siblings (pipeline/, check_inputs, ...) by name.
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    module = importlib.import_module(script.stem)
    main_fn = getattr(module, "main", None)
    if not callable(main_fn):
        raise SystemExit(f"bundled script has no main() entry point: {script.name}")
    main_fn()


def _smoke_test() -> int:
    """Import every pipeline module and check bundled data; exit code 0 = pass."""
    root = resource_root()
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    failures: list[str] = []
    modules = [
        "run", "run_all", "check_inputs",
        "step1_extract_nuclei", "step2_ingest_foci", "step3_colocalization",
        "step3_randomization", "step4_aggregate",
        "build_representative_panels", "render", "render_combined",
        "validate_cellsens_ingest",
        "pipeline.config", "pipeline.dataset", "pipeline.colocalization",
        "pipeline.randomization", "pipeline.aggregate", "pipeline.collect_results",
        # savefig() imports these dynamically, so only a build that bundles
        # them survives the first .png/.pdf/.svg export of a real run.
        "matplotlib.backends.backend_agg",
        "matplotlib.backends.backend_pdf",
        "matplotlib.backends.backend_svg",
    ]
    for name in modules:
        try:
            mod = __import__(name)
        except Exception as exc:  # noqa: BLE001 — a smoke test reports, never raises
            failures.append(f"import {name}: {exc}")
            continue
        if "." not in name and not callable(getattr(mod, "main", None)):
            failures.append(f"{name} has no callable main() for dispatch")
    data_files = [
        "config.yaml", "foci_params.yaml", "foci_params.default.yaml",
        "viewer/index.html", "run.py", "step3_randomization.py",
    ]
    for rel in data_files:
        if not (root / rel).is_file():
            failures.append(f"missing bundled data file: {rel}")
    if failures:
        print("SMOKE TEST FAILED:")
        for line in failures:
            print(f"  {line}")
        return 1
    print(f"smoke test passed: {len(modules)} modules imported, "
          f"{len(data_files)} data files present, root={root}")
    return 0


def main() -> None:
    # Windowed-mode processes get sys.stdout/stderr = None unless redirected;
    # multiprocessing's own error reporting crashes writing to them.
    if sys.stdout is None:
        sys.stdout = open(os.devnull, "w", encoding="utf-8")  # noqa: SIM115
    if sys.stderr is None:
        sys.stderr = open(os.devnull, "w", encoding="utf-8")  # noqa: SIM115
    # Piped output is block-buffered by default; the GUI needs each pipeline
    # log line the moment it is printed to drive the progress bar live. Also
    # force UTF-8 with replacement on encode errors: Windows consoles default
    # to a legacy codepage (e.g. cp1252) that can't encode every character a
    # step script's stdout may emit (e.g. a stray U+FFFD), which otherwise
    # crashes run.py's run_step() while it echoes that child's output here.
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(line_buffering=True, encoding="utf-8", errors="replace")
    multiprocessing.freeze_support()
    args = sys.argv[1:]
    if args and args[0] == "--smoke-test":
        raise SystemExit(_smoke_test())
    if args and args[0].endswith(".py"):
        # A crash must surface as a nonzero exit for run.py's run_step(), not
        # as the windowed bootloader's blocking error dialog.
        try:
            _dispatch_script(args[0], args[1:])
        except SystemExit:
            raise
        except BaseException:  # noqa: BLE001
            import traceback

            traceback.print_exc()
            raise SystemExit(1) from None
        return
    from gui_app import run_gui  # deferred: keeps worker/dispatch starts light

    run_gui()


if __name__ == "__main__":
    main()
