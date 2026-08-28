# -*- mode: python ; coding: utf-8 -*-
"""PyInstaller spec for the COLOC Pipeline app (Windows + macOS, onedir).

The pipeline's own .py files are bundled BOTH as importable modules (so
PyInstaller's dependency analysis collects numpy/scipy/skimage/... with their
official hooks) AND as plain data files (so app_entry.py's dispatcher can run
them via runpy exactly as `python script.py` would, and so multiprocessing's
spawn bootstrap can re-load step3_randomization.py from its real path).
No pipeline source is modified for packaging.
"""

import sys
from pathlib import Path

from PyInstaller.utils.hooks import collect_submodules

ROOT = Path(SPECPATH).resolve()  # noqa: F821 — SPECPATH injected by PyInstaller
sys.path.insert(0, str(ROOT))

APP_NAME = "COLOC Pipeline"

PIPELINE_SCRIPTS = [
    "run.py",
    "run_all.py",
    "check_inputs.py",
    "step1_extract_nuclei.py",
    "step2_ingest_foci.py",
    "step3_colocalization.py",
    "step3_randomization.py",
    "step4_aggregate.py",
    "build_representative_panels.py",
    "render.py",
    "render_combined.py",
    "validate_cellsens_ingest.py",
]

datas = [(str(ROOT / script), ".") for script in PIPELINE_SCRIPTS]
datas += [
    (str(ROOT / "config.yaml"), "."),
    (str(ROOT / "foci_params.yaml"), "."),
    (str(ROOT / "foci_params.default.yaml"), "."),
    (str(ROOT / "viewer" / "index.html"), "viewer"),
]
datas += [(str(p), "pipeline") for p in sorted((ROOT / "pipeline").glob("*.py"))]

hiddenimports = (
    [Path(script).stem for script in PIPELINE_SCRIPTS]
    + collect_submodules("pipeline")
    + [
        "threadpoolctl",
        "gui_app",
        # savefig() imports its backend dynamically — invisible to static analysis.
        "matplotlib.backends.backend_agg",
        "matplotlib.backends.backend_pdf",
        "matplotlib.backends.backend_svg",
    ]
)

if sys.platform == "win32":
    icon_file = ROOT / "installer" / "icon.ico"
elif sys.platform == "darwin":
    icon_file = ROOT / "installer" / "icon.icns"
else:
    icon_file = None
icon = str(icon_file) if icon_file is not None and icon_file.exists() else None

a = Analysis(
    [str(ROOT / "app_entry.py")],
    pathex=[str(ROOT)],
    datas=datas,
    hiddenimports=hiddenimports,
    excludes=["pytest", "ruff", "tests"],
    noarchive=False,
)

pyz = PYZ(a.pure)

exe = EXE(
    pyz,
    a.scripts,
    exclude_binaries=True,
    name=APP_NAME,
    console=False,
    icon=icon,
)

coll = COLLECT(
    exe,
    a.binaries,
    a.datas,
    name=APP_NAME,
)

if sys.platform == "darwin":
    app = BUNDLE(
        coll,
        name=f"{APP_NAME}.app",
        icon=icon,
        bundle_identifier="org.lallouslab.coloc",
        info_plist={
            "NSHighResolutionCapable": True,
            "LSMinimumSystemVersion": "11.0",
            "CFBundleShortVersionString": "1.0.0",
        },
    )
