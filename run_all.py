#!/usr/bin/env python3
"""Chain step1 -> step4 for one assay, then build that run's viewer, in one run
directory.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Each step is skipped if its output already exists in the target run dir (steps are
cacheable/re-runnable). No checkpoint gating: Step 1 is a deterministic extraction
of the selected nuclei, not an algorithm choice to confirm, and there's no QC gate
to review either. Before scaling to the full dataset, use
validate_cellsens_ingest.py to review the foci ingest on a representative subset —
see README.md. Run check_inputs.py first if you haven't already, to confirm
DATA/<assay>/ actually has what this chain expects.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

# (output path relative to run_dir, step script that produces it)
STEPS = [
    ("step1_nuclei/nucleus_counts_summary.csv", HERE / "step1_extract_nuclei.py"),
    ("step2_foci/foci_properties.csv", HERE / "step2_ingest_foci.py"),
    ("step3_coloc/colocalization_per_nucleus.csv", HERE / "step3_colocalization.py"),
    # step4's xlsx filename is assay-specific (<assay>_colocalization_summary.xlsx);
    # per_image_summary.csv has a fixed name and is written in the same step, so it
    # doubles as the "has Step 4 already run" marker.
    ("step4_summary/per_image_summary.csv", HERE / "step4_aggregate.py"),
]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument(
        "--assay", required=True, help="Assay folder name under paths.data_root, e.g. MED1_IF"
    )
    parser.add_argument(
        "--run-dir",
        default=None,
        help="Attach to an existing run dir. Omit to start a new run (Step 1 creates it).",
    )
    args = parser.parse_args()

    if args.run_dir is None:
        print("No --run-dir given: running Step 1 only, which will create a new run.")
        result = subprocess.run(
            [
                sys.executable,
                str(HERE / "step1_extract_nuclei.py"),
                "--config",
                args.config,
                "--assay",
                args.assay,
            ]
        )
        sys.exit(result.returncode)

    run_dir = Path(args.run_dir)
    if not run_dir.exists():
        print(f"--run-dir does not exist: {run_dir}")
        sys.exit(1)

    for output_rel_path, script in STEPS:
        output_path = run_dir / output_rel_path
        if output_path.exists():
            print(f"[skip] {script.name}: {output_rel_path} already exists")
            continue

        print(f"[run] {script.name}")
        cmd = [sys.executable, str(script), "--config", args.config, "--run-dir", str(run_dir)]
        if script.name == "step1_extract_nuclei.py":
            cmd += ["--assay", args.assay]
        result = subprocess.run(cmd)
        if result.returncode != 0:
            print(f"{script.name} failed (exit {result.returncode}); stopping chain.")
            sys.exit(result.returncode)

    print("\nAll steps complete.")

    # Build this run's viewer (results + viewer live together in one self-contained
    # run_dir/ — see render.py). render.py's own render_step* functions are individually
    # resumable, but the existence check here is coarse (skip the whole build if
    # manifest.js is already there) — delete run_dir/viewer/manifest.js to force a
    # rebuild after re-running an earlier step with different output.
    viewer_manifest = run_dir / "viewer" / "manifest.js"
    if viewer_manifest.exists():
        print(f"[skip] render.py: {viewer_manifest} already exists")
    else:
        print("[run] render.py (building viewer)")
        result = subprocess.run(
            [
                sys.executable,
                str(HERE / "render.py"),
                str(run_dir),
                str(run_dir / "viewer"),
                "--config",
                args.config,
            ]
        )
        if result.returncode != 0:
            print(f"render.py failed (exit {result.returncode}); stopping chain.")
            sys.exit(result.returncode)


if __name__ == "__main__":
    main()
