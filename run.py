#!/usr/bin/env python3
"""One command, the whole analysis: discovers every populated assay under
DATA/, then runs the complete pipeline — Steps 1-4, the randomization/Costes/
CCF null test, per-assay representative panels, and the combined multi-assay
checkpoint viewer — for all of them, into ONE timestamped results folder,
from a single no-argument invocation.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

    python3 run.py                    # MOC-only (default): computes and outputs only
                                       # the per-nucleus MOC metric and its Monte Carlo
                                       # random-vs-observed null test, then stops — no
                                       # other colocalization metric, no Costes'
                                       # randomization, no Van Steensel CCF, no
                                       # representative panels, no HTML viewer.
    python3 run.py --runFull          # the complete pipeline — every colocalization
    python3 run.py runFull            # metric, both null tests, representative panels,
                                       # and the HTML viewer. (Either spelling works.)
    python3 run.py --assay PLA        # just PLA's own chain (the viewer step, in
                                       # --runFull mode, still folds in any other assay
                                       # that already has a completed run on disk)
    python3 run.py --run-dir <path>   # attach to an existing run.py-created folder
                                       # and complete whatever's still missing

MOC-only by default (config.yaml's run.full: false): a bare `python3 run.py`
computes and writes only MOC (Manders' Overlap Coefficient) and its Monte Carlo
random-vs-observed null test, for every populated assay, and stops there — no
other colocalization metric, no Costes' randomization, no Van Steensel CCF, no
representative panels, and no HTML viewer are built. `--runFull` (or the bare
positional `runFull`) restores the complete pipeline described below exactly as
it always ran, MOC included. MOC's own numbers are always identical either way
— this flag only decides what runs, never how any metric is computed. Prints a
`Mode: ...` line at startup naming which mode is active.

Orchestration only — every number this produces comes from the exact same
step scripts a manual step-by-step invocation already uses (this script only
subprocess-calls them, mirroring run_all.py's own pattern, one process per
step); it never recomputes or reinterprets anything itself.

Folder layout produced, a single self-contained, zippable "receipt" of the
whole run, with nothing referenced from outside it and nothing written to
results_root itself:
    results/YYMMDD_HHMMSS_<LABELS>/            one folder for the whole run
        00_RESULTS/                              every condition's one MOC random vs observed
                                                  <treatment>.png per treatment, and
                                                  colocalization summary.xlsx, plus MOC.png
                                                  itself under --runFull only, collected and
                                                  renamed "<partner> <file>" (see
                                                  collect_results in pipeline/collect_results.py);
                                                  built in both modes
        config_used.yaml                         full resolved config snapshot
        foci_params_used.yaml                    nucleus_roi/gfp/partner params, this run
        run_log.txt                               seed, library versions, per-step timings
        run_summary.txt                            per-assay images/nuclei/coverage (same as stdout)
        inventory.csv                              every DATA/<assay>/ stem found, this run
        <assay_folder_label>/                    one per populated assay, e.g. IF-MED1/, PLA/
            step1_nuclei/  step2_foci/  step3_coloc/  step3_randomization/
            step4_summary/  graphs/per_assay/  graphs/combined_replicates/  panels/
        viewer/                                   render_combined.py, the one-stop-shop viewer,
                                                  --runFull only

Nothing is ever written to results_root itself or to a shared cross-run
folder (e.g. a top-level results/graphs/) — render_combined.py requires
--run-dir for exactly this reason (see its own module docstring). There is
no cross-assay comparison step or graph — every quantification (per-replicate
and per-assay combined-replicate) stays inside its own assay's own data,
never pooled or plotted against another assay (see step4_aggregate.py).

Resumable but complete: each per-assay step is skipped if its own output
already exists in that assay's subfolder — the exact same "skip if the output
file already exists" check run_all.py already uses for Steps 1-4, just
extended to also cover step3_randomization.py (previously missing from any
automated chain) and the run-level tools. Step 4 and the run-level tools
(build_representative_panels.py's panel, render_combined.py) always re-run
regardless — they're cheap (seconds) and must reflect whichever step
finished most recently (e.g. Step 4's own enrichment/z-score graphs depend
on randomization having completed), so skip-by-existence would risk showing
stale output on a resumed invocation.

The individual step scripts remain fully runnable on their own for debugging
(run_all.py, or any stepN_*.py / step3_randomization.py /
build_representative_panels.py / render_combined.py directly) — this script
only sequences them, it doesn't replace them.
"""

from __future__ import annotations

import argparse
import subprocess
import sys
from collections import deque
from pathlib import Path

import pandas as pd
import yaml

from check_inputs import check_assay
from pipeline import config as config_mod
from pipeline import collect_results as collect_results_mod
from pipeline import dataset
from pipeline import logging_utils
from step3_randomization import coverage_table, format_coverage_table

HERE = Path(__file__).resolve().parent


def populated_assays(config: dict) -> list[str]:
    """Every assay in config.yaml's `assays` block with at least one
    discoverable stem under DATA/<assay>/ — the exact same discovery
    (pipeline/dataset.discover_assay) step1_extract_nuclei.py itself uses, so
    this can never disagree with what Step 1 would actually find. An assay
    with an empty/nonexistent DATA/<assay>/ folder (e.g. RNAPOLII_IF before
    any data lands) is simply absent from the result — not an error.
    """
    data_root = config["paths"]["data_root"]
    found = []
    for assay_name in sorted(config["assays"]):
        assay_cfg = config_mod.resolve_assay(config, assay_name)
        samples = dataset.discover_assay(
            data_root, assay_name, assay_cfg["filename_pattern"], assay_cfg["overlay_suffixes"]
        )
        if samples:
            found.append(assay_name)
    return found


def write_foci_params_used(config: dict, run_dir: Path, log_fn) -> None:
    """Top-of-run-folder receipt of the resolved nucleus/foci params this run
    actually used — nucleus ROI extraction (Step 1) plus GFP/partner ingest
    (Step 2). Assay-agnostic (every assay in one run.py invocation shares the
    same foci_params.yaml), so one copy at the run root covers all of them;
    each assay's own step2_foci/foci_params_used.yaml is the same content,
    kept there too for that assay's own self-contained debugging.
    """
    out_path = run_dir / "foci_params_used.yaml"
    payload = {
        "nucleus_roi": config["nucleus_roi"],
        "gfp": config["foci_detection"]["gfp"],
        "partner": config["foci_detection"]["partner"],
    }
    with open(out_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(payload, f, sort_keys=False)
    log_fn(f"wrote {out_path}")


def write_inventory(config: dict, assays: list[str], run_dir: Path, log_fn) -> None:
    """Top-of-run-folder receipt of every DATA/<assay>/ stem found for this
    run's assays, at the moment run.py started — reuses check_inputs.py's own
    check_assay() (same discovery Step 1 itself uses) rather than
    re-implementing inventory logic. check_assay() also writes its own
    DATA/<assay>/inventory_report.csv as it always has; this is the SAME data,
    additionally collected here so the run folder alone documents what inputs
    produced it, with nothing to look up outside the folder.
    """
    frames = [check_assay(config, assay_name) for assay_name in assays]
    inventory_df = pd.concat(frames, ignore_index=True) if frames else pd.DataFrame()
    out_path = run_dir / "inventory.csv"
    inventory_df.to_csv(out_path, index=False, encoding="utf-8")
    log_fn(f"wrote {out_path} ({len(inventory_df)} stem(s) across {len(assays)} assay(s))")


STEP_FAILURE_TAIL_LINES = 40


def run_step(script: str, script_args: list[str], log_fn) -> None:
    """Run one step script, echoing its output live and, if it fails, copying
    the tail of that output (its traceback) into run_log.txt.

    The step's stdout/stderr are piped through this process rather than
    inherited: in the packaged windowed app the child's own console handles
    are not usable, so an inherited-handle crash message vanishes and the run
    log ends at a bare "[FAIL] ... exited 1" with no reason. Piping keeps the
    live stream (the GUI's progress markers still arrive line by line) AND
    puts the failure reason in the one file that gets sent back for support.
    """
    cmd = [sys.executable, str(HERE / script), *script_args]
    log_fn(f"[run] {script} {' '.join(script_args)}")
    tail: deque[str] = deque(maxlen=STEP_FAILURE_TAIL_LINES)
    proc = subprocess.Popen(
        cmd,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        encoding="utf-8",
        errors="replace",
        bufsize=1,
    )
    assert proc.stdout is not None
    for line in proc.stdout:
        line = line.rstrip("\n")
        tail.append(line)
        print(line, flush=True)
    returncode = proc.wait()
    if returncode != 0:
        log_fn(f"[FAIL] {script} exited {returncode} — last {len(tail)} line(s) of its output:")
        for line in tail:
            log_fn(f"    {line}")
        log_fn(f"[FAIL] {script} exited {returncode} — stopping run.py")
        sys.exit(returncode)


def run_assay_chain(
    config_path: str, assay_name: str, assay_run_dir: Path, log_fn, run_full: bool
) -> None:
    assay_run_dir.mkdir(parents=True, exist_ok=True)
    full_flag = ["--run-full"] if run_full else []

    step1_out = assay_run_dir / "step1_nuclei" / "nucleus_counts_summary.csv"
    if step1_out.exists():
        log_fn(f"[skip] step1_extract_nuclei.py ({assay_name}): {step1_out} already exists")
    else:
        run_step(
            "step1_extract_nuclei.py",
            ["--config", config_path, "--assay", assay_name, "--run-dir", str(assay_run_dir)],
            log_fn,
        )

    step2_out = assay_run_dir / "step2_foci" / "foci_properties.csv"
    if step2_out.exists():
        log_fn(f"[skip] step2_ingest_foci.py ({assay_name}): {step2_out} already exists")
    else:
        run_step("step2_ingest_foci.py", ["--config", config_path, "--run-dir", str(assay_run_dir)], log_fn)

    step3_out = assay_run_dir / "step3_coloc" / "colocalization_per_nucleus.csv"
    if step3_out.exists():
        log_fn(f"[skip] step3_colocalization.py ({assay_name}): {step3_out} already exists")
    else:
        run_step(
            "step3_colocalization.py",
            ["--config", config_path, "--run-dir", str(assay_run_dir), *full_flag],
            log_fn,
        )

    rand_out = assay_run_dir / "step3_randomization" / "randomization_per_nucleus.csv"
    if rand_out.exists():
        log_fn(f"[skip] step3_randomization.py --all ({assay_name}): {rand_out} already exists")
    else:
        run_step(
            "step3_randomization.py",
            ["--config", config_path, "--run-dir", str(assay_run_dir), "--all", *full_flag],
            log_fn,
        )

    # Always re-run: cheap (~1-2s), and must reflect whatever step3_randomization
    # just produced (or already had) so Step 4's enrichment/z-score graphs are
    # never stale on a resumed invocation.
    run_step(
        "step4_aggregate.py", ["--config", config_path, "--run-dir", str(assay_run_dir), *full_flag], log_fn
    )

    # MOC-only mode skips representative panels entirely: they always re-run
    # (like Step 4, above) and pipeline/figure_panel.py's nucleus selection
    # needs M1/M2 (the "most typical" criterion) plus object-overlap foci
    # counts to pick a candidate, none of which colocalization_per_nucleus.csv
    # carries when run_full is False — see README.md.
    if run_full:
        run_step(
            "build_representative_panels.py",
            ["--config", config_path, "--run-dir", str(assay_run_dir)],
            log_fn,
        )


def build_run_summary(assays: list[str], run_dir: Path, folder_label_by_assay: dict) -> str:
    """Per-assay images/nuclei + the randomization coverage table, plus an
    explicit `Step 1 nuclei == randomized + flagged` assertion so a
    Step1->Step2 dropout (a nucleus Step 1 selected that never gets a
    randomization_per_nucleus.csv row at all — see step3_randomization.py's
    own internal coverage-reconciliation check, which logs the same
    comparison into that assay's own run_log.txt) is loud in the ONE place
    everyone actually reads (this summary), not just buried in a per-assay
    log file nobody opens unless something already looked wrong.
    """
    lines = ["=== Run summary ==="]
    for assay_name in assays:
        assay_run_dir = run_dir / folder_label_by_assay[assay_name]
        counts_path = assay_run_dir / "step1_nuclei" / "nucleus_counts_summary.csv"
        rand_path = assay_run_dir / "step3_randomization" / "randomization_per_nucleus.csv"
        n_images = n_nuclei = None
        if counts_path.exists():
            counts_df = pd.read_csv(counts_path, encoding="utf-8")
            n_images, n_nuclei = len(counts_df), int(counts_df["n_nuclei"].sum())
        lines.append(f"\n{assay_name} ({folder_label_by_assay[assay_name]}): {n_images} images, {n_nuclei} nuclei")
        if rand_path.exists():
            rand_df = pd.read_csv(rand_path, encoding="utf-8")
            table = coverage_table(rand_df)
            lines.append(format_coverage_table(table))
            n_accounted = int(table["total"].sum()) if len(table) else 0
            if n_nuclei is None:
                pass
            elif n_accounted == n_nuclei:
                lines.append(f"  coverage check: {n_nuclei} Step 1 nuclei == {n_accounted} randomized+flagged — nothing missing")
            else:
                lines.append(
                    f"  *** COVERAGE MISMATCH: Step 1 selected {n_nuclei} nuclei but only {n_accounted} "
                    f"appear in randomization output ({n_nuclei - n_accounted} unaccounted for) — a nucleus "
                    "is silently missing between Step 1 and Step 3b; investigate before trusting these results ***"
                )
        else:
            lines.append("  (no randomization data)")
    return "\n".join(lines)


def resolve_run_full(args: argparse.Namespace, config: dict) -> bool:
    """The effective mode for this invocation: --runFull / the bare `runFull`
    positional both override config.yaml's run.full to True for this run only;
    otherwise config.yaml's own value (false by default) decides.
    """
    return bool(args.run_full or args.mode == "runFull" or config["run"]["full"])


# Windows' classic MAX_PATH is 260 characters, measured from the drive root.
# A run folder's own deepest files run up to ~140 characters below run_dir
# itself (see README.md's "Long paths" note). Warn once run_dir alone is
# already within that headroom, so a deeply-nested install location (a long
# OneDrive sync path is the usual culprit) surfaces the problem immediately,
# not partway through a multi-hour run when some file write finally hits it.
RUN_DIR_PATH_WARNING_THRESHOLD = 180


def warn_if_run_dir_path_long(run_dir: Path, log_fn) -> None:
    path_len = len(str(run_dir))
    if path_len > RUN_DIR_PATH_WARNING_THRESHOLD:
        log_fn(
            f"WARNING: run directory path is {path_len} characters long ({run_dir}), "
            f"on Windows, MAX_PATH is 260 characters from the drive root, and "
            "files this run writes below it can exceed that limit. Move the repo "
            "closer to the drive root, or enable Windows' long-path support (see "
            "README.md's \"Long paths\" note under Running on Windows)."
        )


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument(
        "mode",
        nargs="?",
        default=None,
        choices=["runFull"],
        help="Pass the bare word 'runFull' for the full analysis + viewer — "
        "identical to --runFull.",
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument(
        "--assay",
        default=None,
        help="Run only this assay's chain. Omit to run every populated assay found "
        "under DATA/ (the default, no-argument behavior).",
    )
    parser.add_argument(
        "--run-dir",
        default=None,
        help="Attach to an existing run.py-created folder and complete whatever's "
        "still missing, instead of starting a new timestamped run.",
    )
    parser.add_argument(
        "--runFull",
        dest="run_full",
        action="store_true",
        default=False,
        help="Run the complete pipeline (every colocalization metric, both null "
        "tests, representative panels, and the HTML viewer) instead of the "
        "MOC-only default. Same as the bare positional 'runFull'.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    run_full = resolve_run_full(args, config)
    config["run"]["full"] = run_full
    mode_message = (
        "Mode: runFull — full analysis + viewer"
        if run_full
        else "Mode: MOC-only (default) — pass runFull for the full analysis + viewer"
    )
    print(mode_message)

    assays = [args.assay] if args.assay else populated_assays(config)
    if not assays:
        print(
            "No populated assay found under DATA/ — nothing to run. "
            "Add data under DATA/<assay>/rep<N>/ and re-run check_inputs.py first."
        )
        sys.exit(1)

    folder_label_by_assay = {a: config_mod.resolve_assay(config, a)["folder_label"] for a in assays}
    run_labels = sorted(folder_label_by_assay.values())

    if args.run_dir:
        run_dir = Path(args.run_dir)
        if not run_dir.exists():
            print(f"--run-dir does not exist: {run_dir}")
            sys.exit(1)
        log_path = run_dir / "run_log.txt"
        if not log_path.exists():
            log_path = logging_utils.start_run_log(run_dir, config, int(config["seed"]))
    else:
        run_dir = logging_utils.new_run_dir(config["paths"]["results_root"], run_labels)
        log_path = logging_utils.start_run_log(run_dir, config, int(config["seed"]))

    log_fn = lambda msg: logging_utils.append_log_line(log_path, msg)  # noqa: E731
    log_fn(mode_message)
    log_fn(f"run.py: {len(assays)} assay(s) this invocation: {', '.join(assays)}")
    warn_if_run_dir_path_long(run_dir, log_fn)

    # Receipt files, written up front so the run folder documents its own
    # inputs/params from the very start, not just once everything finishes.
    write_inventory(config, assays, run_dir, log_fn)
    write_foci_params_used(config, run_dir, log_fn)

    for assay_name in assays:
        assay_run_dir = run_dir / folder_label_by_assay[assay_name]
        log_fn(f"=== {assay_name} ({folder_label_by_assay[assay_name]}) ===")
        run_assay_chain(args.config, assay_name, assay_run_dir, log_fn, run_full)

    # Built in both modes: the three-file-per-condition collected results
    # folder does not depend on run_full at all, only on what step4_aggregate.py
    # already wrote for each assay.
    results_dir, missing_results = collect_results_mod.collect_results(
        config, run_dir, assays, folder_label_by_assay, log_fn
    )

    if run_full:
        # Run-level output, scoped to this run folder — discovers every assay
        # with a completed run anywhere under results_root (not just the ones
        # this invocation processed), same as running it standalone always has.
        run_step("render_combined.py", ["--config", args.config, "--run-dir", str(run_dir)], log_fn)
    else:
        log_fn("[skip] render_combined.py: MOC-only mode — no HTML viewer built")

    summary = build_run_summary(assays, run_dir, folder_label_by_assay)
    results_files = sorted(p.name for p in results_dir.iterdir() if p.is_file())
    summary += "\n\n=== 00_RESULTS ===\n" + "\n".join(f"  {name}" for name in results_files)
    if missing_results:
        summary += "\n  missing:\n" + "\n".join(f"    {note}" for note in missing_results)
    (run_dir / "run_summary.txt").write_text(summary + "\n", encoding="utf-8")
    print("\n" + summary)
    print(f"\nRun folder: {run_dir}")
    print(f"Collected results: {results_dir}")
    for name in results_files:
        print(f"  {name}")
    if run_full:
        print(f"Combined viewer: {run_dir / 'viewer' / 'index.html'}")
    else:
        print("Combined viewer: none (MOC-only mode, pass --runFull to build it)")


if __name__ == "__main__":
    main()
