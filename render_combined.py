#!/usr/bin/env python3
"""Builds the combined, multi-assay checkpoint viewer — one HTML viewer covering
every populated assay (MED1_IF, RNAPOLII_IF, PLA) and their replicates, with
assay include-toggles (any combination on at once, not a single-select), a
replicate/treatment filter, and each assay's own step views (including its
own per-replicate and combined-replicate Step 4 graphs — see
step4_aggregate.py). There is no cross-assay comparison view: quantification
always stays inside one assay's own data, never pooled or plotted against
another assay.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Auto-discovers each assay's own latest completed run
(pipeline.run_discovery.latest_runs_by_assay) and reads their already-computed
per-nucleus tables — it does not recompute anything. An assay with no
completed run yet (e.g. RNAPOLII_IF before any data lands) is NOT omitted —
it's listed in manifest["__emptyAssays"] with its own red_label/folder_label
still resolved, so the viewer can show its toggle greyed out with a "no data"
label instead of silently not mentioning it at all; once that assay is
populated and this script re-run, it moves from __emptyAssays into __assays
automatically, no viewer-side change needed.

`--run-dir <path>` is required — attaches to that already-existing run
folder (one run.py already created, or any other existing run folder passed
explicitly) and writes viewer/ inside it. When run.py is what created <path>
and every discovered assay's data lives nested inside it too
(<path>/<assay_folder_label>/step1_nuclei/...), the whole folder — every
assay's data and this viewer together — is genuinely self-contained/zippable
on its own (see "One self-contained run folder" in README.md).

`<LABELS>` (in run.py's own folder name, results_root/YYMMDD_HHMMSS_<LABELS>/)
is every discovered assay's own `folder_label` (config.yaml's
assays.*.folder_label — e.g. IF-MED1, IF-RNAPOLII, PLA), joined with "+" in
sorted order, since this is the one script in the pipeline where a single run
folder genuinely covers more than one assay. viewer/gallery/ itself stays a
single shared pool (not physically split into per-assay subfolders): every
item's stem is already assay-prefixed (build_assay_manifest reuses each
assay's own sample_id, e.g. MED1_IF_2_DHT_0017__n1 vs PLA_1_VEH_0010__n1), so
there's no collision risk, and every render_step*/render_panels/
render_randomization_viz function in render.py resolves its PNGs'
relative src as gal_dir.parent — physically nesting gallery/ one level deeper
per assay would require threading an explicit viewer-root path through all of
those functions for no functional gain, just to satisfy the letter of "per-
assay subfolders" when assay-prefixed filenames already make the association
unambiguous.

Usage:
    python3 render_combined.py --run-dir results/YYMMDD_HHMMSS_<LABELS> [--config config.yaml]
"""

from __future__ import annotations

import argparse
import json
import shutil
from pathlib import Path

from pipeline import config as config_mod
from pipeline import logging_utils
from pipeline.figures_layout import organize_graphs_by_metric, organize_panels_by_assay
from pipeline.run_discovery import latest_runs_by_assay
from render import build_assay_manifest

HERE = Path(__file__).resolve().parent


def render_combined(config: dict, run_dir: Path) -> Path:
    """Build the combined viewer inside the already-existing `run_dir`. Never
    creates a new top-level results_root folder itself — see the module
    docstring for why the viewer always attaches to one specific run rather
    than owning a location of its own.
    """
    results_root = config["paths"]["results_root"]
    latest_runs = latest_runs_by_assay(results_root)

    if not latest_runs:
        raise RuntimeError(
            f"No assay has a completed run under {results_root} — nothing to build a "
            "combined viewer from. Run the pipeline for at least one assay first."
        )

    run_dir = Path(run_dir)
    seed = int(config["seed"])
    log_path = run_dir / "run_log.txt"
    if not log_path.exists():
        log_path = logging_utils.start_run_log(run_dir, config, seed)
    log_fn = lambda msg: logging_utils.append_log_line(log_path, msg)  # noqa: E731

    out_dir = run_dir / "viewer"
    out_dir.mkdir(parents=True, exist_ok=True)
    gal_dir = out_dir / "gallery"

    manifest: dict = {
        "__assays": [],
        "__emptyAssays": [],
        "__redLabel": {},
        "__folderLabel": {},
        "__counts": {},
        # Only the viewer's OWN first-run default (no localStorage choice saved
        # yet) — once the user toggles Stats in the viewer, that choice persists
        # in localStorage and always wins over this on every later manifest
        # rebuild, same as every other viewer toggle's relationship to its config.
        "__statsDefaultOn": bool(config.get("stats", {}).get("show_on_plots", True)),
    }
    for assay_name in sorted(config["assays"]):
        assay_cfg = config_mod.resolve_assay(config, assay_name)
        manifest["__redLabel"][assay_name] = assay_cfg["red_label"]
        manifest["__folderLabel"][assay_name] = assay_cfg["folder_label"]
        assay_run_dir = latest_runs.get(assay_name)
        if assay_run_dir is None:
            manifest["__emptyAssays"].append(assay_name)
            log_fn(
                f"{assay_name}: no completed run found under {results_root} — listed as "
                "empty (greyed, 'no data') in the viewer's assay toggles rather than "
                "omitted, so it lights up automatically once populated and re-run"
            )
            continue
        log_fn(f"{assay_name}: using {assay_run_dir.name}")
        assay_manifest = build_assay_manifest(
            config, assay_run_dir, gal_dir, log_fn=log_fn
        )
        # Convenience copy, grouped BY TYPE instead of by pipeline step —
        # never a new source of truth; the manifest above still references
        # assay_run_dir's own graphs/panels in place, unchanged.
        figures_dir = run_dir / "figures"
        organize_graphs_by_metric(assay_run_dir, assay_cfg["folder_label"], figures_dir, log_fn)
        organize_panels_by_assay(assay_run_dir, assay_cfg["folder_label"], figures_dir, log_fn)
        manifest["__assays"].append(assay_name)
        manifest["__counts"][assay_name] = {
            "images": len(
                {
                    m["sample_id"]
                    for m in assay_manifest["step1_nuclei"]["meta"].values()
                }
            ),
            "nuclei": len(assay_manifest["step1_nuclei"]["images"]),
        }
        manifest[assay_name] = assay_manifest

    with open(out_dir / "manifest.js", "w", encoding="utf-8") as f:
        f.write("var MANIFEST=" + json.dumps(manifest) + ";")

    shutil.copyfile(HERE / "viewer" / "index.html", out_dir / "index.html")
    log_fn(
        f"wrote combined viewer covering {len(manifest['__assays'])} assay(s): "
        f"{', '.join(manifest['__assays'])}"
    )
    return run_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument(
        "--run-dir",
        required=True,
        help="Attach to this existing run folder (e.g. one run.py already created). "
        "Required — see module docstring for why.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    run_dir = render_combined(config, Path(args.run_dir))
    print(f"\nCombined viewer: {run_dir / 'viewer' / 'index.html'}")
    print(f"run_dir={run_dir}")


if __name__ == "__main__":
    main()
