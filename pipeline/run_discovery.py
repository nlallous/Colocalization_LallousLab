"""Discovery of the latest completed run per assay under results_root.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Used by render_combined.py to find "the most recent finished run for each
assay" when building the combined multi-assay viewer.

Two run-dir shapes are both supported, since either can be present under the
same results_root at once (older flat runs alongside newer run.py-produced
combined ones):
  flat:   results_root/YYMMDD_HHMMSS_<LABEL>/step1_nuclei/...           (a single
          assay's own step1_extract_nuclei.py --assay X invocation, no --run-dir)
  nested: results_root/YYMMDD_HHMMSS_<LABELS>/<assay_folder_label>/step1_nuclei/...
          (run.py's one-command multi-assay run — one subfolder per assay
          inside a single combined run folder)
"""

from __future__ import annotations

from pathlib import Path

import pandas as pd


def latest_runs_by_assay(results_root: Path) -> dict[str, Path]:
    """Map assay_name -> its most recent completed run dir under results_root
    (flat or nested one level down — see module docstring). Top-level run
    dirs are named YYMMDD_HHMMSS_<LABEL(S)> (see pipeline/logging_utils.
    new_run_dir), which sorts lexicographically in chronological order, so
    iterating newest-first and keeping the first completed match per assay
    gives each assay's latest run regardless of which shape produced it.
    "Completed" means it has a step3_coloc/colocalization_per_nucleus.csv;
    which assay a run dir belongs to comes from its own
    step1_nuclei/sample_manifest.csv (the 'assay' column), never the run
    dir's name or location.
    """
    latest: dict[str, Path] = {}
    if not results_root.exists():
        return latest

    def candidate_dirs():
        for p in sorted((d for d in results_root.iterdir() if d.is_dir()), reverse=True):
            if (p / "step1_nuclei").is_dir():
                yield p  # flat: p itself is one assay's run dir
                continue
            for child in p.iterdir():  # nested: each subfolder is one assay's run dir
                if child.is_dir() and (child / "step1_nuclei").is_dir():
                    yield child

    for run_dir in candidate_dirs():
        manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"
        coloc_path = run_dir / "step3_coloc" / "colocalization_per_nucleus.csv"
        if not manifest_path.exists() or not coloc_path.exists():
            continue
        manifest = pd.read_csv(manifest_path, usecols=["assay"], encoding="utf-8")
        if manifest.empty:
            continue
        assay_name = manifest["assay"].iloc[0]
        latest.setdefault(assay_name, run_dir)
    return latest
