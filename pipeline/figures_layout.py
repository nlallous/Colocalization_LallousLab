"""Consolidates a run's scattered per-assay outputs into one `figures/`
folder organized BY TYPE — `figures/graphs/<metric>/` (every graph for one
metric, across all assays, together) and `figures/panels/<assay>/` (one
assay's representative panel — PNG, SVG + linked TIFFs, PDF/.ai — together) —
instead of by pipeline step. Wired into render_combined.py, once per
populated assay.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

A presentation/convenience copy, not a new source of truth: the viewer's
manifest still references each assay's own graphs/panels/ in place, exactly
as before this existed. Always COPIES (never symlinks or moves) — the
SVG+linked-TIFF panels need to be genuinely portable (zipped, moved to a PC),
which symlinks don't survive, and copying never risks the originals the
manifest/viewer depend on. Safe to delete and rebuild at any time by
re-running render_combined.py; never itself read by anything else in the
pipeline.
"""

from __future__ import annotations

import re
import shutil
from pathlib import Path
from typing import Callable

from pipeline.metric_groups import group_slug_for_stem

# Matches "<stem>.png", "<stem>.svg", "<stem>_clean.png", "<stem>_clean.svg",
# every per-metric graph file step4_aggregate.py writes to graphs/per_assay/
# and graphs/combined_replicates/. Deliberately does not match any other file
# type (e.g. a stray CSV) that might sit alongside these graphs: only a
# single metric's own image is ever copied into figures/.
_GRAPH_FILE_RE = re.compile(r"^(?P<stem>.+?)(?:_clean)?\.(?:png|svg)$")


def _stem_for_filename(filename: str) -> str | None:
    m = _GRAPH_FILE_RE.match(filename)
    return m.group("stem") if m else None


def organize_graphs_by_metric(
    assay_run_dir: Path, folder_label: str, figures_dir: Path, log_fn: Callable[[str], None]
) -> int:
    """Copies every `graphs/per_assay/` and `graphs/combined_replicates/`
    file (both combined and per-replicate, both stats and _clean, both png
    and svg) into `figures_dir/graphs/<metric_slug>/<folder_label>__<name>` —
    filename prefixed with the assay's own folder_label so two assays'
    same-named files (e.g. both have a "moc.png") never collide once
    consolidated into one shared per-metric folder. Returns the file count
    copied.
    """
    n = 0
    for sub in ("graphs/per_assay", "graphs/combined_replicates"):
        src_dir = assay_run_dir / sub
        if not src_dir.is_dir():
            continue
        for f in sorted(src_dir.iterdir()):
            if not f.is_file():
                continue
            stem = _stem_for_filename(f.name)
            if stem is None:
                continue
            slug = group_slug_for_stem(stem)
            dest_dir = figures_dir / "graphs" / slug
            dest_dir.mkdir(parents=True, exist_ok=True)
            shutil.copy2(f, dest_dir / f"{folder_label}__{f.name}")
            n += 1
    log_fn(f"organized {n} graph file(s) for {folder_label} into {figures_dir / 'graphs'}")
    return n


def organize_panels_by_assay(
    assay_run_dir: Path, folder_label: str, figures_dir: Path, log_fn: Callable[[str], None]
) -> int:
    """Copies this assay's whole `panels/` folder (PNG, `svg/` subfolder with
    the linked-TIFF SVG + its images, and the PDF/.ai) into
    `figures_dir/panels/<folder_label>/`. Returns the file count copied.
    """
    src_dir = assay_run_dir / "panels"
    if not src_dir.is_dir():
        return 0
    dest_dir = figures_dir / "panels" / folder_label
    if dest_dir.exists():
        shutil.rmtree(dest_dir)
    shutil.copytree(src_dir, dest_dir)
    n = sum(1 for p in dest_dir.rglob("*") if p.is_file())
    log_fn(f"organized {n} panel file(s) for {folder_label} into {dest_dir}")
    return n
