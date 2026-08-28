"""Determinism (seeding), library-version reporting, and per-run logging.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import copy
import importlib.metadata
import random
import time
from contextlib import contextmanager
from datetime import datetime
from pathlib import Path
from typing import Any, Iterator

import numpy as np
import yaml

TRACKED_PACKAGES = (
    "numpy",
    "scipy",
    "scikit-image",
    "tifffile",
    "pandas",
    "matplotlib",
    "openpyxl",
    "pyyaml",
    "tqdm",
    "imageio",
    "pillow",
    "matplotlib-scalebar",
)


def set_global_seed(seed: int) -> None:
    """Seed every source of randomness the pipeline touches."""
    random.seed(seed)
    np.random.seed(seed)


def library_versions() -> dict[str, str]:
    """Installed version of every tracked package, keyed by its PyPI name."""
    versions = {}
    for pkg in TRACKED_PACKAGES:
        try:
            versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            versions[pkg] = "NOT INSTALLED"
    return versions


def new_run_dir(results_root: Path, assay_labels: str | list[str]) -> Path:
    """Create and return results_root/YYMMDD_HHMMSS_<LABEL>/, timestamped by local
    run-start time. `assay_labels` is that run's assay `folder_label`(s) — see
    config.yaml's assays.*.folder_label / pipeline.config.resolve_assay — a single
    string for a run that covers one assay (the normal case: every step1_extract_
    nuclei.py invocation is scoped to one --assay), or a list for a run that
    genuinely covers more than one (render_combined.py's combined-viewer run,
    which discovers however many assays currently have completed data); multiple
    labels are sorted then joined with "_", e.g. "IF-MED1_IF-RNAPOLII_PLA" — "+"
    was used originally but is awkward on Windows/URLs, so "_" replaced it;
    sorted here regardless of the order the caller passed them in,
    so the run folder name is deterministic no matter how assay_labels was built. Never
    reuses/overwrites a prior run — every assay's runs land directly under
    results_root as siblings (no per-assay subfolder at this level); which assay
    a given single-assay run belongs to is also recoverable from its own
    step1_nuclei/sample_manifest.csv, independent of the folder name.
    """
    results_root = Path(results_root)
    labels = [assay_labels] if isinstance(assay_labels, str) else list(assay_labels)
    if not labels:
        raise ValueError("new_run_dir requires at least one assay_labels entry")
    timestamp = datetime.now().strftime("%y%m%d_%H%M%S")
    run_dir = results_root / f"{timestamp}_{'_'.join(sorted(labels))}"
    run_dir.mkdir(parents=True, exist_ok=False)
    return run_dir


def _to_plain(obj: Any) -> Any:
    """Recursively convert Path objects (and other non-YAML-native types) to str."""
    if isinstance(obj, dict):
        return {k: _to_plain(v) for k, v in obj.items() if not str(k).startswith("_")}
    if isinstance(obj, list):
        return [_to_plain(v) for v in obj]
    if isinstance(obj, Path):
        return str(obj)
    return obj


def start_run_log(run_dir: Path, config: dict[str, Any], seed: int) -> Path:
    """Write config_used.yaml and open run_log.txt with seed + versions.

    Returns the path to run_log.txt; subsequent steps append to it with append_log_line.
    """
    run_dir = Path(run_dir)

    config_used_path = run_dir / "config_used.yaml"
    with open(config_used_path, "w", encoding="utf-8") as f:
        yaml.safe_dump(_to_plain(copy.deepcopy(config)), f, sort_keys=False)

    log_path = run_dir / "run_log.txt"
    lines = [
        f"run started: {datetime.now().isoformat()}",
        f"seed: {seed}",
        "library versions:",
    ]
    for pkg, ver in library_versions().items():
        lines.append(f"  {pkg}: {ver}")
    log_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    return log_path


def append_log_line(log_path: Path, line: str) -> None:
    """Append one timestamped line to run_log.txt (and echo it to stdout)."""
    stamped = f"[{datetime.now().isoformat(timespec='seconds')}] {line}"
    print(stamped)
    with open(log_path, "a", encoding="utf-8") as f:
        f.write(stamped + "\n")


@contextmanager
def timed_step(log_path: Path, step_name: str) -> Iterator[None]:
    """Context manager that logs the wall-clock duration of a pipeline step."""
    append_log_line(log_path, f"START {step_name}")
    t0 = time.perf_counter()
    try:
        yield
    finally:
        elapsed = time.perf_counter() - t0
        append_log_line(log_path, f"END {step_name} ({elapsed:.2f}s)")
