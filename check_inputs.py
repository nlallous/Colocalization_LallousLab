#!/usr/bin/env python3
"""Input-inventory check — run this before step1_extract_nuclei.py on any assay,
especially the first time after exporting a new dataset into DATA/.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

For each assay (default: every assay in config.yaml's `assays` block; pass --assay
to check just one), walks DATA/<assay>/rep<N>/ (pipeline/dataset.py — the exact
same discovery every step script uses) and reports:
  - raw file counts per sub-folder (TIFF RAW / GREEN FOCI QUANT / RED FOCI QUANT /
    REF GOOD NUC), per replicate
  - every stem present in ANY of the four sub-folders, with a status: ok (all four
    present), missing_ref_nuc (blocks nucleus extraction for that image entirely),
    missing_green / missing_red / missing_both_foci (Step 1 still runs; Step 2
    skips that image, same as it always has for a missing export), no_treatment_
    parsed (filename_pattern didn't match — check the naming convention), or
    orphan_no_tiff (an overlay exists with no matching raw TIFF at all — almost
    always a filename typo, not a real "missing channel")
  - any `_PUT_FILES_HERE.txt` placeholder still present alongside real files (a
    reminder to delete it, per the DATA/ scaffold's own instructions)

Writes DATA/<assay>/inventory_report.csv (one row per discovered stem) and prints
a human-readable summary to stdout. Read-only — never touches DATA/ itself beyond
listing it, and never writes into results/.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from pipeline import config as config_mod
from pipeline import dataset

HERE = Path(__file__).resolve().parent


def classify_sample(sample: "dataset.DiscoveredSample") -> str:
    if sample.treatment is None:
        return "no_treatment_parsed"
    if sample.tiff_path is None:
        return "orphan_no_tiff"
    if sample.ref_nuc_path is None:
        return "missing_ref_nuc"
    missing_green = sample.green_path is None
    missing_red = sample.red_path is None
    if missing_green and missing_red:
        return "missing_both_foci"
    if missing_green:
        return "missing_green"
    if missing_red:
        return "missing_red"
    return "ok"


def _count_real_files(folder: Path) -> tuple[int, bool]:
    """(count of real files, whether the placeholder note is still present)."""
    if not folder.exists():
        return 0, False
    placeholder_present = (folder / "_PUT_FILES_HERE.txt").exists()
    n = sum(
        1
        for p in folder.iterdir()
        if p.is_file() and not dataset.is_junk_file(p.name) and p.name != "_PUT_FILES_HERE.txt"
    )
    return n, placeholder_present


def check_assay(config: dict, assay_name: str) -> pd.DataFrame:
    assay_cfg = config_mod.resolve_assay(config, assay_name)
    data_root = config["paths"]["data_root"]
    assay_dir = data_root / assay_name

    print(f"\n=== {assay_name} (red channel = {assay_cfg['red_label']}) ===")
    if not assay_dir.exists():
        print(f"  DATA/{assay_name}/ does not exist yet — nothing to check.")
        return pd.DataFrame()

    rep_dirs = dataset.discover_replicate_dirs(assay_dir)
    if not rep_dirs:
        print(f"  No rep<N> folders found under DATA/{assay_name}/.")
        return pd.DataFrame()

    rows = []
    for replicate, rep_dir in rep_dirs:
        print(f"  rep{replicate}:")
        folder_counts = {}
        for key, folder_name in dataset.FOLDER_NAMES.items():
            n, placeholder = _count_real_files(rep_dir / folder_name)
            folder_counts[key] = n
            note = (
                "  (placeholder note still present — delete it once real files are in)"
                if placeholder and n > 0
                else ""
            )
            print(f"    {folder_name}: {n} file(s){note}")

        samples = dataset.discover_samples_in_replicate(
            rep_dir,
            assay_name,
            replicate,
            assay_cfg["filename_pattern"],
            assay_cfg["overlay_suffixes"],
            log_fn=print,
        )
        for sample in samples:
            status = classify_sample(sample)
            rows.append(
                {
                    "assay": assay_name,
                    "replicate": replicate,
                    "stem": sample.stem,
                    "sample_id": sample.sample_id,
                    "treatment": sample.treatment,
                    "image_num": sample.image_num,
                    "has_tiff": sample.tiff_path is not None,
                    "has_green": sample.green_path is not None,
                    "has_red": sample.red_path is not None,
                    "has_ref_nuc": sample.ref_nuc_path is not None,
                    "status": status,
                }
            )

        n_ok = sum(1 for s in samples if classify_sample(s) == "ok")
        print(f"    -> {len(samples)} stem(s) discovered, {n_ok} fully matched (all 4 files present)")

    df = pd.DataFrame(rows)
    problems = df[df["status"] != "ok"] if len(df) else df
    if len(problems):
        print(f"  {len(problems)} stem(s) with an issue:")
        for status, group in problems.groupby("status"):
            print(f"    {status}: {len(group)} — e.g. {', '.join(group['stem'].head(3))}")
    elif len(df):
        print("  All discovered stems fully matched across all four folders.")

    out_csv = assay_dir / "inventory_report.csv"
    df.to_csv(out_csv, index=False, encoding="utf-8")
    print(f"  wrote {out_csv}")
    return df


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument(
        "--assay", default=None, help="Check just this assay. Omit to check every assay in config.yaml."
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    assay_names = [args.assay] if args.assay else sorted(config["assays"])

    all_dfs = []
    for assay_name in assay_names:
        all_dfs.append(check_assay(config, assay_name))

    total = sum(len(df) for df in all_dfs)
    total_ok = sum(int((df["status"] == "ok").sum()) for df in all_dfs if len(df))
    print(
        f"\n=== Summary: {total} stem(s) discovered across {len(assay_names)} assay(s), {total_ok} fully matched ==="
    )


if __name__ == "__main__":
    main()
