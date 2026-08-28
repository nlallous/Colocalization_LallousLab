#!/usr/bin/env python3
"""Step 1 — selected nuclei, for one assay (--assay MED1_IF | RNAPOLII_IF | PLA).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

This pipeline does not segment or QC nuclei itself. The nuclei to analyze are the
ones selected by drawing a red outline in cellSens — that selection IS the QC,
already made by a human; there is no algorithmic nucleus detection, no auto-QC
gate, and no nucleus-matching step downstream.

Three assays are supported (MED1_IF, RNAPOLII_IF, PLA), each with its own
red-channel partner. Every image is discovered by walking
paths.data_root/<assay>/rep<N>/ (pipeline/dataset.py) — assay and replicate come
from that folder structure, not the filename. See README.md ("Multi-assay data
layout").

Canonical nucleus-outline source: DATA/<assay>/rep<N>/REF GOOD NUC/ (one PNG per
image, a DAPI+merge background) — cleaner for outline extraction than either
foci-quant export's own single-channel background (see pipeline/cellsens_ingest.py's
module docstring). Each selected nucleus is recovered by colour-segmenting the red
outline, then closing -> filling -> keeping only nucleus-sized filled regions.

Cross-check (informational only, never blocks anything): Step 1 also extracts the
same image's nucleus outline from both foci-quant exports (their own independently-
drawn red ROI, when present) and logs a disagreement if it doesn't reasonably
overlap a REF GOOD NUC nucleus. REF GOOD NUC's own outline is always what gets
analyzed.

Writes:
  - step1_nuclei/masks/{sample_id}_selected.tif — int32 label mask, one id per
    selected nucleus (background 0), the SAME label-mask shape/convention every
    other step in this pipeline expects
  - step1_nuclei/overlays/{sample_id}_selected.png — whole-field DAPI/GFP/partner
    merge with every selected nucleus outlined and numbered
  - step1_nuclei/nucleus_counts_summary.csv — sample_id, replicate, treatment,
    image_num, n_nuclei
  - step1_nuclei/sample_manifest.csv — sample_id, assay, replicate, treatment,
    image_num, tiff_path, green_path, red_path, ref_nuc_path: the discovery record
    every later step (2, 3, validate_cellsens_ingest.py, render.py) reads instead
    of re-walking DATA/ itself, so discovery only ever happens once per run.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib
import numpy as np
import pandas as pd
import tifffile

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from pipeline import cellsens_ingest as ci
from pipeline import config as config_mod
from pipeline import dataset
from pipeline import io_utils, logging_utils, viz

HERE = Path(__file__).resolve().parent


def build_selected_overlay(
    dapi: np.ndarray,
    gfp: np.ndarray,
    partner: np.ndarray,
    label_mask: np.ndarray,
    sample_id: str,
    out_path: Path,
) -> None:
    """Whole-field DAPI(B)/GFP(G)/partner(R) merge with every selected nucleus
    outlined and numbered in yellow.
    """
    merged = np.stack(
        [
            viz.normalize_for_display(partner),
            viz.normalize_for_display(gfp),
            viz.normalize_for_display(dapi),
        ],
        axis=-1,
    )
    fig, ax = plt.subplots(figsize=(9, 9))
    ax.imshow(merged)
    viz.draw_label_contours(ax, label_mask, color="yellow", linewidth=1.2)
    viz.annotate_label_ids(ax, label_mask, color="yellow", fontsize=8)
    n = int(label_mask.max())
    ax.set_title(f"{sample_id}\n{n} selected nucleus/nuclei")
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def cross_check_against_foci_export(
    ref_rois: list,
    other_rois: list,
    min_overlap: float,
    sample_id: str,
    channel_name: str,
    log_fn,
) -> None:
    """For each REF GOOD NUC nucleus, is there a reasonably-overlapping outline in
    this channel's OWN foci-quant export? Logged only — never changes which nucleus
    gets analyzed (REF GOOD NUC always wins, per instruction).
    """
    for i, ref in enumerate(ref_rois, start=1):
        best = max((ci.roi_overlap_fraction(ref, o) for o in other_rois), default=0.0)
        if best < min_overlap:
            log_fn(
                f"{sample_id}: REF GOOD NUC nucleus {i} has no well-overlapping outline in the "
                f"{channel_name} foci export (best overlap={best:.2f} < {min_overlap}) — "
                "trusting REF GOOD NUC anyway"
            )


def run_step1(config: dict, assay_name: str, run_dir: Path, log_path: Path) -> Path:
    step_dir = run_dir / "step1_nuclei"
    (step_dir / "masks").mkdir(parents=True, exist_ok=True)
    (step_dir / "overlays").mkdir(parents=True, exist_ok=True)

    assay_cfg = config_mod.resolve_assay(config, assay_name)
    nucleus_roi_params = config["nucleus_roi"]
    gfp_params = config["foci_detection"]["gfp"]
    partner_params = config["foci_detection"]["partner"]

    with logging_utils.timed_step(log_path, "step1_extract_nuclei"):
        log_fn = lambda msg: logging_utils.append_log_line(log_path, msg)  # noqa: E731
        log_fn(f"assay={assay_name} red_label={assay_cfg['red_label']}")
        log_fn(f"nucleus_roi params: {nucleus_roi_params}")

        samples = dataset.discover_assay(
            config["paths"]["data_root"],
            assay_name,
            assay_cfg["filename_pattern"],
            assay_cfg["overlay_suffixes"],
            log_fn=log_fn,
        )
        log_fn(f"discovered {len(samples)} stem(s) across DATA/{assay_name}/rep*/")

        dapi_idx = config_mod.channel_index(config, "dapi")
        gfp_idx = config_mod.channel_index(config, "gfp")
        partner_idx = config_mod.channel_index(config, "partner")

        rows = []
        manifest_rows = []
        n_no_treatment = 0
        n_missing_tiff = 0
        n_missing_ref = 0
        n_misaligned_ref = 0
        n_empty_ref = 0
        n_bad_tiff_shape = 0
        for sample in samples:
            if sample.treatment is None:
                log_fn(
                    f"{sample.stem}: SKIPPED — filename_pattern didn't match (no treatment parsed)"
                )
                n_no_treatment += 1
                continue
            sample_id = sample.sample_id
            if sample.tiff_path is None:
                log_fn(
                    f"{sample_id}: SKIPPED — no raw TIFF for stem {sample.stem!r} (found in another folder only)"
                )
                n_missing_tiff += 1
                continue
            if sample.ref_nuc_path is None:
                log_fn(f"{sample_id}: SKIPPED — no REF GOOD NUC overlay for this image")
                n_missing_ref += 1
                continue

            try:
                loaded = io_utils.load_tiff(
                    sample.tiff_path, config, assay_name, sample.replicate
                )
            except ValueError as exc:
                # A genuinely malformed/anomalous raw TIFF (wrong field size, wrong
                # dtype) for THIS image only — log and skip it, the same as every
                # other per-image validity issue here, rather than aborting the
                # whole assay over one bad file.
                log_fn(
                    f"ERROR: {sample_id}: SKIPPED — raw TIFF failed validation — {exc}"
                )
                n_bad_tiff_shape += 1
                continue
            expected_hw = loaded.array.shape[1:]  # this image's own field size
            try:
                rgb = ci.load_overlay_rgb(sample.ref_nuc_path, expected_hw)
            except ci.OverlayAlignmentError as exc:
                log_fn(f"ERROR: {sample_id}: SKIPPED — {exc}")
                n_misaligned_ref += 1
                continue

            rois = ci.extract_nucleus_rois(
                rgb, nucleus_roi_params, loaded.pixel_size_um
            )
            if not rois:
                log_fn(
                    f"{sample_id}: WARNING — REF GOOD NUC overlay present but no nucleus-sized ROI extracted, skipping"
                )
                n_empty_ref += 1
                continue
            label_mask = ci.rois_to_label_mask(rois, expected_hw)

            for other_path, channel_name, channel_params in (
                (sample.green_path, "gfp", gfp_params),
                (sample.red_path, assay_cfg["red_label"], partner_params),
            ):
                if other_path is None:
                    continue  # a missing foci export is Step 2's concern, not logged twice here
                try:
                    other_rgb = ci.load_overlay_rgb(other_path, expected_hw)
                except ci.OverlayAlignmentError as exc:
                    log_fn(
                        f"ERROR: {sample_id}: {channel_name} cross-check overlay skipped — {exc}"
                    )
                    continue
                other_rois = ci.extract_nucleus_rois(
                    other_rgb, channel_params, loaded.pixel_size_um
                )
                cross_check_against_foci_export(
                    rois,
                    other_rois,
                    nucleus_roi_params["cross_check_min_overlap"],
                    sample_id,
                    channel_name,
                    log_fn,
                )

            tifffile.imwrite(
                step_dir / "masks" / f"{sample_id}_selected.tif", label_mask
            )
            build_selected_overlay(
                loaded.array[dapi_idx],
                loaded.array[gfp_idx],
                loaded.array[partner_idx],
                label_mask,
                sample_id,
                step_dir / "overlays" / f"{sample_id}_selected.png",
            )

            rows.append(
                {
                    "sample_id": sample_id,
                    "replicate": sample.replicate,
                    "treatment": sample.treatment,
                    "image_num": sample.image_num,
                    "n_nuclei": len(rois),
                }
            )
            manifest_rows.append(
                {
                    "sample_id": sample_id,
                    "assay": assay_name,
                    "replicate": sample.replicate,
                    "treatment": sample.treatment,
                    "image_num": sample.image_num,
                    "tiff_path": str(sample.tiff_path),
                    "green_path": str(sample.green_path) if sample.green_path else "",
                    "red_path": str(sample.red_path) if sample.red_path else "",
                    "ref_nuc_path": str(sample.ref_nuc_path),
                }
            )
            log_fn(f"{sample_id}: {len(rois)} selected nucleus/nuclei")

        df = pd.DataFrame(rows)
        csv_path = step_dir / "nucleus_counts_summary.csv"
        df.to_csv(csv_path, index=False, encoding="utf-8")

        manifest_df = pd.DataFrame(manifest_rows)
        manifest_path = step_dir / "sample_manifest.csv"
        manifest_df.to_csv(manifest_path, index=False, encoding="utf-8")

        total_nuclei = int(df["n_nuclei"].sum()) if len(df) else 0
        log_fn(
            f"wrote {csv_path} ({len(df)} images, {total_nuclei} total selected nuclei); "
            f"wrote {manifest_path}; "
            f"{n_no_treatment} stem(s) skipped for unparseable filename; "
            f"{n_missing_tiff} stem(s) skipped for missing raw TIFF; "
            f"{n_bad_tiff_shape} image(s) skipped for a malformed/anomalous raw TIFF (wrong field size or dtype); "
            f"{n_missing_ref} image(s) skipped for missing REF GOOD NUC overlay; "
            f"{n_misaligned_ref} image(s) skipped for a misaligned (wrong-size) REF GOOD NUC overlay; "
            f"{n_empty_ref} image(s) skipped for no extractable ROI"
        )

    return step_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument(
        "--assay",
        required=True,
        help="Assay folder name under paths.data_root, e.g. MED1_IF",
    )
    parser.add_argument(
        "--run-dir",
        default=None,
        help="Attach to an existing run dir. Omit to start a new run.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    assay_cfg = config_mod.resolve_assay(
        config, args.assay
    )  # fail fast on an unknown --assay
    seed = int(config["seed"])
    logging_utils.set_global_seed(seed)

    if args.run_dir:
        run_dir = Path(args.run_dir)
        log_path = run_dir / "run_log.txt"
        if not log_path.exists():
            log_path = logging_utils.start_run_log(run_dir, config, seed)
    else:
        run_dir = logging_utils.new_run_dir(
            config["paths"]["results_root"], assay_cfg["folder_label"]
        )
        log_path = logging_utils.start_run_log(run_dir, config, seed)

    step_dir = run_step1(config, args.assay, run_dir, log_path)
    print(f"\nStep 1 output: {step_dir}")
    print(f"Summary table: {step_dir / 'nucleus_counts_summary.csv'}")
    print(f"\nrun_dir={run_dir}")


if __name__ == "__main__":
    main()
