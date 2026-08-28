#!/usr/bin/env python3
"""Step 3 — colocalization between Step 2's foci (cellSens-ingested, our own
detected, or both — see config.yaml's foci_source), within Step 1's selected
nuclei.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

MOC-only by default (config.yaml's run.full: false, or run.py's own default):
object-based overlap is skipped outright, and only MOC (plus n_mask_union_px)
is written from the masked-pixel result, never M1/M2/pearson_r. `--run-full`
(normally passed by run.py) restores every column exactly as before this flag
existed. The underlying formulas never change with the flag, only which
columns land in colocalization_per_nucleus.csv — see README.md.

For every nucleus Step 2 produced foci for, computes (per config toggles)
object-based overlap and masked-pixel Manders/Pearson between that nucleus's
GFP and red-channel-partner (MED1/RNAPOLII/PLA) foci — see
pipeline/colocalization.py for the exact, documented formulas. Runs once per
foci-source combination (pipeline/foci_source.resolve_variants) Step 2 actually
produced, each writing to its own step3_coloc[_<label>]/ — with both channels
at the default "cellsens" there's exactly one combination and the paths are
identical to before this feature existed. Saves, per combination:
  - a per-nucleus overlay (overlays/): foci outlined, green/red if
    object-colocalized, gray if not
  - colocalization_per_nucleus.csv: every metric plus nucleus_area_um2 and
    red_channel_label, traceable to sample_id/nucleus_id/replicate/treatment

Every nucleus in Step 1's own selected-nucleus mask with both foci mask files
present in that combination's step2_foci[_<label>]/ is processed — there's no
separate QC/matching gate to consult here. Reads step1_nuclei/sample_manifest.csv
for each image's raw TIFF path (no re-discovery of DATA/ here). The
colocalization math itself is completely unaware of which source(s) produced
the foci masks it's given — same formulas regardless.
"""

from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import tifffile
from skimage import measure

from pipeline import colocalization, config as config_mod
from pipeline import foci_source, io_utils, logging_utils, viz

HERE = Path(__file__).resolve().parent


def build_coloc_overlay(
    dapi_crop: np.ndarray,
    gfp_crop: np.ndarray,
    partner_crop: np.ndarray,
    gfp_foci: np.ndarray,
    partner_foci: np.ndarray,
    overlap_result: colocalization.ObjectOverlapResult,
    overlap_fraction_threshold: float,
    sample_id: str,
    nucleus_id: int,
    partner_label: str,
    out_path: Path,
) -> None:
    """Merged crop; GFP/partner foci outlined bright if object-colocalized, dim if not."""
    merged = np.stack(
        [
            viz.normalize_for_display(partner_crop),
            viz.normalize_for_display(gfp_crop),
            viz.normalize_for_display(dapi_crop),
        ],
        axis=-1,
    )
    partner_mask_union = partner_foci > 0
    gfp_mask_union = gfp_foci > 0

    fig, ax = plt.subplots(figsize=(6, 6))
    ax.imshow(merged)
    for region in measure.regionprops(gfp_foci):
        shared = int(((gfp_foci == region.label) & partner_mask_union).sum())
        is_coloc = region.area > 0 and (shared / region.area) >= overlap_fraction_threshold
        color = viz.FOCI_GFP_COLOR if is_coloc else "0.5"
        for contour in measure.find_contours((gfp_foci == region.label).astype(float), 0.5):
            ax.plot(contour[:, 1], contour[:, 0], color=color, linewidth=0.9)
    for region in measure.regionprops(partner_foci):
        shared = int(((partner_foci == region.label) & gfp_mask_union).sum())
        is_coloc = region.area > 0 and (shared / region.area) >= overlap_fraction_threshold
        color = viz.FOCI_PARTNER_COLOR if is_coloc else "0.5"
        for contour in measure.find_contours((partner_foci == region.label).astype(float), 0.5):
            ax.plot(contour[:, 1], contour[:, 0], color=color, linewidth=0.9)

    ax.set_title(
        f"{sample_id} nucleus #{nucleus_id}\n"
        f"GFP coloc: {overlap_result.n_gfp_overlapping}/{overlap_result.n_gfp_foci}   "
        f"{partner_label} coloc: {overlap_result.n_partner_overlapping}/{overlap_result.n_partner_foci}"
    )
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def run_step3(config: dict, run_dir: Path, log_path: Path, run_full: bool) -> list[Path]:
    step1_masks_dir = run_dir / "step1_nuclei" / "masks"
    manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"

    manifest_df = pd.read_csv(manifest_path, encoding="utf-8")
    sample_to_tiff = {row["sample_id"]: Path(row["tiff_path"]) for _, row in manifest_df.iterrows()}
    sample_to_replicate = {row["sample_id"]: int(row["replicate"]) for _, row in manifest_df.iterrows()}
    assay_name = manifest_df["assay"].iloc[0]
    assay_cfg = config_mod.resolve_assay(config, assay_name)

    coloc_cfg = config["colocalization"]
    variants = foci_source.resolve_variants(config["foci_source"])
    step_dirs = []

    with logging_utils.timed_step(log_path, "step3_colocalization"):
        dapi_idx = config_mod.channel_index(config, "dapi")
        gfp_idx = config_mod.channel_index(config, "gfp")
        partner_idx = config_mod.channel_index(config, "partner")

        for v in variants:
            foci_masks_dir = v.step_dir(run_dir, "step2_foci") / "masks"
            if not foci_masks_dir.exists():
                raise FileNotFoundError(
                    f"Step 2 output not found at {foci_masks_dir} — run step2_ingest_foci.py first."
                )
            step_dir = v.step_dir(run_dir, "step3_coloc")
            (step_dir / "overlays").mkdir(parents=True, exist_ok=True)
            step_dirs.append(step_dir)
            label_note = v.label or "default"

            rows = []
            for mask_path in sorted(step1_masks_dir.glob("*_selected.tif")):
                sample_id = mask_path.stem.rsplit("_selected", 1)[0]
                manifest_row = manifest_df[manifest_df["sample_id"] == sample_id].iloc[0]

                label_mask = tifffile.imread(mask_path)
                regions_by_id = {r.label: r for r in measure.regionprops(label_mask)}
                n_processed = 0

                loaded = None  # lazy-loaded only if this image has at least one nucleus with both foci masks
                for nucleus_id, region in regions_by_id.items():
                    gfp_foci_path = foci_masks_dir / f"{sample_id}_n{nucleus_id}_gfp_foci.tif"
                    partner_foci_path = foci_masks_dir / f"{sample_id}_n{nucleus_id}_partner_foci.tif"
                    if not (gfp_foci_path.exists() and partner_foci_path.exists()):
                        continue
                    if loaded is None:
                        loaded = io_utils.load_tiff(
                            sample_to_tiff[sample_id], config, assay_name, sample_to_replicate[sample_id]
                        )

                    gfp_foci = tifffile.imread(gfp_foci_path)
                    partner_foci = tifffile.imread(partner_foci_path)

                    gfp_crop = io_utils.raw_channel_crop(loaded, gfp_idx, region.bbox)
                    partner_crop = io_utils.raw_channel_crop(loaded, partner_idx, region.bbox)
                    dapi_crop = io_utils.raw_channel_crop(loaded, dapi_idx, region.bbox)

                    row = {
                        "sample_id": sample_id,
                        "nucleus_id": nucleus_id,
                        "replicate": int(manifest_row["replicate"]),
                        "treatment": manifest_row["treatment"],
                        "image_num": manifest_row["image_num"],
                        "red_channel_label": assay_cfg["red_label"],
                        "nucleus_area_um2": float(region.area * loaded.pixel_size_um**2),
                    }

                    overlap_result = None
                    if run_full and coloc_cfg["compute_object_based"]:
                        overlap_result = colocalization.object_based_overlap(
                            gfp_foci, partner_foci, coloc_cfg["overlap_fraction_threshold"]
                        )
                        row.update(
                            {
                                "n_gfp_foci": overlap_result.n_gfp_foci,
                                "n_partner_foci": overlap_result.n_partner_foci,
                                "n_gfp_overlapping": overlap_result.n_gfp_overlapping,
                                "n_partner_overlapping": overlap_result.n_partner_overlapping,
                                "fraction_gfp_overlapping": overlap_result.fraction_gfp_overlapping,
                                "fraction_partner_overlapping": overlap_result.fraction_partner_overlapping,
                                "area_overlap_fraction_of_gfp": overlap_result.area_overlap_fraction_of_gfp,
                                "area_overlap_fraction_of_partner": overlap_result.area_overlap_fraction_of_partner,
                            }
                        )

                    if coloc_cfg["compute_masked_pixel"]:
                        # Always called in both modes — MOC needs it. M1/M2/pearson_r
                        # come back on the same MaskedPixelResult at effectively zero
                        # marginal cost (a few numpy sums over the pixel arrays MOC
                        # already needed), but MOC-only mode (run_full=False) only
                        # writes moc/n_mask_union_px to the row, never M1/M2/pearson_r
                        # — the numbers themselves never change with the flag, only
                        # which columns land in colocalization_per_nucleus.csv.
                        masked_result = colocalization.masked_pixel_manders_pearson(
                            gfp_foci, partner_foci, gfp_crop, partner_crop
                        )
                        if run_full:
                            row.update(
                                {
                                    "M1": masked_result.M1,
                                    "M2": masked_result.M2,
                                    "moc": masked_result.moc,
                                    "pearson_r": masked_result.pearson_r,
                                    "n_mask_union_px": masked_result.n_mask_union_px,
                                }
                            )
                        else:
                            row.update(
                                {
                                    "moc": masked_result.moc,
                                    "n_mask_union_px": masked_result.n_mask_union_px,
                                }
                            )

                    rows.append(row)
                    n_processed += 1

                    if overlap_result is not None:
                        build_coloc_overlay(
                            dapi_crop,
                            gfp_crop,
                            partner_crop,
                            gfp_foci,
                            partner_foci,
                            overlap_result,
                            coloc_cfg["overlap_fraction_threshold"],
                            sample_id,
                            nucleus_id,
                            assay_cfg["red_label"],
                            step_dir / "overlays" / f"{sample_id}_n{nucleus_id}_coloc.png",
                        )

                if n_processed:
                    logging_utils.append_log_line(
                        log_path, f"{sample_id} [{label_note}]: {n_processed} nuclei processed"
                    )

            df = pd.DataFrame(rows)
            csv_path = step_dir / "colocalization_per_nucleus.csv"
            df.to_csv(csv_path, index=False, encoding="utf-8")
            logging_utils.append_log_line(log_path, f"[{label_note}] wrote {csv_path} ({len(df)} nuclei)")

    return step_dirs


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument("--run-dir", required=True)
    parser.add_argument(
        "--run-full",
        action="store_true",
        default=False,
        help="Compute every colocalization metric (object overlap, M1, M2, Pearson's "
        "r, MOC) instead of only MOC. Normally passed by run.py; falls back to "
        "config.yaml's run.full when invoked standalone.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    seed = int(config["seed"])
    logging_utils.set_global_seed(seed)
    run_full = args.run_full or bool(config["run"]["full"])

    run_dir = Path(args.run_dir)
    log_path = run_dir / "run_log.txt"
    if not log_path.exists():
        log_path = logging_utils.start_run_log(run_dir, config, seed)

    step_dirs = run_step3(config, run_dir, log_path, run_full)
    for step_dir in step_dirs:
        print(f"\nStep 3 output: {step_dir}")
        print(f"colocalization_per_nucleus.csv: {step_dir / 'colocalization_per_nucleus.csv'}")
    print(f"\nrun_dir={run_dir}")


if __name__ == "__main__":
    main()
