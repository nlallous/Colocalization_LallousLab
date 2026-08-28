#!/usr/bin/env python3
"""cellSens-foci ingest validation view — for a handful of images, renders our
extracted (colour-segmented, hole-filled) foci within Step 1's selected nucleus
over the raw TIFF, side by side with cellSens's own original overlay PNG, for BOTH
channels.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Lets a human confirm the extraction is faithful (foci match, large hollow
foci are now solid) before trusting step2_ingest_foci.py's output at full-dataset
scale.

Reads an EXISTING run's Step 1 output (does not recompute it) — assay and every
image's paths come from step1_nuclei/sample_manifest.csv, never re-discovered here
— and re-ingests foci fresh from the current foci_params.yaml on every invocation:
edit foci_params.yaml, re-run this script, and the render changes. Renders only the
representative subset (one image per replicate x treatment) by default; pass
--sample-id to render one specific image instead, or --all for the full dataset.

Calls pipeline.cellsens_ingest.ingest_foci_for_nuclei — the EXACT SAME function
step2_ingest_foci.py uses — so this preview can never drift from what a real run
would actually produce.

Also computes, per selected nucleus, the exact same masked-pixel Manders M1/M2 and
Pearson's r that step3_colocalization.py would compute (same
pipeline.colocalization function, raw-TIFF intensity crops read via
io_utils.raw_channel_crop — see that function's docstring for why raw TIFF, never
the overlay, is what gets measured) — so a human can confirm the numbers before
trusting them at full-dataset scale, not just the foci masks visually.

Output: <run_dir>/ingest_validation_preview/<sample_id>_validation.png, plus a
per-nucleus ingest_stats.csv summary (nucleus area, foci counts, holes filled,
M1/M2/Pearson's r) and a foci_params_used.yaml snapshot. Safe to re-run — only ever
touches its own subfolder, never the run's official step2_foci/ output.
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
import yaml
from PIL import Image
from skimage import measure

from pipeline import cellsens_ingest as ci
from pipeline import colocalization
from pipeline import config as config_mod
from pipeline import io_utils, viz

HERE = Path(__file__).resolve().parent


def _draw_our_panel(
    ax,
    channel: np.ndarray,
    tint: str,
    nucleus_label_mask: np.ndarray,
    other_rois: list[ci.NucleusROI],
    foci_full: np.ndarray,
    foci_color: str,
) -> None:
    """One channel's raw signal, Step 1's selected nucleus outline (yellow — the
    authoritative one, from REF GOOD NUC), this channel's OWN foci-export outline
    for comparison (gray — the Step 1 cross-check target, may differ slightly
    since it's drawn independently), and every extracted (hole-filled) focus
    contoured.
    """
    display = viz.normalize_for_display(channel)
    rgb = np.zeros((*display.shape, 3), dtype=float)
    rgb[..., {"green": 1, "red": 0}[tint]] = display

    ax.imshow(rgb)
    for contour in measure.find_contours(foci_full.astype(float), level=0.5):
        ax.plot(contour[:, 1], contour[:, 0], color=foci_color, linewidth=0.7)
    for roi in other_rois:
        for contour in measure.find_contours(roi.mask.astype(float), level=0.5):
            ax.plot(contour[:, 1], contour[:, 0], color="0.6", linewidth=1.0)
    for contour in measure.find_contours((nucleus_label_mask > 0).astype(float), level=0.5):
        ax.plot(contour[:, 1], contour[:, 0], color="yellow", linewidth=1.4)
    ax.axis("off")


def render_validation_image(
    gfp: np.ndarray,
    partner: np.ndarray,
    nucleus_label_mask: np.ndarray,
    result: "ci.SampleIngestResult",
    sample_id: str,
    green_overlay_path: Path | None,
    red_overlay_path: Path | None,
    partner_label: str,
    nucleus_metric_lines: list[str],
    out_path: Path,
) -> None:
    fig, axes = plt.subplots(2, 2, figsize=(16, 16))

    if green_overlay_path is not None and green_overlay_path.exists():
        axes[0, 0].imshow(np.array(Image.open(green_overlay_path).convert("RGB")))
    axes[0, 0].axis("off")
    axes[0, 0].set_title("cellSens GFP export — red ROI, purple foci", fontsize=10)

    if red_overlay_path is not None and red_overlay_path.exists():
        axes[1, 0].imshow(np.array(Image.open(red_overlay_path).convert("RGB")))
    axes[1, 0].axis("off")
    axes[1, 0].set_title(f"cellSens {partner_label} export — red ROI, cyan foci", fontsize=10)

    _draw_our_panel(
        axes[0, 1], gfp, "green", nucleus_label_mask, result.gfp_rois, result.gfp_foci_full, viz.FOCI_GFP_COLOR
    )
    axes[0, 1].set_title(
        f"ours: GFP — {result.gfp_stats.n_foci_kept} foci ({result.gfp_stats.n_foci_holes_filled} hole-filled, "
        f"+{result.gfp_stats.area_added_by_holefill_px}px)",
        fontsize=10,
    )
    _draw_our_panel(
        axes[1, 1], partner, "red", nucleus_label_mask, result.partner_rois, result.partner_foci_full, viz.FOCI_PARTNER_COLOR
    )
    axes[1, 1].set_title(
        f"ours: {partner_label} — {result.partner_stats.n_foci_kept} foci ({result.partner_stats.n_foci_holes_filled} hole-filled, "
        f"+{result.partner_stats.area_added_by_holefill_px}px)",
        fontsize=10,
    )

    metrics_line = "  |  ".join(nucleus_metric_lines)
    fig.suptitle(
        f"{sample_id} — {result.n_nuclei} nucleus/nuclei selected "
        "(yellow = selected nucleus (REF GOOD NUC), gray = this channel's own foci-export outline for comparison)\n"
        f"masked-pixel Manders/Pearson, from raw TIFF: {metrics_line}",
        fontsize=12,
    )
    fig.tight_layout()
    fig.savefig(out_path, dpi=130)
    plt.close(fig)


def _representative_subset_from_manifest(manifest_df: pd.DataFrame, seed: int) -> list[str]:
    """One sample_id per (replicate, treatment) group present in the manifest,
    deterministically — mirrors pipeline.dataset.representative_subset's logic,
    operating on an already-written Step 1 manifest instead of re-discovering
    DATA/ from scratch.
    """
    rng = np.random.default_rng(seed)
    chosen = []
    for _, group in manifest_df.groupby(["replicate", "treatment"], sort=True):
        numbered = group[group["image_num"].notna()]
        pool = numbered if len(numbered) else group
        pool_sorted = pool.sort_values("sample_id").reset_index(drop=True)
        idx = int(rng.integers(0, len(pool_sorted)))
        chosen.append(pool_sorted.iloc[idx]["sample_id"])
    return sorted(chosen)


def run_validation(config: dict, run_dir: Path, sample_ids: list[str] | None) -> Path:
    manifest_path = run_dir / "step1_nuclei" / "sample_manifest.csv"
    if not manifest_path.exists():
        raise FileNotFoundError(
            f"Step 1 output not found at {manifest_path} — run step1_extract_nuclei.py first."
        )
    manifest_df = pd.read_csv(
        manifest_path,
        dtype={"green_path": str, "red_path": str},
        keep_default_na=False,
        encoding="utf-8",
    )
    if len(manifest_df) == 0:
        raise ValueError(f"{manifest_path} has zero rows — nothing to validate.")
    assay_name = manifest_df["assay"].iloc[0]
    assay_cfg = config_mod.resolve_assay(config, assay_name)

    gfp_params = config["foci_detection"]["gfp"]
    partner_params = config["foci_detection"]["partner"]

    out_dir = run_dir / "ingest_validation_preview"
    out_dir.mkdir(parents=True, exist_ok=True)
    with open(out_dir / "foci_params_used.yaml", "w", encoding="utf-8") as f:
        yaml.safe_dump({"gfp": gfp_params, "partner": partner_params}, f, sort_keys=False)

    if sample_ids is None:
        sample_ids = _representative_subset_from_manifest(
            manifest_df, config["representative_subset"]["seed"]
        )

    manifest_by_id = {row["sample_id"]: row for _, row in manifest_df.iterrows()}
    step1_masks_dir = run_dir / "step1_nuclei" / "masks"

    gfp_idx = config_mod.channel_index(config, "gfp")
    partner_idx = config_mod.channel_index(config, "partner")

    stats_rows = []
    for sample_id in sample_ids:
        mrow = manifest_by_id.get(sample_id)
        if mrow is None:
            print(f"WARNING: {sample_id} not found in {manifest_path}, skipping")
            continue
        green_path = Path(mrow["green_path"]) if mrow["green_path"] else None
        red_path = Path(mrow["red_path"]) if mrow["red_path"] else None
        if green_path is None or red_path is None:
            missing = "green" if green_path is None else "red"
            print(f"{sample_id}: SKIPPED — no {missing} cellSens overlay export for this image")
            continue

        mask_path = step1_masks_dir / f"{sample_id}_selected.tif"
        if not mask_path.exists():
            print(f"WARNING: {mask_path} not found (no selected nuclei for this image), skipping {sample_id}")
            continue
        nucleus_label_mask = tifffile.imread(mask_path)
        regions_by_id = {r.label: r for r in measure.regionprops(nucleus_label_mask)}

        loaded = io_utils.load_tiff(Path(mrow["tiff_path"]), config, assay_name, int(mrow["replicate"]))
        expected_hw = loaded.array.shape[1:]  # this image's own field size
        gfp, partner = loaded.array[gfp_idx], loaded.array[partner_idx]

        log_lines: list[str] = []
        try:
            result = ci.ingest_foci_for_nuclei(
                green_path,
                red_path,
                nucleus_label_mask,
                gfp_params,
                partner_params,
                loaded.pixel_size_um,
                expected_hw,
                sample_id,
                log_lines.append,
                assay_cfg["red_label"],
            )
        except ci.OverlayAlignmentError as exc:
            print(f"{sample_id}: SKIPPED — overlay/raw-TIFF alignment check failed — {exc}")
            continue
        for line in log_lines:
            print(f"  {line}")

        # Per-nucleus masked-pixel Manders/Pearson, computed from RAW TIFF intensity
        # crops (io_utils.raw_channel_crop) against the same foci masks step2/step3
        # would use — this is the validation readout confirming the real
        # measurement, not just the extracted masks, is correct before scaling up.
        nucleus_metric_lines = []
        for nucleus_id, region in sorted(regions_by_id.items()):
            gfp_foci_crop, partner_foci_crop = result.nucleus_crops[nucleus_id]
            gfp_intensity_crop = io_utils.raw_channel_crop(loaded, gfp_idx, region.bbox)
            partner_intensity_crop = io_utils.raw_channel_crop(loaded, partner_idx, region.bbox)
            masked_result = colocalization.masked_pixel_manders_pearson(
                gfp_foci_crop, partner_foci_crop, gfp_intensity_crop, partner_intensity_crop
            )
            nucleus_area_um2 = float(region.area * loaded.pixel_size_um**2)
            n_gfp_foci = int(gfp_foci_crop.max())
            n_partner_foci = int(partner_foci_crop.max())

            nucleus_metric_lines.append(
                f"n{nucleus_id}: area={nucleus_area_um2:.1f}µm² gfp={n_gfp_foci} {assay_cfg['red_label']}={n_partner_foci} "
                f"M1={masked_result.M1:.2f} M2={masked_result.M2:.2f} r={masked_result.pearson_r:.2f}"
            )

            stats_rows.append(
                {
                    "sample_id": sample_id,
                    "nucleus_id": nucleus_id,
                    "nucleus_area_um2": nucleus_area_um2,
                    "n_gfp_foci": n_gfp_foci,
                    "n_partner_foci": n_partner_foci,
                    "red_channel_label": assay_cfg["red_label"],
                    "gfp_rois_found_in_export": result.gfp_stats.n_nucleus_rois,
                    "gfp_holes_filled_image_total": result.gfp_stats.n_foci_holes_filled,
                    "gfp_area_added_px_image_total": result.gfp_stats.area_added_by_holefill_px,
                    "partner_rois_found_in_export": result.partner_stats.n_nucleus_rois,
                    "partner_holes_filled_image_total": result.partner_stats.n_foci_holes_filled,
                    "partner_area_added_px_image_total": result.partner_stats.area_added_by_holefill_px,
                    "M1": masked_result.M1,
                    "M2": masked_result.M2,
                    "pearson_r": masked_result.pearson_r,
                    "n_mask_union_px": masked_result.n_mask_union_px,
                }
            )

        out_path = out_dir / f"{sample_id}_validation.png"
        render_validation_image(
            gfp,
            partner,
            nucleus_label_mask,
            result,
            sample_id,
            green_path,
            red_path,
            assay_cfg["red_label"],
            nucleus_metric_lines,
            out_path,
        )
        print(
            f"{sample_id}: {result.n_nuclei} selected nuclei, "
            f"gfp {result.gfp_stats.n_foci_kept} foci / {assay_cfg['red_label']} {result.partner_stats.n_foci_kept} foci -> {out_path.name}"
        )

    stats_df = pd.DataFrame(stats_rows)
    stats_csv = out_dir / "ingest_stats.csv"
    stats_df.to_csv(stats_csv, index=False, encoding="utf-8")
    print(f"\nwrote {stats_csv} ({len(stats_df)} images)")
    print(f"validation renders: {out_dir}")
    return out_dir


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument("--run-dir", required=True)
    parser.add_argument(
        "--sample-id", action="append", default=None, help="Render only this sample_id (repeatable)."
    )
    parser.add_argument(
        "--all",
        action="store_true",
        help="Render every selected-nuclei image instead of the representative subset.",
    )
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    run_dir = Path(args.run_dir)

    if args.sample_id:
        sample_ids = args.sample_id
    elif args.all:
        counts_df = pd.read_csv(run_dir / "step1_nuclei" / "nucleus_counts_summary.csv", encoding="utf-8")
        sample_ids = sorted(counts_df["sample_id"].unique())
    else:
        sample_ids = None  # representative subset, resolved inside run_validation

    run_validation(config, run_dir, sample_ids)


if __name__ == "__main__":
    main()
