#!/usr/bin/env python3
"""Step 2 — foci source: cellSens's own ingested foci, our own raw-image
detection, or both, for Step 1's selected nuclei.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Each channel (gfp, partner) independently picks its own foci source via
config.yaml's `foci_source` block:
  - "cellsens" (default, unchanged behaviour): parse cellSens's own exported
    overlay PNG for that channel back into label masks — see
    pipeline/cellsens_ingest.py.
  - "detected": run our own round-puncta detector directly on the raw TIFF,
    restricted to Step 1's selected-nucleus mask — see pipeline/foci_detect.py.
  - "both": produce BOTH of the above for that channel, so every resulting
    (gfp_source, partner_source) combination gets its own separate, labeled
    output — see pipeline/foci_source.py for how the combinations are built.

With both channels at the default "cellsens" there is exactly ONE combination
and this step writes to the exact same paths it always has:
  - step2_foci/masks/{sample_id}_n{nucleus_id}_{gfp,partner}_foci.tif — crop-sized,
    densely labeled (1..N), aligned to Step 1's own nucleus bbox
  - foci_properties.csv — centroid/area/intensity per focus (via
    pipeline.foci.foci_properties, measured against the RAW TIFF, never the
    overlay), plus a red_channel_label column naming this run's actual assay
  - step2_foci/overlays/{sample_id}_n{nucleus_id}_foci.png — visual check
  - foci_params_used.yaml — resolved params snapshot, including which source
    each channel used
A run with more than one combination (either channel set to "both") gets one
such tree per combination, each in its own `step2_foci_<label>/` sibling
folder (see pipeline/foci_source.FociSourceVariant.step_dir) — never sharing
a folder, so two combinations' output can never collide or overwrite.

A channel's own foci computation (cellSens ingest OR detection) depends only
on THAT channel's own source, never the other channel's — so it's computed
once per (sample_id, channel, source) and reused across every combination
that needs it (e.g. gfp stays "cellsens" while partner runs "both": gfp's own
ingest happens once per image, not twice).

Reads step1_nuclei/sample_manifest.csv (written by step1_extract_nuclei.py) for
every image's tiff/green/red path — no re-discovery of DATA/ here, so this step
can never drift from what Step 1 actually found.

There is no nucleus-matching here — every focus (either source) is assigned to
whichever selected nucleus its centroid (cellSens) or its own restricted
detection mask (ours) falls inside. A nucleus with zero foci in a channel is a
real, meaningful zero (both mask files are still written), not a skip.

Missing exports are logged and skipped, never fabricated: an image missing
either its green or red overlay produces zero rows for that image from any
"cellsens" variant, same as it would for any other reason (detected-only
variants are unaffected, since they don't read the overlay at all).
"""

from __future__ import annotations

import argparse
from pathlib import Path
from typing import Any, Callable

import matplotlib
import numpy as np
import yaml

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import tifffile
from skimage import measure

from pipeline import cellsens_ingest as ci
from pipeline import config as config_mod
from pipeline import foci, foci_detect, foci_source, io_utils, logging_utils, viz

HERE = Path(__file__).resolve().parent


def build_foci_overlay(
    dapi_crop: np.ndarray,
    gfp_crop: np.ndarray,
    partner_crop: np.ndarray,
    gfp_foci: np.ndarray,
    partner_foci: np.ndarray,
    sample_id: str,
    nucleus_id: int,
    partner_label: str,
    out_path: Path,
) -> None:
    """Merged DAPI(B)/GFP(G)/partner(R) crop with the ingested GFP foci outlined
    green, partner red.
    """
    merged = np.stack(
        [
            viz.normalize_for_display(partner_crop),
            viz.normalize_for_display(gfp_crop),
            viz.normalize_for_display(dapi_crop),
        ],
        axis=-1,
    )
    fig, ax = plt.subplots(figsize=(6, 6))
    ax.imshow(merged)
    viz.draw_label_contours(ax, gfp_foci, color=viz.FOCI_GFP_COLOR, linewidth=0.9)
    viz.draw_label_contours(ax, partner_foci, color=viz.FOCI_PARTNER_COLOR, linewidth=0.9)
    ax.set_title(
        f"{sample_id} nucleus #{nucleus_id}\nGFP foci: {int(gfp_foci.max())}  {partner_label} foci: {int(partner_foci.max())}"
    )
    ax.axis("off")
    fig.tight_layout()
    fig.savefig(out_path, dpi=150)
    plt.close(fig)


def _channel_foci_crops(
    source: str,
    overlay_path: Path | None,
    color_mask_fn: Callable,
    channel_params: dict[str, Any],
    nucleus_label_mask: np.ndarray,
    regions_by_id: dict[int, Any],
    loaded,
    channel_idx: int,
    pixel_size_um: float,
    expected_hw: tuple[int, int],
    log_fn: Callable[[str], None],
    sample_id: str,
    channel_name: str,
) -> tuple[dict[int, np.ndarray], int]:
    """One channel's own per-nucleus foci crops (nucleus_id -> crop-sized densely
    labeled array), from EITHER source — the one place that dispatches on
    `source` so every caller downstream (assignment, CSV rows, overlays) works
    identically regardless of which algorithm actually found the foci. Returns
    (crops, n_nucleus_rois_or_neg1) — the ROI count is cellSens-only diagnostic
    info (-1 for "detected", which has no separate outline-extraction pass to
    count); only used for the log line, never for any data decision.
    """
    if source == "cellsens":
        rois, foci_full, stats = ci.ingest_channel(
            overlay_path, color_mask_fn, channel_params, pixel_size_um, expected_hw, log_fn, sample_id, channel_name
        )
        assignment = ci.assign_foci_to_label_mask(foci_full, nucleus_label_mask)
        crops = {
            nucleus_id: ci.crop_and_relabel(
                foci_full, [fid for fid, nid in assignment.items() if nid == nucleus_id], region.bbox
            )
            for nucleus_id, region in regions_by_id.items()
        }
        return crops, stats.n_nucleus_rois

    detection_params = channel_params["detection"]
    crops = {}
    for nucleus_id, region in regions_by_id.items():
        y0, x0, y1, x1 = region.bbox
        intensity_crop = io_utils.raw_channel_crop(loaded, channel_idx, region.bbox)
        nucleus_mask_crop = nucleus_label_mask[y0:y1, x0:x1] == nucleus_id
        crops[nucleus_id] = foci_detect.detect_foci_in_nucleus(
            intensity_crop, nucleus_mask_crop, detection_params, pixel_size_um
        )
    return crops, -1


def run_step2(config: dict, run_dir: Path, log_path: Path) -> list[Path]:
    step1_masks_dir = run_dir / "step1_nuclei" / "masks"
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
        raise ValueError(f"{manifest_path} has zero rows — Step 1 found nothing to process for this assay.")
    assay_name = manifest_df["assay"].iloc[0]
    assay_cfg = config_mod.resolve_assay(config, assay_name)

    gfp_params = config["foci_detection"]["gfp"]
    partner_params = config["foci_detection"]["partner"]
    variants = foci_source.resolve_variants(config["foci_source"])

    with logging_utils.timed_step(log_path, "step2_ingest_foci"):
        log_fn = lambda msg: logging_utils.append_log_line(log_path, msg)  # noqa: E731
        log_fn(f"assay={assay_name} red_label={assay_cfg['red_label']}")
        log_fn(f"foci_source: gfp={config['foci_source']['gfp']} partner={config['foci_source']['partner']}")
        log_fn(f"{len(variants)} foci-source combination(s) this run: {[v.label or 'default' for v in variants]}")
        log_fn(f"gfp params: {gfp_params}")
        log_fn(f"partner params: {partner_params}")

        dapi_idx = config_mod.channel_index(config, "dapi")
        gfp_idx = config_mod.channel_index(config, "gfp")
        partner_idx = config_mod.channel_index(config, "partner")

        log_fn(f"n_images_with_selected_nuclei={len(manifest_df)}")

        step_dirs = {}
        all_rows = {v.label: [] for v in variants}
        n_images_skipped_missing_export = 0
        n_images_skipped_misaligned = 0
        n_nuclei_total = {v.label: 0 for v in variants}
        n_nuclei_zero_foci = {v.label: 0 for v in variants}

        for v in variants:
            step_dir = v.step_dir(run_dir, "step2_foci")
            (step_dir / "overlays").mkdir(parents=True, exist_ok=True)
            (step_dir / "masks").mkdir(parents=True, exist_ok=True)
            step_dirs[v.label] = step_dir
            with open(step_dir / "foci_params_used.yaml", "w", encoding="utf-8") as f:
                yaml.safe_dump(
                    {
                        "foci_source": {"gfp": v.gfp, "partner": v.partner},
                        "gfp": gfp_params,
                        "partner": partner_params,
                    },
                    f,
                    sort_keys=False,
                )

        # cellsens-source images without both overlays are skipped for THAT
        # source's rows only — a detected-only variant is unaffected, so this
        # is tracked once per image, not per variant.
        needs_overlay = any(v.gfp == "cellsens" or v.partner == "cellsens" for v in variants)

        for _, mrow in manifest_df.iterrows():
            sample_id = mrow["sample_id"]
            green_path = Path(mrow["green_path"]) if mrow["green_path"] else None
            red_path = Path(mrow["red_path"]) if mrow["red_path"] else None
            if needs_overlay and (green_path is None or red_path is None):
                missing = "green" if green_path is None else "red"
                log_fn(f"{sample_id}: SKIPPED — no {missing} cellSens overlay export for this image")
                n_images_skipped_missing_export += 1
                continue

            loaded = io_utils.load_tiff(Path(mrow["tiff_path"]), config, assay_name, int(mrow["replicate"]))
            expected_hw = loaded.array.shape[1:]

            nucleus_label_mask = tifffile.imread(step1_masks_dir / f"{sample_id}_selected.tif")
            regions_by_id = {r.label: r for r in measure.regionprops(nucleus_label_mask)}

            # Compute each (channel, source) this image actually needs exactly
            # once, reused across every variant that needs that same pair.
            gfp_by_source: dict[str, tuple[dict[int, np.ndarray], int]] = {}
            partner_by_source: dict[str, tuple[dict[int, np.ndarray], int]] = {}
            alignment_failed = False
            for source in {v.gfp for v in variants}:
                if source == "cellsens" and (green_path is None or red_path is None):
                    continue
                try:
                    gfp_by_source[source] = _channel_foci_crops(
                        source,
                        green_path,
                        ci.purple_foci_mask,
                        gfp_params,
                        nucleus_label_mask,
                        regions_by_id,
                        loaded,
                        gfp_idx,
                        loaded.pixel_size_um,
                        expected_hw,
                        log_fn,
                        sample_id,
                        "gfp",
                    )
                except ci.OverlayAlignmentError:
                    alignment_failed = True
            for source in {v.partner for v in variants}:
                if source == "cellsens" and (green_path is None or red_path is None):
                    continue
                try:
                    partner_by_source[source] = _channel_foci_crops(
                        source,
                        red_path,
                        ci.cyan_foci_mask,
                        partner_params,
                        nucleus_label_mask,
                        regions_by_id,
                        loaded,
                        partner_idx,
                        loaded.pixel_size_um,
                        expected_hw,
                        log_fn,
                        sample_id,
                        assay_cfg["red_label"],
                    )
                except ci.OverlayAlignmentError:
                    alignment_failed = True

            if alignment_failed:
                log_fn(f"{sample_id}: SKIPPED — overlay/raw-TIFF alignment check failed (see ERROR line above)")
                n_images_skipped_misaligned += 1
                continue

            for v in variants:
                if v.gfp not in gfp_by_source or v.partner not in partner_by_source:
                    continue  # this image had no cellSens overlay and this variant needed one
                gfp_crops, gfp_n_rois = gfp_by_source[v.gfp]
                partner_crops, partner_n_rois = partner_by_source[v.partner]
                step_dir = step_dirs[v.label]

                n_gfp_total = n_partner_total = 0
                for nucleus_id, region in regions_by_id.items():
                    y0, x0, y1, x1 = region.bbox
                    gfp_foci_crop = gfp_crops[nucleus_id]
                    partner_foci_crop = partner_crops[nucleus_id]

                    dapi_crop = io_utils.raw_channel_crop(loaded, dapi_idx, region.bbox)
                    gfp_crop = io_utils.raw_channel_crop(loaded, gfp_idx, region.bbox)
                    partner_crop = io_utils.raw_channel_crop(loaded, partner_idx, region.bbox)

                    n_gfp = int(gfp_foci_crop.max())
                    n_partner = int(partner_foci_crop.max())
                    n_gfp_total += n_gfp
                    n_partner_total += n_partner
                    n_nuclei_total[v.label] += 1
                    if n_gfp == 0 and n_partner == 0:
                        n_nuclei_zero_foci[v.label] += 1

                    tifffile.imwrite(step_dir / "masks" / f"{sample_id}_n{nucleus_id}_gfp_foci.tif", gfp_foci_crop)
                    tifffile.imwrite(
                        step_dir / "masks" / f"{sample_id}_n{nucleus_id}_partner_foci.tif", partner_foci_crop
                    )

                    all_rows[v.label].extend(
                        foci.foci_properties(
                            gfp_foci_crop, gfp_crop, loaded.pixel_size_um, sample_id, nucleus_id, "gfp", (y0, x0)
                        )
                    )
                    all_rows[v.label].extend(
                        foci.foci_properties(
                            partner_foci_crop,
                            partner_crop,
                            loaded.pixel_size_um,
                            sample_id,
                            nucleus_id,
                            "partner",
                            (y0, x0),
                        )
                    )

                    build_foci_overlay(
                        dapi_crop,
                        gfp_crop,
                        partner_crop,
                        gfp_foci_crop,
                        partner_foci_crop,
                        sample_id,
                        nucleus_id,
                        assay_cfg["red_label"],
                        step_dir / "overlays" / f"{sample_id}_n{nucleus_id}_foci.png",
                    )

                label_note = v.label or "default"
                log_fn(
                    f"{sample_id} [{label_note}]: {len(regions_by_id)} selected nuclei, {n_gfp_total} GFP foci "
                    f"({v.gfp}), {n_partner_total} {assay_cfg['red_label']} foci ({v.partner})"
                    + (f" (gfp ROIs found={gfp_n_rois})" if gfp_n_rois >= 0 else "")
                    + (f" (partner ROIs found={partner_n_rois})" if partner_n_rois >= 0 else "")
                )

        for v in variants:
            df = pd.DataFrame([vars(r) for r in all_rows[v.label]])
            if len(df):
                df["red_channel_label"] = assay_cfg["red_label"]
            csv_path = step_dirs[v.label] / "foci_properties.csv"
            df.to_csv(csv_path, index=False, encoding="utf-8")
            label_note = v.label or "default"
            log_fn(
                f"[{label_note}] wrote {csv_path} ({len(df)} foci total, {n_nuclei_total[v.label]} selected "
                f"nuclei processed, {n_nuclei_zero_foci[v.label]} with zero foci in both channels)"
            )
        log_fn(
            f"{n_images_skipped_missing_export} image(s) skipped for a missing overlay export; "
            f"{n_images_skipped_misaligned} image(s) skipped for an overlay/raw-TIFF alignment mismatch"
        )

    return [step_dirs[v.label] for v in variants]


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    parser.add_argument("--config", default=str(HERE / "config.yaml"))
    parser.add_argument("--run-dir", required=True)
    args = parser.parse_args()

    config = config_mod.load_config(Path(args.config))
    seed = int(config["seed"])
    logging_utils.set_global_seed(seed)

    run_dir = Path(args.run_dir)
    log_path = run_dir / "run_log.txt"
    if not log_path.exists():
        log_path = logging_utils.start_run_log(run_dir, config, seed)

    step_dirs = run_step2(config, run_dir, log_path)
    for step_dir in step_dirs:
        print(f"\nStep 2 output: {step_dir}")
        print(f"foci_properties.csv: {step_dir / 'foci_properties.csv'}")
    print(f"\nrun_dir={run_dir}")


if __name__ == "__main__":
    main()
