"""Collects each condition's headline deliverables, one
moc_obs_vs_random_<treatment>.png/.svg pair per treatment, the Excel
workbook, and, under --runFull only, moc.png itself, into one flat
00_RESULTS/ folder at the top of the run directory. Used by run.py, in
both default and --runFull modes, after every assay's own
step4_aggregate.py has finished. Also writes the one shared "MOC
legend.png"/.svg the two default-mode MOC figures no longer carry
directly (see build_moc_legend_figure below), once for the whole run.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Copies only, never moves or symlinks: the originals stay exactly where every
other part of this pipeline already expects them (the HTML viewer and this
run's own manifests reference those paths, in --runFull mode), and a copy
survives being zipped onto a different machine, which a symlink does not.
The one exception is the shared legend, which has no per-condition original
to copy from at all, since it does not depend on any condition's own data;
we write it directly into 00_RESULTS/ instead.

Destination filenames are "<partner> <file>", where partner is that assay's
own red_label (MED1, RNAPOLII, or PLA, from config.yaml, the name people
actually use for the condition), not the internal assay key (MED1_IF) or the
run-folder label (IF-MED1). The prefix is required, not cosmetic: every
condition's own combined-replicate MOC figure is genuinely named moc.png in
the working tree, so without it the three conditions' copies would collide
and only the last one written would survive. The shared legend carries no
partner prefix at all, since it is not any one condition's own file.
"""

from __future__ import annotations

import shutil
from pathlib import Path
from typing import Callable

import pandas as pd

import step4_aggregate
from pipeline import config as config_mod, foci_source

LogFn = Callable[[str], None]

# VEH before DHT, matching every other treatment-ordering convention in this
# pipeline (step4_aggregate.build_treatment_order and friends); anything
# else sorts after, alphabetically, rather than being dropped.
_TREATMENT_RANK = {"VEH": 0, "DHT": 1}


def _deliverable_sources(
    assay_run_dir: Path, assay_name: str, variant: foci_source.FociSourceVariant, run_full: bool
) -> list[tuple[str, Path]]:
    """This (assay, foci-source variant) combination's own deliverable
    (suffix, source path) pairs, in the order they should appear in
    00_RESULTS/, suffix being the destination filename's own part after
    "<partner> ". moc.png only exists under --runFull now (step4_aggregate.py
    no longer builds it in default mode) so it is only ever a deliverable
    there; the workbook is always exactly one file;
    moc_obs_vs_random_<treatment>.png/.svg is one PNG+SVG pair per
    treatment actually present in this run's own Step 3 output (VEH and
    DHT for every run so far, never assumed, see
    step4_aggregate.build_treatment_order/build_observed_vs_random_combined_plots,
    which this mirrors), read from colocalization_per_nucleus.csv rather
    than hard-coded, so a run with a third treatment collects that
    figure's own pair here too instead of silently dropping it. The SVG
    is collected in both modes, not just under --runFull:
    _build_moc_narrow_figure now writes one for these two figures
    regardless of mode, so it can be imported into Prism as a vector
    file, not just viewed as a flat PNG.
    """
    graphs_dir = variant.step_dir(assay_run_dir, "graphs") / "combined_replicates"
    step4_dir = variant.step_dir(assay_run_dir, "step4_summary")
    coloc_csv = variant.step_dir(assay_run_dir, "step3_coloc") / "colocalization_per_nucleus.csv"
    try:
        treatment_series = pd.read_csv(coloc_csv, usecols=["treatment"])["treatment"]
    except pd.errors.EmptyDataError:
        # Step 3 writes a completely empty CSV when an assay has no usable
        # nuclei (for example, when every partner overlay is missing). Step 4
        # deliberately skips that assay, so collecting the completed assays
        # must not turn the expected empty output into a run-level failure.
        treatment_series = pd.Series(dtype="object")
    treatments = sorted(
        treatment_series.dropna().unique(),
        key=lambda t: (_TREATMENT_RANK.get(t, 99), t),
    )

    sources = []
    if run_full:
        sources.append(("moc.png", graphs_dir / "moc.png"))
    for treatment in treatments:
        sources.append((f"moc_obs_vs_random_{treatment}.png", graphs_dir / f"moc_obs_vs_random_{treatment}.png"))
        sources.append((f"moc_obs_vs_random_{treatment}.svg", graphs_dir / f"moc_obs_vs_random_{treatment}.svg"))
    sources.append(("colocalization summary.xlsx", step4_dir / f"{assay_name}_colocalization_summary.xlsx"))
    return sources


def collect_results(
    config: dict,
    run_dir: Path,
    assays: list[str],
    folder_label_by_assay: dict[str, str],
    log_fn: LogFn,
) -> tuple[Path, list[str]]:
    """Builds run_dir/00_RESULTS/ and copies every condition's deliverables
    into it: five for a default run with the usual VEH/DHT-only data (the
    two split random-vs-observed figures, each as a PNG and an SVG, plus
    the workbook), two more per any additional treatment, plus moc.png
    itself under --runFull, since step4_aggregate.py only builds moc.png
    in that mode now. Also writes the one shared "MOC legend.png"/.svg
    (see build_moc_legend_figure), always, in both modes, once for the
    whole run rather than once per condition. A condition with more than
    one foci-source variant (config.yaml's foci_source.gfp/partner set to
    "both") gets its variant label folded into every one of its filenames
    too, so variants of the same condition can never collide either; the
    shared legend has no variant label, since it does not depend on any
    condition's own data.

    Missing files are not an error: we copy whatever exists, log each miss
    with the condition and the file we looked for, and return the same list
    of misses so the caller can fold it into run_summary.txt and this
    folder's own README.txt. moc.png in default mode is not "missing" in
    this sense, we never look for it there at all, since it does not exist
    by design, not because something failed.

    Returns (results_dir, missing_notes).
    """
    results_dir = run_dir / "00_RESULTS"
    results_dir.mkdir(parents=True, exist_ok=True)
    run_full = bool(config["run"]["full"])

    missing: list[str] = []
    n_copied = 0
    for assay_name in assays:
        assay_cfg = config_mod.resolve_assay(config, assay_name)
        red_label = assay_cfg["red_label"]
        assay_run_dir = run_dir / folder_label_by_assay[assay_name]
        variants = foci_source.resolve_variants(config["foci_source"])
        multi_variant = len(variants) > 1
        if multi_variant:
            log_fn(
                f"00_RESULTS: {assay_name} has {len(variants)} foci-source variants, "
                "labelling every copied filename with its own variant so they do not collide"
            )

        for variant in variants:
            prefix = red_label if variant.label is None else f"{red_label} {variant.label}"
            for suffix, src_path in _deliverable_sources(assay_run_dir, assay_name, variant, run_full):
                dest_name = f"{prefix} {suffix}"
                if src_path.exists():
                    shutil.copy2(src_path, results_dir / dest_name)
                    n_copied += 1
                else:
                    note = f"{prefix}: {suffix} not found (looked for {src_path})"
                    missing.append(note)
                    log_fn(f"00_RESULTS: missing, {note}")

    step4_aggregate.build_moc_legend_figure(results_dir)
    n_written = n_copied + 2  # the shared legend's own png + svg

    _write_readme(results_dir, missing, run_full, n_written)
    total_written = n_written + 1  # README.txt
    log_fn(
        f"wrote {results_dir} ({total_written} file(s) collected"
        + (f", {len(missing)} missing" if missing else "")
        + ")"
    )
    return results_dir, missing


def _write_readme(results_dir: Path, missing: list[str], run_full: bool, n_written: int) -> None:
    file_count = "six" if run_full else "five"
    total_with_readme = n_written + 1
    lines = [
        "What this folder is",
        "",
        "We collect each condition's headline result here so we do not have to",
        "hunt through the working folders for it. Each condition, MED1, RNAPOLII,",
        f"or PLA, gets {file_count} files, named for that condition's own partner,",
        "plus the one shared legend below; this run's own 00_RESULTS/ holds",
        f"{total_with_readme} files in total, this README included.",
        "",
    ]
    if run_full:
        lines += [
            "  <partner> moc.png",
            "    VEH versus DHT: AR-V7 (GFP) and <partner> Manders' Overlap",
            "    Coefficient, per nucleus, with the Welch's t-test bracket. Only",
            "    built under --runFull; a default run does not write this file.",
            "",
        ]
    lines += [
        "  <partner> moc_obs_vs_random_VEH.png / .svg",
        "  <partner> moc_obs_vs_random_DHT.png / .svg",
        "    The same MOC values against their own randomized null, whether",
        "    the colocalization we see exceeds chance at all, one figure per",
        "    treatment so VEH and DHT can be compared directly at a glance.",
        "    The Random and Observed bars sit apart with a clear gap between",
        "    them rather than touching. Every nucleus's own dot sits on the",
        "    bar's own centre x rather than jittered across it; several",
        "    nuclei sharing a similar value overlap into a solid stack of",
        "    ink, which is the intended reading, not a defect. Neither",
        "    carries its own legend; see MOC legend.png below for that.",
        "",
        "    Both formats are built from the line profile exports' own",
        "    handoff recipe, the document those exports were literally",
        "    built from, rather than from numbers measured off the",
        "    finished files. The axes box is not a fixed inch size; it",
        "    holds a fixed shape (set_box_aspect) and the figure is saved",
        "    cropped tightly to whatever was actually drawn, extended so",
        "    the x axis lands at the line profile exports' own measured",
        "    row. The PNG's own stroke weight, 0.84pt, matches the line",
        "    profile exports' own spine exactly, no longer roughly double",
        "    it the way an intermediate pass deliberately set it.",
        "",
        "    The SVG is not a copy of the PNG in a different format, it is",
        "    the same figure redrawn at the line profile exports' own",
        "    absolute scale, its own canvas landing at 600 units tall to",
        "    sit beside lineprofile_*.svg at the same scale, strokes and",
        "    type enlarged to match so it holds up under further",
        "    enlargement in the Illustrator document rather than going",
        "    hairline. Import it as a vector file into Prism or another",
        "    vector-editing tool at that size, not the PNG's own.",
        "",
        "    Both files have a transparent background, figure and axes",
        "    alike, since they are placed directly over an Illustrator",
        "    artboard rather than viewed on their own white canvas. The",
        "    white Random bar and the pale blue Observed bar stay opaque;",
        "    only the canvas behind them is transparent.",
        "",
        "  MOC legend.png / .svg",
        "    The Random/Observed legend the two figures above used to carry",
        "    directly. Written once for this whole run, not once per",
        "    condition, since it is identical for MED1, RNAPOLII, and PLA;",
        "    a copy under each partner's own name would only invite the",
        "    wrong one being placed. Removing it from the two figures also",
        "    freed most of their own former right margin, so they read at",
        "    the size they are meant to once placed rather than shrunk to",
        "    make room for a legend that was the same on all six anyway.",
        "",
        "  <partner> colocalization summary.xlsx",
        "    The Excel workbook, three sheets. Its first, MOC random vs",
        "    observed, is the exact values behind both PNGs above, one table",
        "    for both, as a plain paste-ready table. The second, Raw Data (Per",
        "    Nucleus), is every per-nucleus measurement. The third, VEH vs DHT",
        "    Stats, is n, mean, t statistic, and p value per metric. Every",
        "    cell is a plain value, never a formula. per_image_summary.csv and",
        "    per_group_summary.csv, the same aggregates in a different shape,",
        "    sit beside the workbook in that condition's own working folder.",
        "",
        "These are copies (the shared legend excepted, which has no per-",
        "condition original to copy from). The originals stay in each",
        "condition's own folder, under graphs/combined_replicates/ and",
        "step4_summary/, since other parts of this pipeline reference those",
        "paths directly. Replicates and assays are never pooled anywhere in",
        "this pipeline, including here.",
    ]
    if missing:
        lines += ["", "Missing from this run:"]
        lines += [f"  {note}" for note in missing]
    (results_dir / "README.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
