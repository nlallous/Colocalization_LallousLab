#!/usr/bin/env python3
"""Sanity tests for pipeline/dataset.py's DATA/<assay>/rep<N>/ discovery and
stem-matching logic, on synthetic temp folder trees with a known answer.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_dataset.py

Covers: a fully-matched stem, a stem missing one overlay channel, a stem missing
its REF GOOD NUC (blocks nucleus extraction), an orphan overlay with no matching
raw TIFF at all (a likely filename typo, must be surfaced not silently dropped),
replicate-folder discovery/sorting, and the representative-subset picker.
"""

from __future__ import annotations

import sys
import tempfile
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import config as config_mod, dataset  # noqa: E402

FILENAME_PATTERN = r"(?P<treatment>VEH|DHT)(?:_(?P<image_num>\d{4}))?"
OVERLAY_SUFFIXES = {"green": "_GREEN.png", "red": "_RED.png", "ref_nuc": "_NUC.png"}


def _touch(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(b"")


def test_fully_matched_stem_has_all_four_paths():
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        stem = "MED1_1_DHT_0001"
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
        _touch(rep_dir / dataset.FOLDER_NAMES["green"] / f"{stem}_GREEN.png")
        _touch(rep_dir / dataset.FOLDER_NAMES["red"] / f"{stem}_RED.png")
        _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}_NUC.png")

        samples = dataset.discover_samples_in_replicate(
            rep_dir, "MED1_IF", 1, FILENAME_PATTERN, OVERLAY_SUFFIXES
        )
        assert len(samples) == 1, samples
        s = samples[0]
        assert s.treatment == "DHT" and s.image_num == 1
        assert s.sample_id == "MED1_IF_1_DHT_0001", s.sample_id
        assert s.tiff_path is not None and s.green_path is not None
        assert s.red_path is not None and s.ref_nuc_path is not None
        print("test_fully_matched_stem_has_all_four_paths: PASS")


def test_rnapolii_redfociquant2_suffix_matches_numbered_and_unnumbered_images():
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        stems = (
            "260723_IF_RNAPOLII_1_DHT_DECONV - Z-Slices Frame 2.vsi",
            "260723_IF_RNAPOLII_1_DHT_0001_DECONV - Z-Slices Frame 2.vsi",
        )
        config = config_mod.load_config(Path(__file__).resolve().parent.parent / "config.yaml")
        assay_config = config_mod.resolve_assay(config, "RNAPOLII_IF")
        suffixes = assay_config["overlay_suffixes"]
        for stem in stems:
            _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
            _touch(rep_dir / dataset.FOLDER_NAMES["green"] / f"{stem}{suffixes['green']}")
            _touch(rep_dir / dataset.FOLDER_NAMES["red"] / f"{stem}_REDFOCIQUANT2.png")
            _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}{suffixes['ref_nuc']}")

        samples = dataset.discover_samples_in_replicate(
            rep_dir,
            "RNAPOLII_IF",
            1,
            assay_config["filename_pattern"],
            suffixes,
        )

        assert len(samples) == 2, samples
        assert sorted(sample.sample_id for sample in samples) == [
            "RNAPOLII_IF_1_DHT_0000",
            "RNAPOLII_IF_1_DHT_0001",
        ]
        assert all(sample.red_path is not None for sample in samples)
        print("test_rnapolii_redfociquant2_suffix_matches_numbered_and_unnumbered_images: PASS")


def test_missing_green_overlay_is_none_not_dropped():
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep2"
        stem = "MED1_2_VEH_0005"
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
        _touch(rep_dir / dataset.FOLDER_NAMES["red"] / f"{stem}_RED.png")
        _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}_NUC.png")
        # no GREEN FOCI QUANT file for this stem

        samples = dataset.discover_samples_in_replicate(
            rep_dir, "MED1_IF", 2, FILENAME_PATTERN, OVERLAY_SUFFIXES
        )
        assert len(samples) == 1
        assert samples[0].green_path is None
        assert samples[0].tiff_path is not None and samples[0].ref_nuc_path is not None
        print("test_missing_green_overlay_is_none_not_dropped: PASS")


def test_missing_ref_nuc_still_discovered():
    """A stem with no REF GOOD NUC must still show up (ref_nuc_path=None), not
    vanish — Step 1 needs to be able to log this as a real skip, not silently see
    nothing.
    """
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        stem = "PLA_1_DHT_0003"
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
        _touch(rep_dir / dataset.FOLDER_NAMES["green"] / f"{stem}_GREEN.png")
        _touch(rep_dir / dataset.FOLDER_NAMES["red"] / f"{stem}_RED.png")

        samples = dataset.discover_samples_in_replicate(rep_dir, "PLA", 1, FILENAME_PATTERN, OVERLAY_SUFFIXES)
        assert len(samples) == 1
        assert samples[0].ref_nuc_path is None
        print("test_missing_ref_nuc_still_discovered: PASS")


def test_missing_image_num_falls_back_to_zero_padded_0000():
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep3"
        stem = "MED1_3_VEH"  # no image_num group match at all
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
        _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}_NUC.png")

        samples = dataset.discover_samples_in_replicate(
            rep_dir, "MED1_IF", 3, FILENAME_PATTERN, OVERLAY_SUFFIXES
        )
        assert len(samples) == 1
        assert samples[0].image_num is None
        assert samples[0].sample_id == "MED1_IF_3_VEH_0000", samples[0].sample_id
        print("test_missing_image_num_falls_back_to_zero_padded_0000: PASS")


def test_two_unnumbered_images_in_same_group_get_distinct_fallback_nums():
    """The old "NA" fallback collided silently if two images in the same
    (replicate, treatment) group both lacked an image number — same bug class
    `test_orphan_overlay_with_no_matching_tiff_is_surfaced` guards for on the
    matching side. Deterministic distinct ids, no collision, and it's logged.
    """
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        for stem in ("MED1_1_DHT_alpha", "MED1_1_DHT_beta"):
            _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
            _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}_NUC.png")

        logged = []
        samples = dataset.discover_samples_in_replicate(
            rep_dir, "MED1_IF", 1, FILENAME_PATTERN, OVERLAY_SUFFIXES, log_fn=logged.append
        )
        assert len(samples) == 2
        sample_ids = sorted(s.sample_id for s in samples)
        assert sample_ids == ["MED1_IF_1_DHT_0000", "MED1_IF_1_DHT_0001"], sample_ids
        assert len(set(sample_ids)) == 2, "must not collide"
        assert len(logged) == 1, "collision-avoidance case must be logged exactly once"
        print("test_two_unnumbered_images_in_same_group_get_distinct_fallback_nums: PASS")


def test_unnumbered_fallback_skips_a_real_image_num_0000():
    """If a real filename genuinely parses image_num=0 (-> "0000"), an unnumbered
    stem in the SAME group must not also claim "0000" — the fallback has to skip
    numbers a real image already used, not just numbers other fallbacks used.
    """
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        numbered_stem = "MED1_1_VEH_0000"
        unnumbered_stem = "MED1_1_VEH_gamma"
        for stem in (numbered_stem, unnumbered_stem):
            _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
            _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}_NUC.png")

        samples = dataset.discover_samples_in_replicate(
            rep_dir, "MED1_IF", 1, FILENAME_PATTERN, OVERLAY_SUFFIXES
        )
        assert len(samples) == 2
        sample_ids = sorted(s.sample_id for s in samples)
        assert sample_ids == ["MED1_IF_1_VEH_0000", "MED1_IF_1_VEH_0001"], sample_ids
        print("test_unnumbered_fallback_skips_a_real_image_num_0000: PASS")


def test_orphan_overlay_with_no_matching_tiff_is_surfaced():
    """An overlay whose stem has no matching raw TIFF at all (a likely filename
    typo) must appear as its own DiscoveredSample with tiff_path=None, not be
    silently absorbed into some other stem or dropped.
    """
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / "RNAPOLII_1_VEH_0099_NUC.png")
        # no raw TIFF anywhere with this stem

        samples = dataset.discover_samples_in_replicate(
            rep_dir, "RNAPOLII_IF", 1, FILENAME_PATTERN, OVERLAY_SUFFIXES
        )
        assert len(samples) == 1
        assert samples[0].tiff_path is None
        assert samples[0].ref_nuc_path is not None
        print("test_orphan_overlay_with_no_matching_tiff_is_surfaced: PASS")


def test_discover_replicate_dirs_sorts_and_ignores_other_folders():
    with tempfile.TemporaryDirectory() as tmp:
        assay_dir = Path(tmp)
        for name in ("rep3", "rep1", "rep2", "not_a_rep_folder", "REP10"):
            (assay_dir / name).mkdir()
        (assay_dir / "some_file.txt").write_bytes(b"")

        found = dataset.discover_replicate_dirs(assay_dir)
        assert [n for n, _ in found] == [1, 2, 3, 10], found
        print("test_discover_replicate_dirs_sorts_and_ignores_other_folders: PASS")


def test_discover_assay_aggregates_across_replicates():
    with tempfile.TemporaryDirectory() as tmp:
        assay_dir = Path(tmp) / "MED1_IF"
        for rep, stem in ((1, "MED1_1_DHT_0001"), (2, "MED1_2_VEH_0002")):
            rep_dir = assay_dir / f"rep{rep}"
            for key, suffix in (
                ("tiff", ".tif"),
                ("green", "_GREEN.png"),
                ("red", "_RED.png"),
                ("ref_nuc", "_NUC.png"),
            ):
                _touch(rep_dir / dataset.FOLDER_NAMES[key] / f"{stem}{suffix}")

        samples = dataset.discover_assay(Path(tmp), "MED1_IF", FILENAME_PATTERN, OVERLAY_SUFFIXES)
        assert len(samples) == 2
        assert {s.replicate for s in samples} == {1, 2}
        assert all(s.tiff_path is not None for s in samples)
        print("test_discover_assay_aggregates_across_replicates: PASS")


def test_representative_subset_picks_one_per_group():
    samples = [
        dataset.DiscoveredSample(
            assay="MED1_IF",
            replicate=r,
            stem=f"s{r}{t}{n}",
            treatment=t,
            image_num=n,
            sample_id=f"MED1_IF_{r}_{t}_{n:04d}",
            tiff_path=Path(f"/x/s{r}{t}{n}.tif"),
            green_path=Path("g"),
            red_path=Path("r"),
            ref_nuc_path=Path("n"),
        )
        for r in (1, 2)
        for t in ("VEH", "DHT")
        for n in (1, 2, 3)
    ]
    chosen = dataset.representative_subset(samples, seed=0)
    groups = {(s.replicate, s.treatment) for s in samples}
    assert len(chosen) == len(groups), (len(chosen), len(groups))
    chosen_groups = {(s.replicate, s.treatment) for s in chosen}
    assert chosen_groups == groups
    # Deterministic: same seed picks the same subset every time.
    chosen_again = dataset.representative_subset(samples, seed=0)
    assert [s.sample_id for s in chosen] == [s.sample_id for s in chosen_again]
    print("test_representative_subset_picks_one_per_group: PASS")


def test_is_junk_file_recognizes_os_generated_names():
    assert dataset.is_junk_file(".DS_Store")
    assert dataset.is_junk_file("Thumbs.db")
    assert dataset.is_junk_file("thumbs.db")  # Windows filesystems are case-insensitive
    assert dataset.is_junk_file("desktop.ini")
    assert dataset.is_junk_file(".hidden_anything")
    assert not dataset.is_junk_file("MED1_1_DHT_0001.tif")
    assert not dataset.is_junk_file("_PUT_FILES_HERE.txt")  # handled separately, by design
    print("test_is_junk_file_recognizes_os_generated_names: PASS")


def test_windows_junk_files_ignored_during_discovery():
    with tempfile.TemporaryDirectory() as tmp:
        rep_dir = Path(tmp) / "rep1"
        stem = "MED1_1_DHT_0001"
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / f"{stem}.tif")
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / "Thumbs.db")
        _touch(rep_dir / dataset.FOLDER_NAMES["tiff"] / "desktop.ini")
        _touch(rep_dir / dataset.FOLDER_NAMES["green"] / f"{stem}_GREEN.png")
        _touch(rep_dir / dataset.FOLDER_NAMES["red"] / f"{stem}_RED.png")
        _touch(rep_dir / dataset.FOLDER_NAMES["ref_nuc"] / f"{stem}_NUC.png")

        samples = dataset.discover_samples_in_replicate(
            rep_dir, "MED1_IF", 1, FILENAME_PATTERN, OVERLAY_SUFFIXES
        )
        # Junk files must not surface as their own (bogus) samples.
        assert len(samples) == 1, samples
        assert samples[0].stem == stem
        print("test_windows_junk_files_ignored_during_discovery: PASS")


if __name__ == "__main__":
    test_fully_matched_stem_has_all_four_paths()
    test_rnapolii_redfociquant2_suffix_matches_numbered_and_unnumbered_images()
    test_missing_green_overlay_is_none_not_dropped()
    test_missing_image_num_falls_back_to_zero_padded_0000()
    test_two_unnumbered_images_in_same_group_get_distinct_fallback_nums()
    test_unnumbered_fallback_skips_a_real_image_num_0000()
    test_missing_ref_nuc_still_discovered()
    test_orphan_overlay_with_no_matching_tiff_is_surfaced()
    test_discover_replicate_dirs_sorts_and_ignores_other_folders()
    test_discover_assay_aggregates_across_replicates()
    test_representative_subset_picks_one_per_group()
    test_is_junk_file_recognizes_os_generated_names()
    test_windows_junk_files_ignored_during_discovery()
    print("\nAll dataset discovery sanity tests passed.")
