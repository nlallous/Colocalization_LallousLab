"""Multi-assay, multi-replicate dataset discovery.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Walks DATA/<assay_name>/rep<N>/{TIFF RAW,GREEN FOCI QUANT,RED FOCI QUANT,
REF GOOD NUC}/ and matches files across the four sub-folders by filename stem, so
every step script and the input-inventory-check tool (check_inputs.py) share one
discovery implementation instead of each re-indexing the tree its own way.

Assay and replicate are derived from the FOLDER an image was found in
(DATA/<assay>/rep<N>/), not re-parsed out of the filename — more robust than
requiring every dataset's naming convention to redundantly embed both tokens, and
matches how the data is physically organized. Only treatment and image_num are
parsed out of the filename itself, via `filename_pattern` (searched anywhere in
the stem with `re.search`, not required to match the whole string — robust to
whatever prefix/suffix a given assay's raw TIFF names carry).

A stem present in ANY of the four sub-folders is surfaced, even if missing from
the others — e.g. an overlay PNG with no matching raw TIFF becomes a
DiscoveredSample with tiff_path=None rather than being silently dropped, so a real
filename mismatch is visible to check_inputs.py and to a human, not swallowed.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path

FOLDER_NAMES = {
    "tiff": "TIFF RAW",
    "green": "GREEN FOCI QUANT",
    "red": "RED FOCI QUANT",
    "ref_nuc": "REF GOOD NUC",
}
# Fixed across every assay by the DATA/ scaffold convention — not configurable.

REP_DIR_PATTERN = re.compile(r"^rep(\d+)$", re.IGNORECASE)

# OS-generated junk files that can appear in any folder a user has browsed —
# macOS's Finder (.DS_Store, always dotfile-prefixed, already excluded by the
# leading-dot check everywhere this is used) and Windows Explorer/OneDrive
# (Thumbs.db, desktop.ini — NOT dot-prefixed, so they need their own check).
# Never real pipeline input, on either OS.
JUNK_FILENAMES = {"Thumbs.db", "desktop.ini"}


def is_junk_file(name: str) -> bool:
    """True for an OS-generated file that should never be treated as data —
    a dotfile (Finder's .DS_Store, any editor swap/backup file) or one of the
    fixed Windows Explorer/OneDrive names above. Case-insensitive on the fixed
    names since Windows filesystems are case-insensitive by default.
    """
    return name.startswith(".") or name.lower() in {n.lower() for n in JUNK_FILENAMES}


@dataclass
class DiscoveredSample:
    """One image's worth of paths, found by matching stems across one
    DATA/<assay>/rep<N>/ folder's four sub-folders. Any path may be None (that
    channel/file is missing for this image) — including tiff_path, for the case of
    an overlay with no matching raw TIFF at all.
    """

    assay: str
    replicate: int
    stem: str  # the shared filename stem these paths were matched on
    treatment: str | None  # None if `filename_pattern` didn't match this stem
    image_num: int | None
    sample_id: str | None  # None whenever treatment is None (can't build one)
    tiff_path: Path | None
    green_path: Path | None
    red_path: Path | None
    ref_nuc_path: Path | None


def discover_replicate_dirs(assay_dir: Path) -> list[tuple[int, Path]]:
    """Every rep<N> sub-folder of one DATA/<assay>/ directory, sorted by N.
    Empty list (not an error) if assay_dir doesn't exist yet or has no rep* folders.
    """
    assay_dir = Path(assay_dir)
    if not assay_dir.exists():
        return []
    found = []
    for d in sorted(assay_dir.iterdir()):
        if not d.is_dir():
            continue
        m = REP_DIR_PATTERN.match(d.name)
        if m:
            found.append((int(m.group(1)), d))
    return sorted(found, key=lambda t: t[0])


def _index_by_stem(folder: Path, suffix: str) -> dict[str, Path]:
    """Every real file directly inside `folder` whose name ends with `suffix`,
    keyed by the stem left after stripping it. `suffix=""` means "no extra marker
    beyond the file's own extension" — stripped via Path.stem instead.
    Placeholder `_PUT_FILES_HERE.txt` notes and dotfiles are ignored.
    """
    folder = Path(folder)
    by_stem: dict[str, Path] = {}
    if not folder.exists():
        return by_stem
    for p in sorted(folder.iterdir()):
        if not p.is_file() or is_junk_file(p.name) or p.name == "_PUT_FILES_HERE.txt":
            continue
        name = p.name
        if suffix:
            if not name.endswith(suffix):
                continue
            stem = name[: -len(suffix)]
        else:
            stem = p.stem
        by_stem[stem] = p
    return by_stem


def parse_treatment_and_image_num(stem: str, pattern: str) -> tuple[str | None, int | None]:
    """Search `pattern` (must define named groups `treatment` and optionally
    `image_num`) anywhere in `stem`. Returns (None, None) if it doesn't match at
    all — the caller decides whether that's a hard error or a logged mismatch.
    """
    match = re.search(pattern, stem)
    if match is None:
        return None, None
    groups = match.groupdict()
    treatment = groups.get("treatment")
    image_num = int(groups["image_num"]) if groups.get("image_num") else None
    return treatment, image_num


def _assign_fallback_nums(
    unnumbered_by_treatment: dict[str, list[str]],
    used_real_nums_by_treatment: dict[str, set[int]],
    assay_name: str,
    replicate: int,
    log_fn,
) -> dict[str, str]:
    """The one place that decides "missing image number -> 0000": every stem with
    no image number in its filename gets a synthetic one, `0000` for the first
    (sorted by stem, for a deterministic result) in its (replicate, treatment)
    group, `0001` for a second one in the SAME group if there is one, and so on
    — never colliding with each other, and never with a real, already-parsed
    image_num from the same group (e.g. a genuine `_0000` filename), so a
    fallback number is always safe to sort/display exactly like a real one.
    A group with only one unnumbered stem (the common case in this dataset)
    just gets `0000`, same as before this collision guard
    existed. Only logs (via `log_fn`, if given) when a group actually has more
    than one unnumbered stem — that's the case that used to silently collide
    under the old "NA" fallback; the routine single-unnumbered case isn't
    noise worth logging.
    """
    fallback_num_by_stem: dict[str, str] = {}
    for treatment, stems in unnumbered_by_treatment.items():
        used = set(used_real_nums_by_treatment.get(treatment, set()))
        next_n = 0
        for stem in sorted(stems):
            while next_n in used:
                next_n += 1
            fallback_num_by_stem[stem] = f"{next_n:04d}"
            used.add(next_n)
            next_n += 1
        if len(stems) > 1 and log_fn is not None:
            assigned = ", ".join(f"{s}->{fallback_num_by_stem[s]}" for s in sorted(stems))
            log_fn(
                f"{assay_name} rep{replicate} {treatment}: {len(stems)} image(s) with no "
                f"image number in their filename — assigned distinct fallback numbers "
                f"to avoid a sample_id collision: {assigned}"
            )
    return fallback_num_by_stem


def discover_samples_in_replicate(
    rep_dir: Path,
    assay_name: str,
    replicate: int,
    filename_pattern: str,
    overlay_suffixes: dict[str, str],
    tiff_suffix: str = ".tif",
    log_fn=None,
) -> list[DiscoveredSample]:
    """Every DiscoveredSample found by matching stems across one rep<N> folder's
    four sub-folders.

    `log_fn`, if given, is called (once per affected treatment group) only when
    the `0000`-fallback collision guard in `_assign_fallback_nums` actually had
    more than one unnumbered stem to disambiguate — optional and unused by
    default, since this module stays a pure discovery layer otherwise (see
    `parse_treatment_and_image_num`'s own docstring); passed through by callers
    that already have somewhere to put it (step1_extract_nuclei.py's run log,
    check_inputs.py's stdout report).
    """
    rep_dir = Path(rep_dir)
    tiff_by_stem = _index_by_stem(rep_dir / FOLDER_NAMES["tiff"], tiff_suffix)
    green_by_stem = _index_by_stem(rep_dir / FOLDER_NAMES["green"], overlay_suffixes["green"])
    red_by_stem = _index_by_stem(rep_dir / FOLDER_NAMES["red"], overlay_suffixes["red"])
    ref_nuc_by_stem = _index_by_stem(rep_dir / FOLDER_NAMES["ref_nuc"], overlay_suffixes["ref_nuc"])

    all_stems = sorted(set(tiff_by_stem) | set(green_by_stem) | set(red_by_stem) | set(ref_nuc_by_stem))

    parsed = [(stem, *parse_treatment_and_image_num(stem, filename_pattern)) for stem in all_stems]

    unnumbered_by_treatment: dict[str, list[str]] = {}
    used_real_nums_by_treatment: dict[str, set[int]] = {}
    for stem, treatment, image_num in parsed:
        if treatment is None:
            continue
        if image_num is None:
            unnumbered_by_treatment.setdefault(treatment, []).append(stem)
        else:
            used_real_nums_by_treatment.setdefault(treatment, set()).add(image_num)
    fallback_num_by_stem = _assign_fallback_nums(
        unnumbered_by_treatment, used_real_nums_by_treatment, assay_name, replicate, log_fn
    )

    samples = []
    for stem, treatment, image_num in parsed:
        sample_id = None
        if treatment is not None:
            num_str = f"{image_num:04d}" if image_num is not None else fallback_num_by_stem[stem]
            sample_id = f"{assay_name}_{replicate}_{treatment}_{num_str}"
        samples.append(
            DiscoveredSample(
                assay=assay_name,
                replicate=replicate,
                stem=stem,
                treatment=treatment,
                image_num=image_num,
                sample_id=sample_id,
                tiff_path=tiff_by_stem.get(stem),
                green_path=green_by_stem.get(stem),
                red_path=red_by_stem.get(stem),
                ref_nuc_path=ref_nuc_by_stem.get(stem),
            )
        )
    return samples


def discover_assay(
    data_root: Path,
    assay_name: str,
    filename_pattern: str,
    overlay_suffixes: dict[str, str],
    tiff_suffix: str = ".tif",
    log_fn=None,
) -> list[DiscoveredSample]:
    """Every DiscoveredSample across every rep<N> folder of DATA/<assay_name>/.
    `log_fn` is passed straight through to `discover_samples_in_replicate` — see
    its own docstring.
    """
    assay_dir = Path(data_root) / assay_name
    samples: list[DiscoveredSample] = []
    for replicate, rep_dir in discover_replicate_dirs(assay_dir):
        samples.extend(
            discover_samples_in_replicate(
                rep_dir, assay_name, replicate, filename_pattern, overlay_suffixes, tiff_suffix, log_fn=log_fn
            )
        )
    return samples


def representative_subset(samples: list[DiscoveredSample], seed: int) -> list[DiscoveredSample]:
    """One sample per (replicate, treatment) group, deterministically — for fast
    iteration (validate_cellsens_ingest.py's default). Only considers samples that
    have both a tiff_path and a ref_nuc_path (the minimum needed to do anything),
    and prefers a numbered image_num over an unnumbered one when both exist.
    """
    import numpy as np

    usable = [
        s
        for s in samples
        if s.tiff_path is not None and s.ref_nuc_path is not None and s.treatment is not None
    ]
    groups: dict[tuple[int, str], list[DiscoveredSample]] = {}
    for s in usable:
        groups.setdefault((s.replicate, s.treatment), []).append(s)

    rng = np.random.default_rng(seed)
    chosen: list[DiscoveredSample] = []
    for key in sorted(groups):
        candidates = groups[key]
        numbered = [s for s in candidates if s.image_num is not None]
        pool = numbered if numbered else candidates
        pool_sorted = sorted(pool, key=lambda s: s.stem)
        idx = rng.integers(0, len(pool_sorted))
        chosen.append(pool_sorted[idx])
    return chosen
