# MED1 / RNAPOLII / PLA Foci Colocalization Pipeline

**Author:** Nicholas Pinette, Vancouver Prostate Centre, Nada Lallous Lab

A reproducible image-analysis pipeline that measures whether GFP-tagged
androgen receptor variant 7 (AR-V7) and a red-channel partner assay (MED1,
RNAPOLII, or PLA) form colocalized foci inside the nucleus in 22Rv1 prostate
cancer cells, and whether colocalization changes between Vehicle (VEH) and
DHT (dihydrotestosterone) treatment.

For publication-ready methods text, see [METHODS.md](METHODS.md).

## Contents

- [Authorship, citation, and AI assistance](#authorship-citation-and-ai-assistance)
- [Overview](#overview)
- [Multi-assay data layout](#multi-assay-data-layout)
- [Installation](#installation)
- [Running on Windows](#running-on-windows)
- [Packaged app (EXE/DMG)](#packaged-app-exedmg)
- [Dependencies, versions, and citations](#dependencies-versions-and-citations)
- [Pipeline steps](#pipeline-steps)
- [Representative panels and graph exports](#representative-panels-and-graph-exports)
- [Configuration](#configuration)
- [How to run](#how-to-run)
- [Viewer](#viewer)
- [Outputs](#outputs)
- [Reproducibility](#reproducibility)

## Authorship, citation, and AI assistance

**Author:** Nicholas Pinette, Vancouver Prostate Centre / Nada Lallous Lab.
Nicholas Pinette designed the experiments, chose the analysis methods and every
tunable parameter, and validated the pipeline's outputs against the source
images. All rights to this code are reserved to the Lallous Lab.

**How to cite:** see [CITATION.cff](CITATION.cff) for a machine-readable citation
record (author, affiliation, and this repository). For a paper or thesis Methods
section, [METHODS.md](METHODS.md) is written to be quoted or adapted directly,
and the [Dependencies, versions, and citations](#dependencies-versions-and-citations)
section below lists every third-party software citation the analysis depends on.

**Software & AI assistance:** this analysis pipeline was designed, parameterized,
and validated by N. Pinette. An AI coding assistant (Claude Code, Anthropic)
was used for portions of the implementation; all scientific decisions,
parameter choices, and validation of correctness are the author's.

## Overview

This pipeline analyzes **three assays** (MED1, RNAPOLII, PLA), each run
independently via `--assay <name>`, see [Multi-assay data
layout](#multi-assay-data-layout). Within an assay, biological replicates are kept
separate throughout and never pooled.

**The central methodological point: colocalization is measured only between
GFP and red-channel-partner foci (puncta), never as a whole-channel/whole-nucleus
intensity correlation.** A nucleus can show a strong Pearson correlation between
two channels simply because both are elevated in the same region without either
forming discrete foci; that is not what this pipeline reports. Foci are ingested
independently per channel first (Step 2), and only then is spatial/intensity
agreement between the two foci sets computed (Step 3).

**The nuclei analyzed are the experimenter's own selection, not an algorithm's.**
The pipeline does not segment or QC nuclei itself. It analyzes exactly the nuclei
selected by drawing a red outline in cellSens (`REF GOOD NUC/*_NUC.png`). That
selection IS the quality control, already made by a human; there is no algorithmic
nucleus-detection step and no auto-QC gate to review or override.

The pipeline runs as four numbered, independently-runnable steps, each writing its
outputs to disk so later steps can be cached/re-run without repeating earlier work.
There are no human review checkpoints baked into the chain. Before scaling a
change to the full dataset, use `validate_cellsens_ingest.py` to review the foci
ingest on a representative subset first; see [How to run](#how-to-run).

**Masks come from the cellSens overlays; every intensity value comes from the raw
TIFF, never the other way round.** The overlay PNGs (`REF GOOD NUC/`,
`GREEN FOCI QUANT/`, `RED FOCI QUANT/`) are 8-bit RGB, contrast-stretched,
display-only renderings. cellSens draws them for a human to look at, not as a
quantitative record. This pipeline reads their colours only to recover WHERE the
nucleus and each focus are (`pipeline/cellsens_ingest.py`'s colour-segmentation +
hole-fill, described in [Step 1](#step-1-selected-nuclei) and
[Step 2](#step-2--cellsens-foci-ingest)), the resulting masks are then paired with
the corresponding pixels of each image's own 16-bit, 3-channel raw OME-TIFF, which
is where every actual number comes from:
- Per-focus mean/integrated intensity: `pipeline/foci.py::foci_properties()`.
- Manders M1/M2 and Pearson's r: `pipeline/colocalization.py::masked_pixel_manders_pearson()`.

Both are always called with an intensity array built by
`io_utils.raw_channel_crop()`, the one function in this codebase that reads pixel
*values* out of `loaded.array` (the raw TIFF), and the only place step2/step3 ever
touch raw intensities. Nothing downstream of that call ever sees an overlay's RGB
values as if they were real signal. Object-based overlap
(`colocalization.object_based_overlap()`) is the one metric that's pure mask
geometry by design. It doesn't read intensities from either source.

Each overlay is matched to its raw TIFF by filename stem and checked for exact
pixel-grid alignment before anything is measured: `cellsens_ingest.load_overlay_rgb()`
raises `OverlayAlignmentError` (hard failure, not a silent resize) if an overlay's
dimensions don't match its raw TIFF's own field size. Every caller catches that
specifically and skips just that one image (logged), rather than measuring on a
pair that isn't pixel-for-pixel aligned, consistent with how a missing overlay
export is already handled elsewhere in this pipeline. **Caveat:** neither a PNG nor
these OME-TIFFs carry positional/registration metadata beyond their own pixel
grid, so shape equality is the entire alignment check that's actually possible
here, there's no separate "offset" value to read and compare.

## Multi-assay data layout

Three assays share one loader and one set of step scripts, every script takes
`--assay <name>` (or, for Steps 2-4, reads the assay back out of Step 1's own
manifest) and works identically regardless of which assay it's pointed at. **Green
is always GFP. Red is always the assay's own partner**: MED1, RNAPOLII, or PLA, named in `config.yaml`'s `assays` block and carried through the code as the
generic term `partner` (function/column names never say "med1", see
[Configuration](#configuration)).

**Folder tree**, rooted at `paths.data_root` (default `../DATA`, i.e. a `DATA/`
folder next to this repo):
```
DATA/
  MED1_IF/                 <- red channel = MED1
    rep1/  rep2/  rep3/
      TIFF RAW/            <- raw 3-channel OME-TIFFs (the quantitative data)
      GREEN FOCI QUANT/    <- cellSens GFP foci overlay PNGs
      RED FOCI QUANT/      <- cellSens partner (MED1) foci overlay PNGs
      REF GOOD NUC/        <- selected-nucleus red-ROI PNGs
  RNAPOLII_IF/              <- red channel = RNAPOLII (same 4 sub-folders x rep1-3)
  PLA/                      <- red channel = PLA (same 4 sub-folders x rep1-3)
```
The four sub-folder names (`TIFF RAW`, `GREEN FOCI QUANT`, `RED FOCI QUANT`,
`REF GOOD NUC`) are fixed across every assay. `pipeline/dataset.py` is the single
place this tree gets walked. It matches files across the four sub-folders by
filename stem (stripping each folder's configured suffix, default `_GREEN.png` /
`_RED.png` / `_NUC.png`) and derives **assay and replicate from the folder path
itself** (`DATA/<assay>/rep<N>/`), not from the filename, only treatment and
image_num need to be parseable out of the filename (`config.yaml`'s
`filename_pattern`, a small regex searched anywhere in the stem). A stem present
in any one of the four sub-folders but missing from another (e.g. a typo'd
overlay name) is still surfaced as its own record with the missing side `None`,
never silently dropped.

**Recommended filename convention** (keep the stem identical across all four
folders for one image):

| Folder | File name |
|---|---|
| `TIFF RAW` | `<ASSAY>_<REP>_<TREATMENT>_<NNNN>.tif` |
| `GREEN FOCI QUANT` | `<ASSAY>_<REP>_<TREATMENT>_<NNNN>_GREEN.png` |
| `RED FOCI QUANT` | `<ASSAY>_<REP>_<TREATMENT>_<NNNN>_RED.png` |
| `REF GOOD NUC` | `<ASSAY>_<REP>_<TREATMENT>_<NNNN>_NUC.png` |

cellSens's own raw export names work too, as long as the shared stem is
consistent across the four folders, set `assays.<name>.filename_pattern` and/or
`assays.<name>.overlay_suffixes` in `config.yaml` to match (see
[Configuration](#configuration)).

**Before running Step 1 on a newly-populated assay, run the input-inventory
check:**
```bash
python3 check_inputs.py                # every assay in config.yaml
python3 check_inputs.py --assay MED1_IF  # just one
```
It reports per-replicate file counts for each of the four sub-folders, every
stem's match status (`ok`, `missing_ref_nuc`, `missing_green`/`missing_red`/
`missing_both_foci`, `no_treatment_parsed`, `orphan_no_tiff`), and writes
`DATA/<assay>/inventory_report.csv`. Read-only. It never touches `results/`.
Populate datasets one at a time; every step script (including this one) handles a
partially-filled tree gracefully and simply reports/skips what isn't there yet.

## Installation

Requires Python 3.11+ (built and tested against 3.12.12 on macOS arm64).

**pip**
```bash
cd med1_ar_coloc
python3 -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```
(On Windows, if plain `pip`/`python` are not recognized on PATH, which is
common when Python was installed without checking "Add to PATH", or when
multiple Python versions are present, the Python-for-Windows launcher works
as a fallback: `py -m pip install -r requirements.txt` to install, and
`py run.py` to run.)

**conda**
```bash
cd med1_ar_coloc
conda env create -f environment.yml
conda activate med1-ar-coloc
```

## Running on Windows

Developed on macOS; the whole pipeline (not just the viewer) also runs on
Windows 10/11 with a standard Python install, every dependency below has an
official Windows wheel, and the codebase avoids POSIX-only paths, Python's
Windows-default `cp1252` text encoding, and `fork`-only multiprocessing
assumptions throughout.

**Install** (PowerShell or cmd.exe; Python 3.11+ from [python.org](https://www.python.org/), tick "Add python.exe to PATH" during setup):
```bash
cd med1_ar_coloc
python -m venv .venv
.venv\Scripts\activate
pip install -r requirements.txt
```
(conda works identically to the Mac instructions above: `conda env create -f environment.yml`.)

**Set your data/results locations.** `config.yaml`'s `paths.data_root` /
`paths.results_root` are plain relative paths by default (`../DATA`,
`results`) and need no change if `DATA/` sits next to `med1_ar_coloc/` like
the Mac layout. To point at a different location (e.g. a network drive),
edit those two lines with a normal Windows path. Either form works in YAML:
```yaml
data_root: "C:/Users/yourname/Documents/DATA"
data_root: "C:\\Users\\yourname\\Documents\\DATA"   # backslashes must be doubled in YAML
```

**Run**: same commands as Mac, with `python` instead of `python3`:
```bash
python run.py
```
or double-click `run.bat` (in the repo root) / run it from a terminal. It
prefers `.venv\Scripts\python.exe` when that environment exists and otherwise
falls back to `python`, passing through any arguments (`run.bat --assay PLA`,
`run.bat --run-dir <path>`). This also works when launched from Explorer or an
editor task that does not activate the virtual environment first.

**Long paths.** A run folder's own output paths stay reasonably short (the
longest file in a real 3-assay run is ~140 characters below `results/`), but
Windows' classic 260-character MAX_PATH limit is measured from the drive
root. On a deeply-nested install location (a long OneDrive sync path is the
usual culprit: `C:\Users\name\OneDrive - Org Name\Documents\...`), the
combined length can still exceed it. **Keep this repo close to the drive root
on Windows** (e.g. `C:\coloc\` rather than several folders deep inside a
synced OneDrive/Documents tree) to leave headroom below it. `run.py` warns at
the start of a run if the run directory it just created is already within
~80 characters of the 260-character limit, so a problem surfaces immediately
rather than partway through a multi-hour run. If file operations fail with a
"path too long"-style error, either move the project closer to the drive
root or enable Windows' long-path support (Local Group Policy Editor →
Computer Configuration → Administrative Templates → System → Filesystem →
"Enable Win32 long paths"; Windows 10 version 1607+/Windows 11).

Everything else (dependency versions, config format, output layout) is
identical to the Mac instructions above.

## Packaged app (EXE/DMG)

This repository now includes a packaged-app wrapper so the pipeline can be
distributed to lab users without installing Python or any dependencies.

- **Windows:** portable app bundle with `COLOC Pipeline.exe` launcher
- **macOS:** DMG builds for Apple Silicon and Intel
- **GUI scope:** select DATA/results folders, choose MOC-only vs full analysis,
  optionally restrict to one assay, run with a live progress bar/log, then open
  `00_RESULTS/` (and the viewer for `--runFull` runs)

### End-user usage

Quick start (Windows):

1. Download `COLOC-Pipeline-<version>-win64-portable.zip`.
2. Unzip it.
3. Open the unzipped folder and run `COLOC Pipeline.exe`.
4. Keep `COLOC Pipeline.exe` and the `_internal/` folder together in that same folder.
5. In the app, choose your DATA folder and results folder, then click **Run analysis**.

Quick start (macOS):

1. Download the DMG for your Mac:
  - Apple Silicon: `COLOC-Pipeline-<version>-macos-arm64.dmg`
  - Intel: `COLOC-Pipeline-<version>-macos-x86_64.dmg`
2. Open the DMG and drag **COLOC Pipeline.app** into **Applications**.
3. Launch **COLOC Pipeline.app**, choose your DATA/results folders, then click **Run analysis**.

Run options in the app:

1. **MOC-only** (default): fastest path to colocalization outputs.
2. **Full analysis + viewer**: runs all steps and builds the local viewer assets.

The app drives the exact same step scripts (`run.py` -> `step1`..`step4`) and
writes the same run-folder structure described in [Outputs](#outputs).

### Security prompts (unsigned builds)

These packaged builds are currently unsigned.

- **Windows SmartScreen:** use "More info" -> "Run anyway" on first launch.
- **macOS Gatekeeper:** right-click app -> "Open" on first launch.

### Distributed artifacts

- **Windows portable:** `COLOC-Pipeline-<version>-win64-portable.zip`
  containing `COLOC Pipeline.exe` and `_internal/` (keep both in the same folder).
- **macOS portable:** `COLOC-Pipeline-<version>-macos-arm64.dmg` and
  `COLOC-Pipeline-<version>-macos-x86_64.dmg`.

### Files added for packaging/build

- `app_entry.py`: frozen-app entry point (multiprocessing bootstrap + script dispatch)
- `gui_app.py`: minimal tkinter front end
- `coloc.spec`: PyInstaller spec
- `requirements-build.txt`: build-only tools (`pyinstaller`, `pytest`, `ruff`)
- `installer/`: icon generator, icons, lab quick-start note
- `.github/workflows/build.yml`: CI matrix build (Windows + macOS arm64/x86_64)
- `verify_frozen_equivalence.py`: frozen-vs-source numeric equivalence gate

### Developer build flow

Local Windows build:

```bash
python -m pip install -r requirements.txt -r requirements-build.txt
python installer/make_icons.py
pyinstaller coloc.spec --noconfirm --clean
dist/COLOC\ Pipeline/COLOC\ Pipeline.exe --smoke-test
```

CI/release build:

- Tag a release (`v*`)
- GitHub Actions (`.github/workflows/build.yml`) runs tests, builds artifacts,
  smoke-tests the frozen app, and publishes:
  - Windows portable ZIP (with `COLOC Pipeline.exe` launcher)
  - macOS DMG (Apple Silicon)
  - macOS DMG (Intel)

## Dependencies, versions, and citations

Versions below are pinned in `requirements.txt` / `environment.yml` to exactly what
was installed and used to produce the results in this repository. This block is
written to be pasted directly into a paper's Methods/Software section.

**Core scientific/algorithmic libraries:**

- **NumPy** 2.3.5: Harris, C.R., Millman, K.J., van der Walt, S.J. et al. Array
  programming with NumPy. *Nature* 585, 357–362 (2020).
  https://doi.org/10.1038/s41586-020-2649-2
- **SciPy** 1.16.3: Virtanen, P., Gommers, R., Oliphant, T.E. et al. SciPy 1.0:
  fundamental algorithms for scientific computing in Python. *Nature Methods* 17,
  261–272 (2020). https://doi.org/10.1038/s41592-019-0686-2
- **scikit-image** 0.26.0: van der Walt, S., Schönberger, J.L., Nunez-Iglesias, J.,
  Boulogne, F., Warner, J.D., Yager, N., Gouillart, E., Yu, T. & the scikit-image
  contributors. scikit-image: image processing in Python. *PeerJ* 2:e453 (2014).
  https://doi.org/10.7717/peerj.453
- **pandas** 2.3.3: McKinney, W. Data structures for statistical computing in Python.
  *Proceedings of the 9th Python in Science Conference*, 56–61 (2010).
  https://doi.org/10.25080/Majora-92bf1922-00a
- **Matplotlib** 3.10.7: Hunter, J.D. Matplotlib: a 2D graphics environment.
  *Computing in Science & Engineering* 9(3), 90–95 (2007).
  https://doi.org/10.1109/MCSE.2007.55
- **tifffile** 2026.6.1: Gohlke, C. tifffile [software]. Zenodo (concept DOI, covers
  all versions). https://doi.org/10.5281/zenodo.6795860

**cellpose and torch (PyTorch) were REMOVED 2026-07-17** along with the whole
algorithmic nucleus-segmentation step. Step 1 no longer runs Cellpose or any other
segmentation algorithm; it extracts the experimenter's own hand-drawn nucleus
outlines instead. Neither package is a dependency of this pipeline anymore.

**Supporting/infrastructure libraries** (versions pinned; no primary research
citation, cited here as software):

- **openpyxl** 3.1.5: Gazoni, E., Clark, C. et al. openpyxl [software].
  https://openpyxl.readthedocs.io/
- **PyYAML** 6.0.3, **tqdm** 4.67.1, **imageio** 2.37.3, **pillow** 12.0.0: utility
  libraries (config parsing, progress bars, image I/O); versions listed for
  reproducibility, not independently cited.
- **matplotlib-scalebar** 0.9.0, added 2026-07-21 for
  `build_representative_panels.py`'s scale bars (Pinard, P. matplotlib-scalebar
  [software]. https://github.com/ppinard/matplotlib-scalebar).

**We removed pzfx and lxml 2026-08-07** along with the whole GraphPad Prism
export subsystem (`pipeline/prism_export.py`, `pipeline/prism_native_export.py`,
`prism_template/`). Neither package is a dependency of this pipeline anymore.
Every quantitative output now lives in the Excel workbook and, under
`--runFull`, the PNG/SVG graphs.

## Pipeline steps

Confocal images are single Z-slice, already-deconvolved OME-TIFFs (`uint16`,
3 channels: DAPI, GFP-tagged AR-V7, red-channel partner; channel order fixed and read from
`config.yaml`, not inferred; field size fail-checked per image, must be
square and within a plausible range, but not pinned to one fixed size, since
different images in the same dataset can be genuine scans at different
fields of view). The isotropic XY pixel size is read from each file's
own OME-XML `PhysicalSizeX` metadata where present, falling back to a
`config.yaml` constant otherwise; this is the sole source for every physical-unit
(µm², µm) conversion downstream.

### Step 1: Selected nuclei

**We don't segment or QC nuclei ourselves.** Step 1 extracts exactly the nuclei
selected by drawing a red outline in cellSens. That selection IS the quality
control, already made by a human.

**Canonical input:** `DATA/<assay>/rep<N>/REF GOOD NUC/` (see [Multi-assay data
layout](#multi-assay-data-layout)), a DAPI+merge background with the red outline
around the nucleus/nuclei selected. Chosen as canonical over either foci-quant
export's own outline because its multi-channel background is much less likely to
produce the colour-threshold contamination a single raw-channel background can
(see [Step 2](#step-2--cellsens-foci-ingest) below for why this
matters).

Each red outline is recovered by the same colour-segmentation + two-pass
close/fill/size-filter algorithm used throughout this pipeline for red outlines
(`outline_min_r`/`max_g`/`max_b`, `outline_close_radius_px`,
`nucleus_min_area_um2`/`max_area_um2`, `foci_params.yaml`'s `nucleus_roi` block).
A field can have more than one outlined nucleus; every nucleus-sized filled region
is kept and written into one dense label mask
(`step1_nuclei/masks/{sample_id}_selected.tif`), the same label-mask convention
every downstream step expects, regardless of where the nuclei came from.

**Cross-check (informational only, never blocks anything):** Step 1 also extracts
the same image's nucleus outline from both foci-quant exports (their own
independently-drawn red ROI, when present) and logs a disagreement if it doesn't
reasonably overlap (`cross_check_min_overlap`) a REF GOOD NUC nucleus. REF GOOD
NUC's own outline is always what gets analyzed.

**Writes `step1_nuclei/sample_manifest.csv`** (`sample_id`, `assay`, `replicate`,
`treatment`, `image_num`, `tiff_path`, `green_path`, `red_path`, `ref_nuc_path`), the one discovery record every later step (2, 3, `validate_cellsens_ingest.py`,
`render.py`) reads instead of re-walking `DATA/` itself, so an assay's raw/overlay
paths are only ever discovered once per run.

### Step 2: foci source (cellSens ingest, our own detection, or both)

Each channel's foci can come from either of two independent sources, selected
per channel by `config.yaml`'s `foci_source.gfp` / `foci_source.partner`
(`"cellsens"` / `"detected"` / `"both"`, default `"cellsens"` for both
channels, nothing changes unless this is set). `pipeline/foci_source.py`
resolves the config into the list of `(gfp_source, partner_source)`
combinations Step 2 actually runs, one unlabeled combination in the default
case (every output path identical to before this feature existed), up to four
when both channels are `"both"`. Colocalization (Step 3) and the randomization
null test (Step 3b) then run once per combination Step 2 produced, each
writing to its own `step2_foci[_<label>]/`, `step3_coloc[_<label>]/`,
`step3_randomization[_<label>]/`, `step4_summary[_<label>]/`, and
`panels[_<label>]/`, never mixing sources within one measurement. The viewer
(below) gets a foci-source toggle wherever more than one combination exists,
so cellSens's foci and our own detected foci can be compared side by side, for
the same nucleus, over the same raw channel.

#### cellSens ingest (`"cellsens"`)

Ingests cellSens's own GFP and red-channel-partner foci detection for each of Step
1's selected nuclei. This code's job is the nucleus selection (Step 1) and the
colocalization measurement (Step 3), not deciding what counts as a focus.

**Inputs**: one exported overlay PNG per image per channel, aligned 1:1 to the raw
TIFF field (paths read from Step 1's `sample_manifest.csv`):
- `GREEN FOCI QUANT/`, GFP foci marked **purple**, analyzed nucleus outlined **red**.
- `RED FOCI QUANT/`, the assay's partner foci marked **cyan**, analyzed nucleus
  outlined **red**.

We only have the rendered overlays, not vector ROIs, so the foci are recovered by
colour segmentation (thresholds in `foci_params.yaml`, independent `gfp`/`partner`
blocks):

1. **Foci**: purple/cyan pixels (`foci_min_val`/`foci_min_diff`), labeled, then
   EACH focus closed (`max_gap_close_px`) and hole-filled independently, in a crop
   containing only that focus's own raw pixels, so two nearby foci can never merge
   during this step, however close together they are. This matters because larger
   foci are often hollow rings in the export (cellSens marks the rim, not the
   centre), left as-is, a ring's "area" and "which pixels count as this focus" are
   both wrong for the overlap math. Every ingest run logs how many foci per image
   had a hole filled and the total area added, so an unexpectedly large number is
   visible without opening a single image. Applies identically to both GFP and the
   red-channel partner.
2. **Assignment**: direct lookup: a focus belongs to whichever of Step 1's
   selected nuclei its centroid pixel falls inside (dropped if none). There is no
   nucleus-matching step, Step 1's own selected-nucleus mask IS the nucleus
   source, so there's nothing to reconcile it against. A nucleus with zero foci in
   a channel gets a real, meaningful zero (both mask files are still written), not
   a skip.

**Missing exports are logged and skipped, never fabricated.** An image missing
either its green or red overlay produces zero rows for that image, and
colocalization only ever runs on the intersection of images with both exports. An
overlay that fails the overlay/raw-TIFF alignment check (see
[Overview](#overview)) is skipped the same way, logged as an ERROR line.

**Per-focus intensity (`mean_intensity`, `integrated_intensity` in
`foci_properties.csv`) is read from the raw TIFF, at the exact pixel coordinates of
the mask just extracted from the overlay**: `io_utils.raw_channel_crop()` supplies
that intensity array; `pipeline/foci.py::foci_properties()` is what pairs it with
the mask. The overlay's own purple/cyan pixel colours never feed into these
numbers, only into deciding which pixels belong to a focus. `foci_properties.csv`'s
`channel` column is always `gfp`/`partner` (schema-stable across assays); a
`red_channel_label` column names the actual assay (MED1/RNAPOLII/PLA) for that run.

**Validation before scaling:** `validate_cellsens_ingest.py` renders our extracted
(hole-filled) foci over the raw TIFF, next to cellSens's own original overlay, for
the representative subset by default. Run it and inspect the output after
changing anything in `foci_params.yaml`'s ingest blocks, before re-running
`step2_ingest_foci.py` on the full dataset. It calls the exact same
`pipeline.cellsens_ingest.ingest_foci_for_nuclei` function the real step uses, so
the preview can't drift from what a real run would produce.

### Step 3: Colocalization

Computed only between each nucleus's ingested GFP and red-channel-partner foci, never whole-channel or whole-nucleus intensity. Two definitions, both directions
(exact formulas and docstrings in `pipeline/colocalization.py`, unit-tested
against a hand-worked synthetic example in `tests/test_colocalization_geometry.py`):

- **Object-based overlap**: for a focus, the fraction of its own area covered by
  the union of all foci in the other channel; counts as colocalized if that
  fraction clears `overlap_fraction_threshold` (default 0.3). Reported as counts
  and fractions in both directions, plus an area-overlap fraction.
- **Masked-pixel Manders M1/M2 + Pearson's r**: restricted entirely to the union
  of both channels' foci pixels within the nucleus (background and non-foci
  nucleoplasm excluded). M1 = GFP intensity at pixels in both GFP and partner foci,
  divided by total GFP intensity within GFP foci; M2 is the symmetric
  partner-referenced version. Pearson's r is computed over every pixel belonging to
  a focus in either channel. The GFP/partner intensity arrays passed into this
  calculation are `io_utils.raw_channel_crop()` crops of the raw TIFF. The
  overlay PNGs are not read again at this step at all, only the foci mask files
  Step 2 already wrote from them.

`colocalization_per_nucleus.csv` also carries `nucleus_area_um2` (Step 1's
selected-nucleus region area) and `red_channel_label` (this run's assay, e.g.
"MED1") alongside every coloc metric. Every column name besides that one label
stays identical across all three assays, so the same downstream Excel workbook
build works unchanged regardless of which assay produced the file.

**Interpretive note on masked-pixel Pearson's r:** because it is computed only
over the union of foci pixels (a sparse subset of the nucleus), it behaves
differently from a whole-nucleus correlation. Where the two channels' foci barely
overlap spatially, r is mechanically pulled negative (GFP-only foci pixels have
near-zero partner signal and vice versa). This is an expected property of the
metric under low object-level overlap, not necessarily evidence of true
anti-colocalization. This caveat is based on a registration-artifact check
performed on the original MED1 dataset.

### Step 3b: Randomization null test

`step3_randomization.py`, optional, runs after Step 3, on top of a completed
run. Raw overlap (object-based, M1/M2, MOC) doesn't say whether the observed
value exceeds what chance placement alone would produce, especially since GFP
foci greatly outnumber the red-channel partner's in this dataset. This step
builds a per-nucleus Monte Carlo null distribution and reports a z-score, an
empirical p-value, and an enrichment ratio for the chance-corrected readouts.
Method reference: `randomization-foci-colocalization.pdf` (Monte Carlo
recommendation for finite-size condensates).

**Two fixed, non-negotiable constraints:** the red-channel-partner foci are
never moved (the fixed reference); only GFP foci are randomized.

**Object mode (default).** Each GFP focus is translated as a rigid whole, same
pixel footprint, same shape/area, only its position inside the nucleus mask
changes, repeated `randomization.n_randomizations` times (default 10000, the
top of `randomization-foci-colocalization.pdf`'s recommended 1,000-10,000
range; the result is reproducible from `randomization.seed`). The set of positions a focus
can validly land at (every placement keeping its entire footprint inside the
nucleus mask) is solved once per focus via FFT cross-correlation, not by
retrying random placements until one fits, so cost doesn't blow up with the
number of draws. A faster **centroid mode** (point resampling, following the
PDF's own worked example) is available via `randomization.mode: centroid`, at
the cost of not carrying focus shape/intensity (drives `centroid_overlap` and
the NN readout only, not `object_overlap`/MOC).

**Randomized GFP foci don't overlap each other (`randomization.reject_object_overlap:
true`, on by default in object mode).** AR-V7/MED1 condensates don't stack on the
same spot, so the null distribution shouldn't let two randomized foci land on
top of one another either. Within each draw, every focus (placed in a random
per-draw order, `rng.permutation`, so no focus index is systematically
favored) first tries up to `randomization.max_overlap_retries` (default 50)
random valid origins, cheap, and normally enough, since most placements are
free when the nucleus isn't crowded. Only if all of those collide with an
already-placed focus does it fall back to an exhaustive scan of every
remaining valid origin for one that's genuinely free
(`pipeline/randomization.py::_free_origins`). This finds a legal spot
whenever one exists, rather than occasionally missing a rare free spot the
way a fixed-attempt retry limit alone could. A focus is placed on top of
another (a **forced overlap**, always counted, never dropped from the draw)
only when that exhaustive scan finds nothing free, a genuine "this nucleus
is too crowded to fit every focus without overlap" case (total GFP focus area
can approach nucleus area in a dense nucleus, where a fully non-overlapping
arrangement is mathematically impossible). Turning this off
(`reject_object_overlap: false`) restores the pre-mutual-exclusion behavior
(independent placement, foci may freely overlap).

Forced overlaps are reported per nucleus in
`randomization_per_nucleus.csv`, never silently absorbed:
- `n_forced_overlaps`, total forced-overlap events across all
  `n_randomizations` draws (a draw where 3 foci each needed forcing counts 3).
- `n_draws_with_forced_overlap` / `frac_draws_with_forced_overlap`, how many
  (and what fraction) of draws needed *any* forced overlap.
- `mean_forced_overlaps_per_draw`, `n_forced_overlaps / n_randomizations`.
- `forced_overlap_flag`, `true` when `frac_draws_with_forced_overlap` exceeds
  `randomization.forced_overlap_flag_threshold` (default 0.05, i.e. more than
  5% of draws needed forcing), purely informational, does not blank any
  other column, just flags nuclei where the non-overlap assumption couldn't
  be fully honored so you can judge those results accordingly. The run log
  also prints a per-run forced-overlap summary (how many nuclei were
  flagged, and the overall fraction of draws needing a forced overlap) once
  `step3_randomization.py` finishes.

Enabling mutual exclusion shifts **MOC** slightly versus a pre-mutual-exclusion
run: overlapping randomized GFP foci used to silently overwrite each other's
intensity in the per-draw reconstructed field (`g_prime`); with overlap
forbidden (or only rarely forced), that overwriting mostly stops happening, so
the randomized-draw MOC null distribution, and therefore its mean/enrichment, shifts slightly. **Object overlap** (the fraction-of-foci-colocalized
readout) is expected to stay essentially unchanged, since it's evaluated
per-focus against the fixed partner mask regardless of whether that focus
happens to sit on another GFP focus. Everything else is unchanged: red stays
fixed, GFP focus shape/size/intensity are preserved, the object-overlap and
MOC formulas themselves are untouched, and seeding/reproducibility (identical
result at 1 worker or many) is preserved. Mutual exclusion adds real cost
(the retry/exhaustive-search machinery above) but no non-determinism.

One randomization pass scores five things together from the same draws:
- **Object overlap**: the same fraction-of-foci-colocalized definition as Step
  3, recomputed on each draw's randomized GFP placement.
- **Manders' Overlap Coefficient (MOC)**: `sum(Gi*Ri) / sqrt(sum(Gi^2) *
  sum(Ri^2))`, no mean subtraction (the cellSens "R = Overlap Coefficient"
  quantity, distinct from Pearson's r and from M1/M2); each moved focus carries
  its own raw-TIFF intensity values to its new location.
- **Manders' M1 and M2 (object-translation null)**: the same masked-pixel
  M1/M2 definitions as Step 3's observed values
  (`pipeline.colocalization.masked_pixel_manders_pearson`), but evaluated on
  each draw's moved-GFP arrangement: `M1(draw) = sum(GFP intensity at
  [moved-GFP-mask AND red-mask]) / sum(GFP intensity at [moved-GFP-mask])`;
  `M2(draw)` is the symmetric red-referenced ratio. This is a DIFFERENT null
  from Costes' M1 below (object-translation moves the foci; Costes scrambles
  intensity in place), reported as separate `m1_object_*`/`m2_object_*`
  columns, never confused with `M1_costes_*`/`M2_costes_*`.
- **Red-to-green nearest-neighbour distance**: mean distance and the fraction
  of red foci within `randomization.nn_threshold` (µm) of the nearest GFP
  focus, referenced from the red foci (`cKDTree(green).query(red)`, matching
  the PDF's own example). Green-to-red and red-to-red nearest-neighbour
  distances are also reported, as descriptive values with no null test.

For each null-tested quantity: `z = (observed - null_mean) / null_sd`;
empirical `p = (#[draws >= observed] + 1) / (N + 1)` and `enrichment =
observed / null_mean` for a metric where higher means more colocalized
(object overlap, MOC, M1, M2, NN-within-threshold fraction), both flip
direction for the NN mean distance, where lower means more colocalized (`p`
counts draws `<= observed`; `enrichment = null_mean / observed`), so
`enrichment > 1` always reads as "more colocalized than chance" either way.

**Costes' randomization**: a complementary test scoped to the intensity
metrics (addresses "isn't this just because GFP is everywhere" when GFP is far
denser than the partner channel). The GFP intensity field is scrambled in
`randomization.costes_block_px`-sized blocks (each block keeps its own local
pixel arrangement, roughly the size of the optical PSF, only its position
changes) and Pearson's r / M1 / M2 are recomputed via the SAME masked-pixel
domain and formulas as Step 3's observed values, on each of `n_randomizations`
scrambles. Costes' own significance convention runs the opposite direction from
the empirical p-value above: `costes_p` = fraction of scrambled draws BELOW
the observed value, so `costes_p >= 0.95` (not a small value) signals a
significant excess over chance. M2 is reported for completeness but is
mathematically invariant under GFP-only scrambling in this pipeline's
formula (it depends only on partner-channel intensity at fixed mask positions). Pearson's r and M1 are the meaningful Costes readouts.

**Van Steensel cross-correlation function (CCF)**: a chromatic/registration
sanity check, not a colocalization statistic. GFP is shifted relative to the
fixed red channel across `randomization.ccf_shift_range` x-pixel offsets and
Pearson's r is computed at each shift. A peak at zero shift, falling off
roughly symmetrically, supports genuine colocalization; a peak offset from
zero suggests a chromatic/registration shift between channels rather than true
colocalization; a dip at zero suggests exclusion. Generated for every nucleus
this invocation processes (see below).

**CLI** mirrors `validate_cellsens_ingest.py`: with no flags, processes one
representative nucleus per (replicate, treatment) group, a fast preview,
used only to pick the default image subset (the same selection
`build_representative_panels.py` uses, reading Step 3's own
`colocalization_per_nucleus.csv`); `--sample-id` (repeatable) processes every
nucleus in specific image(s); `--all` processes every nucleus in the run.
Null-distribution histograms and CCF plots are generated for **every nucleus
this invocation actually processes**: matching the stats table 1:1, except
nuclei flagged `no_gfp_foci` / `no_partner_foci` / `no_foci_either_channel`,
where the null draws are degenerate and a plot would be empty/meaningless
rather than just unavailable:

```bash
# Representative subset (fast, ~1 nucleus per replicate x treatment):
python3 step3_randomization.py --run-dir "results/YYMMDD_HHMMSS"

# Every nucleus (materially slower, object mode + Costes together run in the
# tens of seconds per nucleus at n_randomizations=10000):
python3 step3_randomization.py --run-dir "results/YYMMDD_HHMMSS" --all
```

Output: `step3_randomization/randomization_per_nucleus.csv` (every null-tested
statistic, the observed M1/M2/MOC/Pearson, the descriptive NN distances, and
(object mode) the forced-overlap columns, `n_forced_overlaps`,
`n_draws_with_forced_overlap`, `frac_draws_with_forced_overlap`,
`mean_forced_overlaps_per_draw`, `forced_overlap_flag`, one row per nucleus
processed), `histograms/*_null_hist.png` (observed value marked against its
chance distribution), `ccf/*_van_steensel_ccf.png`, see
[Configuration](#configuration) for every `randomization.*` knob.

**Nucleus coverage, every eligible nucleus, no silent skips.** With `--all`
(or `--sample-id`), every nucleus in Step 1's own selected-nucleus label mask
gets exactly one row in `randomization_per_nucleus.csv`, a real result, or
an explicit `foci_flag` explaining why not. There is no code path that drops
a nucleus without a row and a logged reason:

| `foci_flag` | Meaning | Null-comparison columns (`*_z`/`*_p`/`*_enrichment`/`*_null_mean`/`*_null_sd`, incl. Costes) |
|---|---|---|
| `ok` | Both channels have `>= randomization.low_n_foci_threshold` (default 5) GFP foci and `>0` partner foci | Real, usable |
| `low_n_gfp_foci` | `1..(threshold-1)` GFP foci, `>0` partner foci | Real, but judge reliability yourself, a coarser null distribution |
| `no_gfp_foci` | 0 GFP foci | Forced NaN |
| `no_partner_foci` | 0 partner foci | Forced NaN |
| `no_foci_either_channel` | 0 in both channels | Forced NaN |
| `missing_step2_masks` | This nucleus's image was skipped upstream at Step 2 (missing/misaligned overlay export, see Step 2's own log lines) | Forced NaN |
| `error` | An exception during this nucleus's randomization, logged with the nucleus id and the exception, run continues | Forced NaN |

The raw **observed** diagnostic values (`M1`, `M2`, `moc_observed`,
`pearson_r`, etc.) are kept even when a flag forces the null-comparison
columns to NaN, e.g. with 0 partner foci, `moc_observed` is still a real
(if scientifically meaningless, it's correlating GFP against that channel's
raw background noise) number; only the "is this above chance" comparison is
nulled, so a degenerate result can never be silently pooled into real
biological results downstream (Step 4/combined graphs already drop NaN via
`.dropna()`). Histograms/CCF plots are skipped for the no-foci flags (the
null draws are degenerate there, an empty/misleading plot, not just
unavailable).

Every run prints and logs a **coverage table** (per replicate × treatment:
total nuclei, and how many fall into each `foci_flag`) plus a hard
reconciliation check, `Step 1's selected-nucleus count == rows written`, that logs a `WARNING` if they ever disagree (which would mean something is
still silently dropping nuclei, not one of the documented flags above).
`run.py`'s own final **Run summary** (the one thing everyone actually reads,
not a per-assay `run_log.txt` line nobody opens unless something already
looked wrong) repeats this same check explicitly per assay, `"N Step 1
nuclei == N randomized+flagged, nothing missing"`, or a loud `***
COVERAGE MISMATCH ***` line naming exactly how many nuclei are unaccounted
for, right below that assay's own coverage table. Checkpointing
(`_partial/<sample_id>.csv`) is schema-aware: a partial written before this
coverage/flag system existed is detected (no `foci_flag` column) and
automatically re-dispatched rather than silently merged in.

> **Every `step3_randomization.py` invocation overwrites the CSV with only
> the images IT was given, `--sample-id` included, not just the bare
> default.** `randomization_per_nucleus.csv` is always written fresh from
> whatever `sample_ids` that one invocation resolved to (checkpoints for
> already-processed images are still reused as rows, but any image outside
> the current invocation's own selection is simply absent from the output;
> there is no "merge with what was there before"). This means running the
> bare default (representative-subset preview) OR `--sample-id X --sample-id
> Y` against an already-complete run both silently shrink
> `randomization_per_nucleus.csv` down to just that invocation's images,
> discovered exactly this way while smoke-testing a code change against 2
> sample_ids on an otherwise-complete run. **`--all` is the only invocation
> that reliably produces the complete file** (and is cheap when checkpoints
> already cover most of the images, only ones without a valid checkpoint
> actually re-run). After any `--sample-id`-scoped invocation, always follow
> up with `--all` before treating the CSV as the full run's result.

**Randomization visualization (interactive).** The viewer has a
single **Step 4, Randomization** tab (`randomization_viz` in the manifest, one page, not split across two), laid out as three top-aligned columns for
one selected nucleus at a time, an Apple-esque, one-idea-per-region,
generous-whitespace layout instead of a single long scroll: **left** the real
DAPI/GFP/partner/merge microscopy crops stacked vertically; **middle**, with
the most room, the animated stage plus its Observed/Random/Play/scrub
controls; **right** a single null-distribution histogram panel with a
segmented control to swap which of the six null-tested metrics it (and the
hero stats below it) shows, then the Van Steensel CCF plot and Costes'
readout. Narrower windows stack the same three sections top-to-bottom in the
same left-middle-right order instead of losing any of them. Reachable from
the step dropdown alongside Steps 1-3, with the SAME per-nucleus coverage as
those steps, every nucleus Step 1 selected is listed and steppable (sidebar
click, W/S, arrows), not just a preview handful, so any cell's own
randomization is one click away.
Most nuclei have a real animation (`randomization.viz.nuclei: all`, the
default, see below); a nucleus that genuinely can't be randomized shows a
single prominent, plain-language reason instead of a page full of blank
placeholder dashes, read straight from that nucleus's own `foci_flag`: "No randomization, 0 GFP foci detected in this nucleus (MED1 foci = 6)" for `no_gfp_foci` /
`no_partner_foci` (randomization needs foci in BOTH channels, a real,
correct zero in one is enough on its own to make it untestable), or "No foci
data, Step 2 masks are missing for this nucleus..." for
`missing_step2_masks` (that nucleus's image was skipped upstream at Step 2
entirely, most often a missing cellSens overlay export for that specific
image; see Step 2's own log lines). A nucleus flagged `low_n_gfp_foci` is
NOT treated as a no-data case. It still gets a full real result (only the
three genuine no-foci flags blank the null-comparison columns; see the table
below), instead it shows the complete page with a standalone amber caution
banner above it ("Randomization run, but very few GFP foci (n=2): interpret
with caution.") so the result is visible but its reliability caveat isn't
missable either. The animated stage and the static histograms/CCF degrade
independently, a nucleus with real stats but no filmstrip (e.g.
`randomization.viz.enabled: false` for that run) still shows the static
plots, just with a small note in place of the stage instead of losing the
whole page.

- **What it shows, live, for the selected nucleus (middle column):** an
  animated stage (SVG) with the nucleus outline, the fixed red/partner foci,
  and the GFP foci gliding between positions, each drawn with its own exact
  traced pixel footprint (`step3_randomization.py::_focus_local_shape`), not
  a uniform circle or radius approximation, so the shapes on screen match the
  real segmented foci exactly; only positions change between the observed
  frame and each randomized draw, matching the actual rigid-translation
  randomization model (a fixed shape traced once, centroid-relative, then
  every frame just translates it, see `write_filmstrip`'s `greenShapes`/
  `redFoci[].shape` payload). The glide itself is an explicit JS
  `requestAnimationFrame` tween (~500ms, eased) that computes and writes each
  focus's `transform` every frame, not a CSS `transition` on that SVG
  attribute, which Safari does not animate (only the CSS `transform`
  *property* animates there; a `transition` would silently jump instead of
  glide in Safari specifically). Respects `prefers-reduced-motion` (snaps
  straight to the final positions, no tween). A small minority of foci
  (real-data measured: low single-digit percent) have a pixel-level topology
  marching-squares can't trace as one closed loop without dilation (a
  diagonal-only pinch point), since dilating would inflate the very
  shape/area this feature exists to preserve exactly, that focus is drawn
  instead as a small, visibly distinct neutral square (`RV_SHAPE_FALLBACK` in
  `viewer/index.html`) rather than a wrong or approximated shape; logged
  per-focus in the run log when it happens.

  The live "X% of GFP foci overlap a `<red_label>` focus" readout sits
  directly under the stage, next to what it's describing. **Observed
  (real)** (the true, unshuffled arrangement) is shown by default;
  **Random draw** scrubs or auto-plays through sampled null draws, with
  overlapping GFP foci lighting up warm-yellow (a smooth colour transition
  on arrival, not an instant snap). The **Observed (real)** / **Random
  draw** toggle, ▶ Play, the scrub slider, and the frame label sit in their
  own control bar at the very BOTTOM of the whole page, below the image
  figures and the animation/histogram columns, not pinned inside the middle
  column, so the page reads top to bottom as metrics/verdict, image
  figures, animation/histograms, then controls last.
- **Right column, one histogram, a segmented metric-swap control:** a single
  null-distribution panel instead of a fixed small-multiples grid, with a
  segmented control (MOC / Object overlap / M1 / M2 / NN mean distance / NN
  within-threshold) above it. **MOC is the default/primary metric** shown
  when a nucleus is first opened (falls back to whatever IS available for
  the rare nucleus with no MOC asset; a prior choice saved in `localStorage`
  is always honored over the default). **Object overlap** draws the
  *complete* null distribution live (all `randomization.n_randomizations`
  draws, not just the sampled/animated ones) as a bar chart with the
  observed value marked and its tail shaded by significance (green = `p <
  stats.alpha`, muted otherwise), a small marker tracking the
  currently-shown stage draw's position in that distribution as you
  play/scrub, the stage's own live per-draw readout always narrates object
  overlap specifically (the filmstrip only ever captured that metric's
  per-draw value, not MOC's), independent of which metric the histogram is
  currently showing; every other metric shows step3_randomization.py's own
  pre-rendered null-histogram PNG (already has the observed-value marker
  baked in). Selecting a metric also updates the plain-language hero stats
  below it to that metric, enrichment phrased as
  "N.N× more/less colocalized than chance" (already direction-corrected at
  the source for the one metric, NN mean distance, where lower is better, see `pipeline/randomization.py::_null_stats`), z-score, "more extreme than
  N of N random shuffles", and a one-sentence significance verdict, with a
  collapsed "How this works" explainer below. The choice persists across
  nuclei (`localStorage`); hero stats read straight from
  `randomization_per_nucleus.csv`'s own enrichment/z/p columns for every
  metric (`render.py`'s `NULL_TEST_METRIC_COLS`), so they're available even
  for a nucleus whose filmstrip animation is missing. Respects
  `prefers-reduced-motion` (skips the eased count-up, jumps straight to final
  values).
- **Outline integrity, checked, not assumed:** the nucleus outline is the
  actual boundary of the SAME mask used for randomization placement
  (`step3_randomization.py::_polygon_from_mask`), padded 2px, closed, and
  dilated by one 3x3 iteration before contour tracing, `skimage.measure.find_contours`
  cannot trace a single closed loop through a mask that touches the crop's
  own border (which every bbox-cropped nucleus mask always does by
  construction), and fragments into disjoint pieces instead; the pad+close
  pair removes that ambiguity. A nucleus whose outline still fails a
  completeness check (reaching all 4 edges of its own bbox, as a bbox-cropped
  mask always must) is flagged rather than drawn broken, a red "Nucleus
  outline check failed for this cell" note above the stage, `outlineOk:
  false` in the filmstrip data. Rendering-only: never touches the actual
  placement mask, which was already correct. The same "always a single closed loop" guarantee
  also covers `render.py`'s own, separate outline-drawing path
  (`_closed_boundary`, a binary-closing + pad + `find_boundaries(mode="inner")`
  combination) used everywhere else a nucleus outline is drawn, the
  ROI+foci schematic, full-field crop/foci panels, and the Step 1 selection
  overlay above.
- **Foci confinement, verified against real data, not just asserted:** a bug
  report claiming randomized foci render outside the nucleus triggered a
  direct audit of every observed + randomized focus centroid across a full
  run (3.1M points) against the TRUE nucleus mask (not the drawn outline), 0.0001% off-mask, fully explained by a non-convex shape's centroid-of-
  scattered-pixels geometry, not misplacement; `pipeline/randomization.py`'s
  `_valid_origins` (an FFT-verified exact per-pixel containment check) was
  already correct. The same audit against the *drawn* outline found a real,
  common (86% of nuclei) but tiny (0.03% of points) rendering gap, fixed by
  the dilation above. `write_filmstrip` now also computes a per-nucleus
  **`fociConfinementOk`** flag (`_frames_inside_outline`): every observed and
  randomized centroid checked against the final drawn polygon, so any future
  regression in the outline tracer that reopens a real gap is caught and
  flagged in the viewer ("Foci confinement check failed for this cell...")
  instead of silently rendering foci past the line. The before/after
  enrichment/p-value comparison was unchanged, since only the drawing changed.
- **G / R channel toggle:** same idea as the ROI+foci tile above but for the
  live stage, off by default (clean dot/outline schematic first), toggling
  G and/or R dims the real GFP/partner crop in behind the dots so the
  randomization can be checked against actual signal without losing the
  animation. Registered pixel-for-pixel with the dots and outline: the image
  is embedded at native crop resolution (no letterbox/resize) directly in the
  filmstrip's own `.js` payload (`gfpImage`/`redImage`, base64 PNG), sharing
  the exact SVG `viewBox` the dots and outline already use, `render.py`'s
  separate 360×360-letterboxed panel convention is a different coordinate
  frame and can't be reused here. Persisted separately from every other
  channel toggle in the viewer (its own localStorage key).
- **Reproducibility, exactly:** the animated frames are read directly out of
  the SAME per-draw loop that computes the null distribution
  (`run_object_mode_draws`'s `frame_stride`, see
  `pipeline/randomization.py::FilmstripFrame`), not a second randomization
  pass, so a shown frame's positions and its displayed overlap value are
  guaranteed to correspond to each other and to the matching entry in the
  full null array, verified directly against `randomization_per_nucleus.csv`
  for real nuclei (a dense 207-focus nucleus, a moderately-enriched
  not-significant one, and a below-chance not-significant one) as part of
  building this feature.
- **Config** (`randomization.viz` in `config.yaml`): `enabled` (default
  `true`; object mode only, centroid mode has no per-focus shapes to
  animate); `stride` (default `100`, capture every Nth draw as a frame, so
  10000 draws -> 100 frames; lower = smoother scrubbing and a larger
  filmstrip file. This is also the size/frame-count knob if the run
  folder's filmstrip total gets too large); `nuclei`, `"all"` (default,
  every nucleus with a real object-mode result gets a filmstrip, so any cell
  in the viewer has its own animation) or `"representative"` (only the
  one-nucleus-per-replicate×treatment-group subset, a much smaller/faster
  build, useful for a quick preview before committing to a full `--all`
  run).
- **Output:** `step3_randomization/filmstrips/<sample_id>_n<id>_filmstrip.js`, one small file per animated nucleus, written only when
  `randomization.viz.enabled` and that nucleus is in scope per `viz.nuclei`.
  Loaded the same file://-safe way `manifest.js` is (a plain `<script src>`
  tag setting `window.__FILMSTRIPS[stem] = {...}`, never `fetch`/JSON), lazily, only when that nucleus's Randomization tab is actually opened, so it
  costs nothing for runs that never visit it. Purely a viewer/UX feature:
  never changes any stats/CSV column, and `randomization.viz.enabled: false`
  costs nothing extra either.

### Step 4: Statistics and aggregation

We aggregate per-nucleus colocalization metrics to per-image (mean across
nuclei in that image) and per-group (replicate × treatment) levels, the
latter computed two ways, nucleus-pooled and image-averaged-first, to avoid
pseudoreplication (multiple nuclei from the same image are not independent
observations). Which (replicate, treatment) groups exist is discovered from
the data itself, never assumed, an assay can have any number of replicates.
We compare VEH vs. DHT within each replicate separately (never pooled across
replicates) using Welch's t-test (`scipy.stats.ttest_ind`, `equal_var=False`)
on image-level means. With few replicates this is explicitly exploratory,
not a definitive test.

We write `step4_summary/<assay>_colocalization_summary.xlsx`: three sheets in
total, in this order, every cell a plain value, never a formula. The first,
**MOC random vs observed**, is the exact per-nucleus values plotted on
`moc_obs_vs_random_VEH.png` and `moc_obs_vs_random_DHT.png` (see below), one
table for both figures, a plain four-column table, `VEH random`/`VEH
observed`/`DHT random`/`DHT observed`, one nucleus per row, replicates
combined. Row *i* of a treatment's random and observed columns is always the
same nucleus; we read both the sheet and the figures through the same
pairing function so neither can drift apart from the other. It is values
only, no summary statistics, meant to paste straight into a grouped-bar
tool; nucleus identifiers live on Raw Data (Per Nucleus) instead. When
randomization has not been run for a condition, this sheet is still written,
still first, holding a one-line explanation in cell A1 rather than being
silently absent. The second sheet, **Raw Data (Per Nucleus)**, is every
per-nucleus measurement. The third, **VEH vs DHT Stats**, is n, mean, a
Welch's t-statistic, and a p-value per metric (`scipy.stats.ttest_ind`,
`equal_var=False`, comparing VEH vs DHT within each replicate, on
image-level mean values; chosen over Student's t because nothing here
justifies assuming equal variance between treatment groups a priori;
exploratory with few replicates, a starting point rather than a definitive
test); n and mean come from the exact same
`aggregate.welch_ttest_veh_vs_dht` call that produced the t-statistic and
p-value sitting next to them, all four pasted in as plain values. We used to
also write a README/methods sheet and formula-driven Per-Image Summary and
Per-Group Summary sheets (AVERAGEIF/AVERAGEIFS/COUNTIFS referencing the raw
data sheet); we removed all three, since the same aggregates the two
summary sheets carried are already written as CSVs (below) and nothing
downstream needed the workbook's own formula copies of them. One real loss:
the workbook no longer carries its own provenance, the seed, nucleus and
image counts, partner label, and group order the README sheet used to
state. The filename still carries the assay, and `run_log.txt` and
`config_used.yaml` in the run folder carry the rest, so the information is
not gone, only no longer travelling with the workbook if someone emails it
on its own. The `.csv` companions in the same folder (`per_image_summary.csv`,
`per_group_summary.csv`) are unaffected by any of this, computed via the
same Python path as everything else in this pipeline, written `utf-8-sig`
(a BOM) so Excel on Windows reads non-ASCII metric labels (µm, etc.)
correctly.

**MOC-only by default, two figures.** A default `python3 run.py` writes two
plots, both in `graphs/combined_replicates/`, each as a 300 dpi PNG and an
SVG, both carrying their statistical annotation:
`moc_obs_vs_random_VEH.png`/`moc_obs_vs_random_DHT.png`, that condition's MOC
values tested against their own randomized null (see [Step
3b](#step-3b-randomization-null-test)), one figure per treatment so VEH and
DHT sit side by side rather than sharing one crowded axes, the question of
whether the colocalization we see exceeds chance at all. Default mode already
runs the full Monte Carlo comparison, `step3_randomization.py --all`, so
these two figures cost nothing extra to compute; we are only choosing to plot
them. `moc.png`, the thesis-style combined-replicate VEH-vs-DHT bar chart
described below, is `--runFull` only now; a default run never writes it,
since the two random-vs-observed figures already carry the headline MOC
comparison. We write nothing else under `graphs/`, and we do not even create
`graphs/per_assay/`. `--runFull` restores every plot family this pipeline has
ever produced, for every metric, described in full below.

No figure carries a title, in either mode; a title baked into the image
gets in the way of anything that later goes into a figure panel, and the
filename already carries the identity (`MED1 moc_obs_vs_random_VEH.png`
after collection, see [Outputs and directory
layout](#outputs-and-directory-layout)). Axis labels stay. `moc.png` and the
two `moc_obs_vs_random_<treatment>.png` figures specifically also adopt the
published-figure look described just below (bare significance line, no
downward end ticks; `-DHT`/`+DHT` tick labels display-only, VEH and DHT are
unchanged everywhere they are actually stored); every other, `--runFull`-only
figure keeps its current look otherwise, VEH/DHT tick labels and end-ticked
brackets included.

MOC, M1, M2, and the overlap fractions are bounded to [0, 1] by their own
definition, so every figure for one of these (`moc.png`,
`moc_obs_vs_random_<treatment>.png`, and, under `--runFull`, `M1.png`,
`M2.png`, and the four overlap-fraction figures, both per-assay and
combined-replicate) fixes its y axis to that same [0, 1] range, ticks at
0.0/0.2/0.4/0.6/0.8/1.0, so every condition's own version of a figure is
directly comparable at a glance and the axis never silently rescales
between conditions. We never let this clip a real datapoint to force the
fit, though: before drawing, we check the true maximum about to be
plotted, dots included, not just bar tops, and if a run's own data
genuinely exceeds 1.0, that one figure autoscales instead and the run log
names the figure, the metric, and the value, rather than cutting the
point off silently. Every other metric, masked-pixel Pearson's r, the
randomization enrichment ratios and z-scores, and the raw
nearest-neighbour distance, was never bounded to begin with and always
autoscales, exactly as before.

Under `--runFull`, summary plots (one PNG+SVG pair per key metric, plus a
`_clean` PNG+SVG pair with the significance bracket stripped) show individual
nucleus values as jittered dots overlaid on a bar (mean ± SEM of per-image
means), matching a standard publication bar-chart-with-dots style; metric
labels name the actual replicate/red-channel-partner rather than a fixed
assay name. These live in `graphs/per_assay/`, see
[Representative panels and graph exports](#representative-panels-and-graph-exports).

A matching set of **combined-replicate plots** (all replicates pooled into
one VEH/DHT pair of columns) lives in `graphs/combined_replicates/`, styled
to match the lab's published/thesis figures: the control/first bar (VEH)
open white with a thin black outline, the treatment/second bar (DHT) the
pale GraphPad blue (`#AED1E6`), every nucleus its own plain black dot by
default, mean ± SEM error bars, clean left/bottom-only axes, no gridlines.
Dots are plain black rather than colour-coded by replicate to match that
look; set `plots.color_dots_by_replicate: true` in `config.yaml` to go back
to colour-coding dots by replicate (with its own legend) instead, useful for
a quick visual check of whether replicates agree. Every plot shows a
VEH-vs-DHT significance bracket (Welch's t-test, per-replicate on the
per-assay plots, pooled on the combined-replicate ones) with the standard
`ns`/`*`/`**`/`***`/`****` convention. The Y-axis starts at 0 for every
metric except masked-pixel Pearson's r, which can be genuinely negative
(see the interpretive note above on this) and is left auto-ranged so real
negative values are never clipped off the chart; MOC, M1, M2, and
the overlap fractions go further and fix the axis at exactly [0, 1] (see
above), unless a run's own data exceeds that range, in which case that one
figure autoscales instead. This is the plot family `moc.png` comes from,
`--runFull` only now; the two default-mode figures are described next.

If `step3_randomization/randomization_per_nucleus.csv` exists for this run
(see [Step 3b](#step-3b-randomization-null-test)), Step 4 also plots an
**observed-vs-randomized overlay**: that same nucleus's own chance
(null-mean) reference plotted on the LEFT and the observed value on the
RIGHT (control/chance always first, by lab convention), so the gap between
them is visible at a glance, with a paired t-test significance bracket per
group (observed vs. each nucleus's own null mean, "is this significantly
above chance?"). No VEH-vs-DHT comparison is drawn on these plots, that
comparison is what the other Step 4 plots above already show. In default
mode we build only the combined-replicate MOC version of this, split into
one figure per treatment, `moc_obs_vs_random_VEH.png` and
`moc_obs_vs_random_DHT.png`, using the same white/pale-blue Random/Observed
colours as above, each figure holding only that one treatment's own
random/observed pair rather than both treatments sharing one axes.
Splitting is driven by the treatments actually present in the data, never
a hard-coded VEH/DHT assumption; a third treatment would get its own
third file, named for its own raw treatment string.

These two figures use a narrower look of their own, every nucleus's own
dot on the bar's own centre x rather than jittered across it (several
nuclei sharing a similar value overlap into a solid stack of ink at
that column, which is the intended reading, not a defect), and no
legend of their own at all (see below). Their geometry is built from
the line profile exports' own handoff recipe now, the document those
exports were literally built from, rather than from numbers measured
off the finished files: `ax.set_box_aspect(1.30)` pins the axes box's
own height-to-width ratio, never a fixed inch size, and nothing here
reserves a margin by guessing at a label's size in advance. Bar width
and the gap between the two bars are fractions of the axes width
instead of inches for the same reason (0.2626 each, a 0.1229 gap
between them, a 0.1760 clear space on each side of the pair), the
axes' own physical size no longer being fixed; these are exactly what
the previous pass's inch values (0.470in bars, a 0.220in gap, 0.315in
end pads) already worked out to, so the bars keep the same shape.

Every stroke, font, and tick size is its own literal value too, taken
directly from the handoff rather than solved fresh against our own
content: the handoff expresses each as a base value times a scale
factor it solves so a panel's own canvas comes out 600 units tall, and
the line profile exports themselves solve to 3.0947; that is what is
held fixed here, not recomputed for us. Solving it fresh against our
own content lands about 7 per cent heavy, because our y-axis label is
longer than the line profiles' own "AU", which is the same kind of
mismatch every earlier pass ran into trying to reverse-engineer this
recipe from the outside rather than using it directly. The stroke
lands at 0.84pt, matching the line profile exports' own spine weight
almost exactly.

There is no fixed canvas size to overflow here, unlike every earlier
pass: the figure is saved cropped tightly to whatever was actually
drawn, not to a fixed inch box, so a longer y-axis label or a wider
tick label simply grows the saved frame rather than needing a
fallback font size. The one adjustment on top of a plain tight crop is
the x axis's own position: a plain crop puts our axis, which carries
only a short tick label and not the "Distance (pixel)" line the line
profile exports carry under theirs, noticeably higher up the frame
than theirs. The saved frame is extended downward instead so the x
axis lands at 0.8591 of the frame height, the line profile exports'
own measured fraction, keeping the two families' x axes aligned once
placed at the same height in the document. Because the crop is
content-dependent, the exact pixel dimensions of a saved MOC figure
now vary slightly with what is actually drawn (nucleus count, exactly
how many significance stars, the underlying data); the y-axis label is
consistently the widest single element by a wide margin, though, so
in practice the two treatments of a given condition still come out
pixel-identical to each other, which is asserted in code, not just
assumed.

The PNG and the SVG are this same figure rendered twice, at the line
profile exports' own PNG-to-SVG scale ratio: 198.48pt (their own PNG
canvas height in points) over 600 (their own SVG canvas height in
units). Every point-valued quantity (line weights, tick length,
capsize, font sizes, tick padding) is multiplied by that ratio for the
PNG, and dot size (an area, not a length) by its square, so the two
read as the same figure at two sizes, never two different figures; the
PNG's own values are written as a multiple of the SVG's own literals
in code, never their own separate numbers, so the two can never drift
apart. The figure's own physical size (not any point size, all of
which stay fixed) is solved iteratively, rendering to memory and
reading the resulting canvas height back, until it lands within 0.15pt
of 600 units, typically two passes.

Both files, and the shared legend's own two, have a transparent
background rather than a white one, figure and axes patches alike:
every one of these is placed directly over an Illustrator artboard,
never viewed on its own white canvas. The white Random bar and the
pale blue Observed bar stay opaque regardless, since those are the
bars' own explicit fill colours, not the canvas background a
transparent save clears. Every glyph in both SVGs is a vector outline,
not a live text element, matplotlib's own default already and stated
explicitly so that stays true regardless of a future matplotlib
version changing it.

The Random/Observed legend these two figures used to carry directly
now lives in its own file instead, `MOC legend.png`/`.svg` (see
[Outputs and directory layout](#outputs-and-directory-layout)), written
once for the whole run rather than once per condition, since it is
identical for MED1, RNAPOLII, and PLA, using the same absolute stroke
and text sizes as the two figures. Unlike those two, the legend needs
no frame extension of its own, a plain tight crop already being
correct, since it carries no x axis to align to the line profile
exports' own row. Removing it from the two figures also freed most of
their own former right margin: a legend eating a third of the figure's
own width meant the whole figure, plot and type included, had to
shrink to fit its column in the assembled document, out of proportion
with panels that carried no such tax.
`--runFull`'s own copies of these same two filenames are unaffected,
still the wider, jittered, 300dpi, legend-inside, opaque-white,
fixed-margin look every other figure in this section uses. Under
`--runFull` we build this same overlay for all six null-tested metrics
(`<metric>_obs_vs_random.png`), both per-assay and combined-replicate (12
plots total), plus the chance-corrected enrichment and z-score for those
same six metrics (12 more plots); every one of these keeps its own
current look (dots keep their triangle=random/circle=observed marker
split on top of the same white/pale-blue bars, own legend placement,
VEH/DHT tick labels), only its title is gone.

This randomization-derived set is a soft dependency: if Step 3b has not run
yet for this run, Step 4 logs a line naming the missing CSV and skips these
plots rather than failing. In default mode, since `moc.png` is `--runFull`
only now, that means the run produces neither of its two figures, and the
log says so explicitly; Step 4 itself still completes, and the workbook's
own "MOC random vs observed" sheet explains the same thing in its own cell
A1 rather than being silently empty.

Under `--runFull`, every plot above is written in two variants on disk,
`<stem>.png`/`.svg` with the significance brackets, and
`<stem>_clean.png`/`.svg` with them stripped (same data, same axes, just no
brackets), so a clean figure is always available without re-running
anything. The checkpoint viewer (`--runFull` only, see
[How to run](#how-to-run)) shows only ONE sidebar entry per metric, though:
`render.py` copies both PNGs into the gallery but only lists the with-stats
one, and the **Stats** toggle (header, next to Grayscale channels) swaps that
single entry's image between the two variants client-side, there is no
separate `_clean` list item to click through. Default is on, following
`config.yaml`'s `stats.show_on_plots`, and the choice persists in
localStorage like the viewer's other toggles. Default mode's two figures,
`moc_obs_vs_random_VEH.png` and `moc_obs_vs_random_DHT.png`, always carry
their significance bracket, there is no `_clean` variant of either, and no
viewer to toggle them in.

## Representative panels and graph exports

Two standalone tools, run after Step 4, on top of a completed run. Neither
changes any colocalization number; they only visualize/re-export what Steps 1-4
already computed.

### Representative-image panels

`build_representative_panels.py --run-dir results/YYMMDD_HHMMSS` writes
`<run_dir>/panels/<assay>_representative_panel.png` (at least 300 dpi, and
higher whenever a crop's own native pixel size would otherwise need more,
see [Native image resolution](#native-image-resolution-png-svg-and-pdfai)
below), styled after the
IF panel layout in Massah et al. (EMBO Mol Med), `reference_figures/massah_IF_panel_style.png`: white figure background, rows =
replicates, two condition super-headers (VEH, DHT) each centered over a thin
rule and its own block of sub-columns, DAPI | GFP | the assay's red-channel
partner (labeled MED1/RNAPOLII/PLA) | Merge, with Colocalization available as
an opt-in extra column (`--include-coloc`; off by default to match the
reference's minimal look). Small square black tiles with thin white gaps
between them, a short white scale bar drawn inside every tile plus a single "Scale Bar: 5 µm"
caption at the bottom-right of the whole panel, plain-text row labels
(`Rep2`, `Rep3`, ...), and an optional single panel letter top-left outside
the grid (`--panel-letter A`; omitted by default). A (replicate, treatment)
combination with no representative nucleus renders as an empty black tile
rather than shifting the grid or failing. Implementation:
`pipeline/figure_panel.py`.

**Representative-nucleus selection** (one per row): the nucleus whose (M1, M2)
is *jointly* closest to its own group's mean, by combined z-score distance
(`sqrt(z_M1² + z_M2²)`), the most typical nucleus in that group, not a
cherry-picked extreme. Nuclei with zero foci in either channel, or NaN M1/M2,
are excluded first (no real colocalization signal to be representative of).
Every choice is logged to `run_log.txt` with the chosen nucleus's own M1/M2
percentile rank within its group and how many candidates it was chosen from,
e.g.:
```
representative nucleus for replicate 3 VEH: MED1_IF_3_VEH_0028 nucleus 2
(M1=0.034 [69th pct of group], M2=0.145 [61th pct of group],
joint z-distance to group mean=0.16, chosen from 36 candidate nucleus/nuclei)
```
so the selection is checkable, not just asserted. Each channel image is
per-nucleus ROI-percentile-normalized (0.5th-99.5th percentile of that
nucleus's own pixels, foci stay visible regardless of a field's absolute
brightness); the Colocalization column is the GFP-focus/partner-focus overlap
mask itself (`gfp_foci & partner_foci`, no dilation), not a synthetic
intensity product. The crop is a fixed 25 µm square centred on the nucleus
centroid (`figure_panel.CROP_SIZE_UM`), generous enough to show neighbouring
context without another nucleus dominating the frame.

A combined, cross-assay panel (all assays' representative rows stacked into
one figure, grouped by assay) is not yet built, every assay's panel is still
its own standalone file. `pipeline/figure_panel.py`'s functions are already
assay-generic (the same code produces each assay's panel unchanged, just with
that assay's own red_label and discovered replicates/treatments), so this
would be a matter of calling it per assay and concatenating rows, not a
redesign.

**Editable-vector versions, for Adobe Illustrator**: `build_representative_panels.py`
also writes, alongside the PNG above, in `<run_dir>/<assay>/panels/`:
- `<assay>_representative_panel.pdf` / `.ai`, the SAME matplotlib figure
  saved as vector PDF (Illustrator opens PDF-compatible files, including a
  plain renamed `.pdf`, natively): every label, line, and scale bar is a real
  editable vector object; each channel tile's image is EMBEDDED as its own
  raster object (selectable/movable/deletable in Illustrator, not relinkable
  to an external file). `pipeline/figure_panel.py`'s `build_representative_panel`
  figure, unchanged, just an extra `fig.savefig(..., format="pdf")` before
  the figure is closed.
- `svg/<assay>_representative_panel.svg` + `svg/<assay>_representative_panel_images/*.tif`, the fully relinkable version: every channel tile is `<image href="...">`
  to an external TIFF crop in the neighbouring `*_images/` folder (relative
  path, move the `.svg` and its `*_images/` folder together and it still
  resolves, including on a PC), at the crop's own native pixel resolution
  (no re-raster of the PNG). Grid, replicate/treatment/column labels, and the
  scale bar are all genuine vector objects (text, line), computed
  independently from the same `RepresentativeNucleus`/
  `NucleusCrop` data the PNG/PDF use, never matplotlib's own SVG export
  (which embeds every image as base64 PNG data; exactly what this avoids).
  Implementation: `pipeline/figure_panel_svg.py`.

A `panels/README.txt` (written automatically alongside these files) explains
which version to open for which purpose.

#### Native image resolution (PNG, SVG, and PDF/.ai)

Every crop is taken straight from the raw 16-bit TIFF at its native pixel
count (`figure_panel.load_nucleus_crop` never resizes; a 25 µm crop is
whatever native pixel size that region of the raw image actually is, roughly
318x318 px at this dataset's 0.0788 µm/px). `figure_panel.required_tile_dpi`
computes the dpi a panel's `TILE_IN`-inch tiles need so a tile is never
smaller in pixels than the crop it shows, using the largest native crop side
in that panel and never returning less than a 300 dpi floor. The PNG, and
every raster the PDF/.ai embeds, are rendered at that same dpi, so a tile is
always native resolution or larger, never downsampled. The SVG's linked
TIFFs (see above) are a direct re-save of the native crop array, no
rendering step at all, so they are always exactly native resolution. The
scale bar is computed from each crop's own `pixel_size_um` (read from that
file's OME-XML `PhysicalSizeX`, config's constant only as a fallback, see
[Configuration](#configuration)), never a hard-coded value, so it stays
correct at whatever dpi the tile actually renders at.

### Graph exports (per-replicate and combined-replicate, per assay)

There is no cross-assay comparison graph, every quantification stays inside
one assay's own data. `step4_aggregate.py` (as part of its normal run) writes
up to two versions of the metric set, both scoped to that one assay only.
Which one(s) get written depends on `run.full`:

**Combined-replicate**: `<run_dir>/graphs/combined_replicates/{metric}.png`,
this same assay's replicates overlaid into just two columns (VEH, DHT) so the
overall treatment effect is visible at a glance, every nucleus is still its
own dot, color-coded by which replicate it came from (with a legend), and the
mean ± SEM bar is computed over that treatment's per-image means pooled across
replicates. This is a visualization overlay, not a statistical pooling: no
new significance test is computed over the pooled data, VEH-vs-DHT testing
stays strictly per-replicate (see [Step 4](#step-4-statistics-and-aggregation)
and `pipeline/aggregate.py::welch_ttest_veh_vs_dht`). **Default mode writes
exactly two figures here**, each a 300 dpi PNG and an SVG, both with their
significance annotation, once Step 3b has run:
`moc_obs_vs_random_VEH.png`/`moc_obs_vs_random_DHT.png` (that condition's
MOC against its own randomized null, one figure per treatment, see [Step
4](#step-4-statistics-and-aggregation)). `moc.png` (the plain VEH-vs-DHT
comparison, no randomized null involved) is `--runFull` only now.
`--runFull` writes the full
`KEY_METRICS` set (M1, M2, MOC, Pearson's r, object overlap, area-overlap
fraction) and every metric's chance-corrected randomization enrichment/z-score
and observed-vs-random readouts, each as `.png` + `.svg` + a `_clean`
(no-bracket) `.png`/`.svg` pair.

**Per-replicate** (`--runFull` only): `<run_dir>/graphs/per_assay/{metric}.png/.svg`
(+ `_clean` variants), one column per (replicate, treatment) group actually
present (e.g. `Rep2 VEH`, `Rep2 DHT`, `Rep3 VEH`, `Rep3 DHT`), replicates
never pooled, the original view, unchanged. We do not write this at all in
default mode; we do not even create `graphs/per_assay/`.

Both sets are generated automatically by `step4_aggregate.py`, no separate
command needed:

```bash
python3 build_representative_panels.py --run-dir "results/YYMMDD_HHMMSS"
```

## Configuration

Every tunable value lives in one of two files, nothing downstream hard-codes a
threshold, size, or path.

### `config.yaml`

| Section | Parameter | Default | Meaning |
|---|---|---|---|
| top-level | `seed` | `0` | Global RNG seed (numpy); logged every run |
| `run` | `full` | `false` | `false` (default): `run.py` is MOC-only, only MOC and its Monte Carlo null test are computed/output, no Costes, no CCF, no representative panels, no HTML viewer. `true`: the complete pipeline, MOC included. Override per invocation with `--runFull` (or the bare `runFull`) without editing this file, see [How to run](#how-to-run) |
| `paths` | `data_root` | `../DATA` | Root of the multi-assay input tree, see [Multi-assay data layout](#multi-assay-data-layout) |
| `paths` | `results_root` | `results` | Base folder for every run: `results_root/YYMMDD_HHMMSS_<LABEL>/`, one self-contained folder per run, no per-assay subfolder, `<LABEL>` is that run's assay `folder_label` (`IF-MED1`/`IF-RNAPOLII`/`PLA`, or all present `+`-joined for `render_combined.py`'s run) |
| `assays` | `<name>.folder_label` | `IF-MED1` / `IF-RNAPOLII` / `PLA` | Short label used in `results/` run-folder names (`pipeline.logging_utils.new_run_dir`), distinct from the internal assay key |
| `paths` | `foci_params` | `foci_params.yaml` | Points to the Step 1/2 parameter file, see below |
| `folder_names` | `tiff` / `green` / `red` / `ref_nuc` | `TIFF RAW` / `GREEN FOCI QUANT` / `RED FOCI QUANT` / `REF GOOD NUC` | Fixed sub-folder names inside every `DATA/<assay>/rep<N>/`, same for every assay |
| `overlay_suffixes` | `green` / `red` / `ref_nuc` | `_GREEN.png` / `_RED.png` / `_NUC.png` | Suffix stripped from an overlay filename to recover its raw TIFF's stem, override per-assay if that assay kept cellSens's own raw export names |
| top-level | `filename_pattern` | (regex) | Searched anywhere in a file's stem to pull out treatment/image_num, assay/replicate come from the `DATA/<assay>/rep<N>/` folder, not the filename. Override per-assay if needed |
| `assays` | `<name>.red_label` | e.g. `MED1` | Display name for that assay's red channel (logs, titles, `red_channel_label` column), the code's own internal name is always the generic `partner` |
| `assays` | `<name>.filename_pattern` / `<name>.overlay_suffixes` | (absent = use top-level default) | Optional per-assay override |
| `imaging` | `pixel_size_um` | `0.078768133004085` | Fallback µm/px if OME metadata absent |
| `imaging` | `use_ome_pixel_size` | `true` | Prefer each file's own OME `PhysicalSizeX` over the fallback |
| `imaging` | (no expected-shape key) | n/a | Field size is read per image, not declared here: `load_tiff()` fail-loudly checks square + 3-channel + `uint16` + a plausible size range (`MIN_FIELD_PX`/`MAX_FIELD_PX` in `pipeline/io_utils.py`), not equality against one fixed constant |
| `imaging.channels` | `dapi` / `gfp` / `partner` | `0` / `1` / `2` | Channel indices, `partner` is whichever assay this run's `--assay` names |
| `imaging` | `bit_depth_max` | `65535` | uint16 ceiling (not currently used by any active step) |
| `foci_source` | `gfp` / `partner` | `"cellsens"` / `"cellsens"` | Per channel: `"cellsens"` (ingest cellSens's overlay, unchanged) \| `"detected"` (our own raw-TIFF puncta detector) \| `"both"` (run the pipeline once per source, compared side by side, never merged into one measurement), see [Step 2](#step-2-foci-source-cellsens-ingest-our-own-detection-or-both) |
| `colocalization` | `overlap_fraction_threshold` | `0.3` | Min shared-area fraction to count as object-overlap |
| `colocalization` | `compute_object_based` / `compute_masked_pixel` | `true` / `true` | Which of the two colocalization definitions to compute |
| `randomization` | `mode` | `object` | `object` (rigid-translate each focus, recommended) \| `centroid` (faster point resampling), see [Step 3b](#step-3b-randomization-null-test) |
| `randomization` | `n_randomizations` | `10000` | Draws per nucleus; supported range 500-10000 |
| `randomization` | `distance_threshold` | `3.0` | Centroid mode only, in PIXELS (matches the PDF's own worked example): red counts as colocalized if within this of the nearest randomized green point |
| `randomization` | `nn_threshold` | `0.25` | Nearest-neighbour within-distance cutoff, in MICRONS, for the red->green NN-within-threshold-fraction readout (both modes) |
| `randomization` | `reject_object_overlap` | `true` | Object mode only, randomized GFP foci additionally can't overlap each other within the same draw (on by default: condensates don't stack), see [Step 3b](#step-3b-randomization-null-test) |
| `randomization` | `max_overlap_retries` | `50` | `reject_object_overlap` only, random valid-origin attempts per focus before falling back to an exhaustive free-spot scan |
| `randomization` | `forced_overlap_flag_threshold` | `0.05` | `reject_object_overlap` only, flag a nucleus (`forced_overlap_flag`) when more than this fraction of its draws needed a forced overlap |
| `randomization` | `costes_block_px` | `3` | Costes' randomization: side length (px) of the GFP-intensity scramble blocks, approximately the optical PSF size |
| `randomization` | `ccf_shift_range` | `20` | Van Steensel CCF: range of x-pixel shifts (+/-) to scan |
| `randomization` | `seed` | `0` | This module's own RNG seed (independent of the pipeline's global `seed`, though set equal by default); logged verbatim |
| `randomization` | `low_n_foci_threshold` | `5` | A nucleus with `1..(threshold-1)` GFP foci still gets a real result but is flagged `foci_flag="low_n_gfp_foci"`, see [Step 3b](#step-3b-randomization-null-test) |
| `randomization` | `viz.enabled` | `true` | Object mode only, capture per-draw filmstrip frames for the viewer's animated Randomization tab; see [Step 3b](#step-3b-randomization-null-test) |
| `randomization` | `viz.stride` | `100` | Capture every Nth draw as an animation frame (100 -> 100 frames out of 10000 draws) |
| `randomization` | `viz.nuclei` | `all` | `all` (every nucleus this invocation processes gets a filmstrip) \| `representative` (only the one-per-replicate×treatment-group subset, faster preview build) |
| `stats` | `test` | `welch_t` | `welch_t` \| `mannwhitney` |
| `stats` | `alpha` | `0.05` | Significance threshold |
| `representative_subset` | `seed` | `0` | RNG seed for picking the representative subset (`validate_cellsens_ingest.py`'s default) |

### `foci_params.yaml` / `foci_params.default.yaml`

Every Step 1 nucleus-selection and Step 2 cellSens-ingest threshold lives here
instead of `config.yaml`, since these are the numbers most likely to be retuned.
Edit `foci_params.yaml`; `foci_params.default.yaml` is the checked-in reference
copy (diff against it, or `cp foci_params.default.yaml foci_params.yaml` to
restore). Loaded and validated at the start of every run
(`pipeline/foci_params.py`, raises immediately with a specific missing/invalid-key
message on any problem). `step2_ingest_foci.py` additionally writes a fresh
`step2_foci/foci_params_used.yaml` snapshot on every invocation, so a re-run always
records the exact params that produced that run's output.

`gfp` and `partner` are fully independent blocks, `pipeline/cellsens_ingest.py`'s
functions take one channel's resolved block as a plain argument, so there is no
shared state between them. **`partner` is shared across all three assays as a
starting point** (its numbers were measured against real MED1
exports); expect to retune it per-assay once real RNAPOLII/PLA data exists and
`validate_cellsens_ingest.py` shows the shared thresholds don't fit that assay's
own colour/brightness profile.

| Key | Units | Default (gfp / partner) | Meaning |
|---|---|---|---|
| `foci_min_val` | 0-255 (RGB) | `100.0` / `90.0` | Both "high" channels of the foci colour rule (R,B for purple; G,B for cyan) must exceed this |
| `foci_min_diff` | 0-255 (RGB) | `40.0` / `40.0` | AND each high channel must exceed the "low" channel by at least this |
| `hole_fill` | bool | `true` / `true` | Master switch for filling hollow (ring-shaped) foci, leave on |
| `max_gap_close_px` | px | `2` / `2` | Closing radius applied to each focus's own pixels (in isolation) before fill, bridges a small break in a ring's rim so `binary_fill_holes` can actually enclose it |
| `min_focus_area_um2` / `max_focus_area_um2` | µm² | `0.02` / `2.0` (both channels) | Sanity bounds on the filled focus, drops antialiasing specks and anomalous merged-blob artifacts |
| `min_circularity` | ratio (0,1] | `0.4` / `0.4` | 4π·area/perimeter² of the filled focus, drops obvious thin-line/smear artifacts (these are cellSens's own markers, not ones we construct, so this stays permissive) |
| `outline_min_r` / `outline_max_g` / `outline_max_b` | 0-255 (RGB) | `180.0` / `60.0` / `60.0` (both) | Pure-red-family pixel rule for THIS CHANNEL'S OWN outline extraction, used only for the Step 1 cross-check (see below), not for selecting the analysis nucleus |
| `outline_close_radius_px` | px | `3` / `3` | Closing radius for that cross-check extraction's second pass |
| `nucleus_min_area_um2` / `nucleus_max_area_um2` | µm² | `25.0` / `400.0` (both) | Sanity bounds for that same cross-check extraction |

`gfp`/`partner` also each carry a `detection` sub-block, knobs for our own
`"detected"`-source puncta detector (`pipeline/foci_detect.py`, see
[Step 2](#step-2-foci-source-cellsens-ingest-our-own-detection-or-both));
unused when that channel stays `"cellsens"`:

| Key | Units | Default (gfp / partner) | Meaning |
|---|---|---|---|
| `adaptive_block_size_px` | px (odd) | `15` / `15` | `threshold_local`'s neighbourhood size, the local-background reference |
| `adaptive_offset` | intensity | `250.0` / `250.0` | Subtracted from the local mean before thresholding, higher = stricter |
| `intensity_floor` | intensity | `5000.0` / `5000.0` | Absolute minimum raw intensity, ANDed with the adaptive mask, empirically calibrated (see below) |
| `tophat_radius_px` | px | `4` / `4` | `white_tophat` structuring-element radius, used only for seeding/prominence, never chained into the threshold |
| `min_distance_px` | px | `3` / `3` | `peak_local_max`'s minimum seed separation |
| `min_focus_area_um2` / `max_focus_area_um2` | µm² | `0.02` / `2.0` (both) | Sanity bounds on the filtered focus |
| `min_circularity` | ratio (0,1] | `0.5` / `0.5` | Same `circularity()` formula cellSens ingest uses, rejects ragged/background regions |
| `min_prominence` | intensity | `9000.0` / `9000.0` | Minimum white-tophat value at the seed pixel, empirically calibrated (see below) |

`intensity_floor`/`min_prominence`/`tophat_radius_px` were set by measuring
real cellSens-confirmed foci's own peak-intensity and prominence
distributions against real background nucleoplasm distributions, across a
sample of real nuclei, not guessed defaults. Resolved detection params are
logged at the start of every Step 2 run that uses `"detected"` for a channel.

`nucleus_roi` (Step 1's own nucleus-selection extraction, from `REF GOOD NUC/`)
lives in the same file:

| Key | Meaning |
|---|---|
| `outline_min_r` / `outline_max_g` / `outline_max_b` | Pure-red-family pixel rule for outline candidates (same values as gfp/partner's own, since REF GOOD NUC draws the selected outline the same way) |
| `outline_close_radius_px` | Closing radius for the second pass only, see [Step 1](#step-1-selected-nuclei)'s two-pass explanation |
| `nucleus_min_area_um2` / `nucleus_max_area_um2` | Sanity bounds on the filled outline, separates a real selected nucleus from unrelated background debris |
| `cross_check_min_overlap` | Min (intersection / smaller-area) for a foci-export's own outline to count as agreeing with REF GOOD NUC's nucleus, informational only, logged as a disagreement below this, never blocks anything |

**cellSens colour thresholds (all blocks).** `foci_min_val`/`foci_min_diff` and
every `outline_min_r`/`outline_max_g`/`outline_max_b` were measured directly
against real cellSens export files from the original MED1 dataset (pixel-level
inspection, not read off any cellSens UI setting). GFP and the red-channel partner use the same
colour-rule STRUCTURE (two high RGB channels + one low) since that's how cellSens
itself draws foci in each export, but independently tunable numeric thresholds.

**Validation view.** `validate_cellsens_ingest.py` calls the exact same
`pipeline.cellsens_ingest.ingest_foci_for_nuclei` function `step2_ingest_foci.py`
uses, and renders a 2x2 grid per image (cellSens's own GFP export | our GFP
extraction; cellSens's own partner export | our partner extraction) so a mismatch
is directly visible, including whether a large focus's hollow centre actually got
filled. It also computes, per selected nucleus, the exact same
`masked_pixel_manders_pearson` measurement Step 3 would (raw-TIFF intensity crops,
not the overlay), printed on the figure and written to `ingest_stats.csv`, nucleus area, GFP/partner foci counts, and M1/M2/Pearson's r, so the actual
numbers can be sanity-checked here, not just the masks, before trusting a
full-dataset run. Assay and every image's paths are read from Step 1's
`sample_manifest.csv`, not re-discovered:

```bash
# Representative subset (one image per replicate x treatment), fast iteration:
python3 validate_cellsens_ingest.py --run-dir "results/YYMMDD_HHMMSS"

# One specific image:
python3 validate_cellsens_ingest.py --run-dir "results/YYMMDD_HHMMSS" --sample-id MED1_IF_2_DHT_0027

# Every image with selected nuclei:
python3 validate_cellsens_ingest.py --run-dir "results/YYMMDD_HHMMSS" --all
```

Output: `<run_dir>/ingest_validation_preview/<sample_id>_validation.png`,
`ingest_stats.csv`, and `foci_params_used.yaml`. This never touches the run's
official `step2_foci/` output, so it's safe to iterate on repeatedly.

#### Our own detection (`"detected"`)

Detects round, distinct puncta directly from the raw TIFF channel, restricted
to Step 1's own selected-nucleus mask (`pipeline/foci_detect.py::
detect_foci_in_nucleus`), built to catch real faint puncta cellSens's
adaptive threshold sometimes misses, while staying round and inside the
nucleus rather than over-detecting nucleoplasm texture:

1. **Candidate mask**: `skimage.filters.threshold_local` (adaptive/local
   threshold, mirroring cellSens's own "adaptive, Global 2" behaviour) applied
   to the RAW nucleus crop, never a background-subtracted one, which would
   make the local threshold trivially permissive and outline almost the
   entire nucleoplasm, ANDed with an absolute `intensity_floor` and with the
   nucleus mask.
2. **Seeding**: `skimage.morphology.white_tophat` (computed separately from
   the candidate mask, purely for seeding/scoring, never chained into the
   threshold itself) feeds `peak_local_max` to seed one marker per real local
   maximum; `skimage.segmentation.watershed` then splits touching puncta
   using those seeds, so distinct foci stay distinct instead of merging into
   one blob.
3. **Filtering**: each candidate region is kept only if its area falls
   within `min_focus_area_um2`/`max_focus_area_um2`, its circularity
   (`pipeline/foci.py::circularity`, the same formula cellSens ingest uses)
   clears `min_circularity`, and its white-tophat prominence clears
   `min_prominence`, rejecting ragged/background regions while keeping round
   discrete foci.

All knobs live in `foci_params.yaml`'s per-channel `detection` block (see
[Configuration](#foci_paramsyaml--foci_paramsdefaultyaml) below); every
resolved value is logged at the start of a run. `detect_foci_in_nucleus`
returns the same densely-labeled crop shape cellSens ingest's own
`crop_and_relabel` does, so `pipeline/foci.py::foci_properties()` and every
downstream Step 3/3b calculation work identically regardless of which source
produced the mask.

**Empirical calibration.** `intensity_floor`, `min_prominence`, and
`tophat_radius_px` were set by measuring real cellSens-confirmed foci's own
peak-intensity and white-tophat-prominence distributions against real
background nucleoplasm distributions, across a sample of real MED1-partner
nuclei, not guessed, following this project's general rule of validating a
new automated measurement against real data before trusting its output.
Re-tune the same way (via
`validate_cellsens_ingest.py`-style side-by-side inspection over the raw
channel, or the viewer's foci-source toggle) before trusting `"detected"` on a
new assay's own brightness profile.

## How to run

**One command runs the entire analysis, end to end, no further input needed.**
By default this is MOC-only: it computes and outputs only the per-nucleus MOC
(Manders' Overlap Coefficient) metric and its Monte Carlo random-vs-observed
null test, then stops there. No other colocalization metric, no Costes'
randomization, no Van Steensel CCF, no representative panels, and no HTML
viewer are built. Pass `--runFull` (or the bare word `runFull`) for the
complete pipeline described in the rest of this section: every colocalization
metric, both null tests, representative panels, and the HTML viewer, with MOC
included either way. MOC's own numbers are identical between the two modes,
the flag only changes what runs, never how MOC (or any other metric) is
computed.

```bash
cd med1_ar_coloc
python3 run.py              # MOC-only (default): MOC + its null test, no viewer
python3 run.py --runFull    # the full analysis, every metric, plus the viewer
python3 run.py runFull      # identical to --runFull, either spelling works
```
On Windows, the equivalent is:
```bash
run.bat                     # MOC-only (default)
run.bat --runFull           # the full analysis + viewer
run.bat runFull             # identical to --runFull
```
(or `python run.py` / `python run.py --runFull` directly, once a venv/conda
environment is activated). See [Running on Windows](#running-on-windows)
above for full setup detail (environment activation, setting the data/results
paths, and the long-path caveat).

`run.py` prints a `Mode: ...` line at startup naming which mode is active
(also captured in `run_log.txt` and, as the resolved `run.full` value, in
`config_used.yaml`), so it is never ambiguous after the fact which one
actually produced a given results folder.

`run.py` discovers every assay with real data under `DATA/` (an assay whose
folder is empty or missing, like `RNAPOLII_IF` before any data lands, is
skipped cleanly, not an error), then for each one runs the complete chain:
Step 1 → Step 2 → Step 3 (colocalization) → Step 3b (the randomization null
test, always included). In `--runFull` mode, Step 3b continues on to run
Costes' randomization and the Van Steensel CCF too; Step 4 then writes both
this assay's per-replicate and combined-replicate graphs, see [Graph
exports](#graph-exports-per-replicate-and-combined-replicate-per-assay), followed
by `build_representative_panels.py` (per assay) and the combined multi-assay
viewer (`render_combined.py`, covering every populated assay's own step views
side by side; there is no cross-assay comparison graph). In the MOC-only
default, Step 4 still runs, but only writes MOC's own sheet and its two
`moc_obs_vs_random_<treatment>.png` figures (`moc.png` itself is `--runFull`
only now), and the representative-panel and viewer steps are skipped
outright, not run with a reduced output. Representative-nucleus selection
needs the M1/M2 metrics
MOC-only mode does not compute, so there is nothing correct for those two
steps to build from. Every run, in both modes, also collects each
condition's figures and its workbook into `00_RESULTS/` at the top of the
run folder, see below.

Everything (data, graphs, and in `--runFull` mode panels and the viewer too,
plus the exact parameters/log used) lands in ONE self-contained, zippable
timestamped folder, a full "receipt" of the run (see [Outputs](#outputs) for
the complete layout):
```
results/YYMMDD_HHMMSS_<LABELS>/
  00_RESULTS/                            every condition's figures + workbook, collected
  config_used.yaml  foci_params_used.yaml  run_log.txt
  run_summary.txt   inventory.csv
  IF-MED1/       step1_nuclei/ step2_foci/ step3_coloc/ step3_randomization/
                 step4_summary/ graphs/per_assay/ graphs/combined_replicates/
                 panels/ (--runFull only)
  PLA/           (same shape, one subfolder per populated assay)
  viewer/index.html                      (--runFull only) the one-stop-shop combined viewer
```
Nothing is ever written to `results_root` itself or to a shared cross-run
folder, every output above lives inside this one run folder. It prints a run
summary (per assay: images, nuclei, and the full randomization coverage/skip
breakdown by replicate × treatment) plus the path to `00_RESULTS/` and what
it holds, the run folder itself, and, in `--runFull` mode, the viewer, at the
end (also saved as `run_summary.txt`).

**Open `00_RESULTS/`** first: 18 files in default mode for the usual
three-condition run (five per condition, the two
`moc_obs_vs_random_<treatment>.png`/`.svg` pairs and the workbook, plus
the one shared `MOC legend.png`/`.svg` and the README itself), or 21
under `--runFull` (`moc.png` joins the other five, per condition), fewer
either way if a condition's randomization has not run yet, named plainly
for each condition (the shared legend carries no partner name at all),
with its own `README.txt` saying what each file is and what count this
run actually has.

**Open the viewer** (built only in `--runFull` mode) by double-clicking
`results/YYMMDD_HHMMSS_<LABELS>/viewer/index.html` (or opening that file
directly in any browser); it works fully offline, with no server needed.

Resumable: re-running `python3 run.py --run-dir <that path>` attaches to an
existing `run.py` folder and completes whatever's still missing, each
per-assay step is skipped if its own output already exists (Step 4 and, in
`--runFull` mode, the representative panel and the two run-level comparison
tools always re-run regardless, since they're cheap and must reflect whatever
just finished, e.g. Step 4's enrichment/z-score graphs depend on randomization
having completed). Add `--runFull` on a resumed invocation to upgrade a
MOC-only run to the full analysis, config.yaml's own `run.full` default is
only consulted when neither `--runFull` nor the bare `runFull` is given on the
command line. `--assay X` restricts this invocation to one assay's own chain
(the combined graphs/viewer step, in `--runFull` mode, still folds in any
other assay that already has a completed run on disk, exactly like running
that step standalone always has). See `python3 run.py --help` for the full
picture.

**Everything below this point is the same pipeline, invoked one script at a
time**: useful for debugging a single step, or for the finer-grained control
`run.py` intentionally doesn't expose (e.g. running only Step 1 to inspect
selected nuclei before committing to the rest). `run.py` does not replace
these scripts. It only sequences them. `step3_colocalization.py`,
`step3_randomization.py`, and `step4_aggregate.py` each accept their own
`--run-full` flag too (what `run.py` passes them under `--runFull`), and fall
back to config.yaml's own `run.full` when invoked standalone without it.

```bash
python3 check_inputs.py --assay MED1_IF   # confirm DATA/MED1_IF/ looks right first
```

**Step 1, selected nuclei:**
```bash
python3 step1_extract_nuclei.py --assay MED1_IF
```
Runs on every image discovered under `DATA/MED1_IF/rep*/` (fast, no algorithm to
fit, just colour segmentation) and prints a `run_dir=...` path (under
`results/YYMMDD_HHMMSS_IF-MED1/`, the folder name always carries that run's
assay label, see below), reuse it on later steps via `--run-dir <path>`.

**Step 2, cellSens foci ingest:**
```bash
python3 step2_ingest_foci.py --run-dir "results/YYMMDD_HHMMSS"
```
No `--assay` needed, it's read back out of Step 1's `sample_manifest.csv`.
**Recommended first:** run `validate_cellsens_ingest.py` (see
[Configuration](#configuration)) against the representative subset and inspect the
output before this, especially after changing anything in `foci_params.yaml`.

**Step 3, colocalization:**
```bash
python3 step3_colocalization.py --run-dir "results/YYMMDD_HHMMSS"
```

**Step 4, aggregation, stats, Excel workbook, plots:**
```bash
python3 step4_aggregate.py --run-dir "results/YYMMDD_HHMMSS"
```

**`run_all.py`** chains all four steps in one run directory for one assay,
skipping any step whose output already exists, then builds that run's viewer:
```bash
python3 run_all.py --assay MED1_IF --run-dir "results/YYMMDD_HHMMSS"
# or, to start a brand-new run and chain everything from scratch:
python3 run_all.py --assay MED1_IF
# (prints run_dir=...; re-invoke with --run-dir <that path> --assay MED1_IF to continue the chain)
```
There is no checkpoint gating. It runs straight through. `run_all.py` is not
MOC-only/`--runFull`-aware: it always runs the full single-assay chain
(including its own `render.py` viewer) regardless of config.yaml's `run.full`,
the MOC-only default only applies to `run.py`'s own orchestration described
above. Use `validate_cellsens_ingest.py` on a representative subset before
committing to a full run if you've changed `foci_params.yaml`. Repeat the
whole sequence with
`--assay RNAPOLII_IF` / `--assay PLA` once those datasets are populated, every
run gets its own `results/YYMMDD_HHMMSS_<LABEL>/` folder, timestamped by local
run-start time and suffixed with that run's assay `folder_label`
(`IF-MED1`, `IF-RNAPOLII`, or `PLA`, config.yaml's `assays.*.folder_label`),
completely independent of the other assays' runs; which assay a run belongs
to is therefore visible in its own folder name AND recorded in its
`step1_nuclei/sample_manifest.csv`, not a per-assay subfolder. The one
exception is `render_combined.py`'s own run folder (see [Multi-assay combined
viewer](#viewer)), which genuinely covers more than one assay, its folder name joins every included assay's label with `_` in sorted order,
e.g. `results/YYMMDD_HHMMSS_IF-MED1_PLA/` (not `+`, awkward on Windows/URLs).

**Representative panel**, once at least one assay's run has finished Step 4
(see [Representative panels and graph
exports](#representative-panels-and-graph-exports)):
```bash
python3 build_representative_panels.py --run-dir "results/YYMMDD_HHMMSS"
# --run-dir is required on build_representative_panels.py / render_combined.py
# both write into <path>/panels/ (or <path>/viewer/), the run folder that's
# currently gathering the assays being viewed together (this is how run.py
# scopes both to its own combined run folder). Neither script has a top-level
# results/panels/ or standalone-new-folder fallback any more, a panel or
# viewer always attaches to one specific run folder.
```

## Viewer

A browser-based companion tool for browsing every step's output without
digging through folders of PNGs by hand. It's a self-contained `index.html` +
`manifest.js` pair, `manifest.js` declares `var MANIFEST = {...}` via a plain
`<script>` tag rather than `fetch`-ing JSON, so it works by opening `index.html`
directly off disk (`file://`), no local server required.

**Multi-assay combined viewer, assay include-toggles, one-stop-shop.**
`render_combined.py` (no arguments needed) builds ONE viewer spanning every
known assay, MED1_IF, RNAPOLII_IF, PLA, auto-discovering each populated
assay's own latest run (`pipeline/run_discovery.py`). Open the run it prints
(`results/YYMMDD_HHMMSS_<LABEL>/viewer/index.html`) and:
- **Assay include-toggles**, not a single-select: a row of chips, labelled
  `IF-MED1` / `IF-RNAPOLII` / `PLA` (`config.yaml`'s `assays.*.folder_label`), always visible in the header, one per KNOWN assay. Populated assays are
  clickable on/off in any combination (one, two, or all three at once); an
  assay with no completed run yet (e.g. RNAPOLII_IF before any data lands)
  shows greyed with a "no data" label instead of being omitted, and lights
  up automatically the first time this script finds a completed run for it, no viewer-side change needed. At least one assay always stays included
  (clicking the last remaining one is a no-op).
- **The step stays put across a toggle change.** The step dropdown (Step 1, Nuclei / Step 2, Foci / Step 3, Coloc / Step 4, Randomization / Step 4, Randomization Summary / Step 5, Summary plots / Step 6, Representative
  panels) is a single control shared across every included assay; its OPTIONS are the
  union of whichever steps the currently-included assays actually have, but
  the SELECTED step only changes if it truly becomes unavailable. Toggling
  which assays are included, or switching which single one is focused,
  never resets it: reviewing Foci and flipping PLA on/off keeps you on Foci.
- **Multiple included assays show their items together**, grouped and
  labelled: the sidebar lists every included assay's items back to back
  under a small header naming that assay, item counts in the step dropdown
  sum across included assays, and the main panel tags which assay the
  currently-viewed item belongs to. Every caption still uses THAT item's own
  red-channel label (MED1 / RNAPOLII / PLA), never a single global one, since several assays' items can be on screen in the same session. The
  Replicate filter becomes the union of replicates across included assays
  (MED1_IF: Rep 2/3; PLA: Rep 1/2/3, both together: Rep 1/2/3). Toggling
  down to exactly one assay collapses back to that assay's own plain view
  (no group headers, no assay tag, its own render.py-generated step titles), the one-assay case is unchanged from the original single-assay viewer.
- Assay-toggle selection, step, replicate/treatment filters, display-mode,
  and channel-toggle choices are all remembered in `localStorage`.
- Fully self-contained: every image the combined viewer shows is copied into
  its own `viewer/gallery/` at build time (see "Every image lives inside
  `viewer/`" below), `viewer/` is zippable and shareable entirely on its
  own, with no dependency on the sibling assay run folders it was built from.

The exact same `viewer/index.html` also still works standalone, single-assay
(what `render.py` and `run_all.py` build per run, described below), a
single-assay build has no other known assays, so its one chip is always on
and can't be toggled off; everything else behaves identically to the
one-assay case above.

**One folder per run.** A run's viewer lives *inside* that run's own folder, next
to its step outputs, `results/YYMMDD_HHMMSS/viewer/`, not in a
separate top-level folder. The whole `YYMMDD_HHMMSS/` directory (steps + logs +
viewer) is self-contained and zippable as one unit.

**Build it, from a completed (or in-progress) run:**
```bash
python3 render.py "results/YYMMDD_HHMMSS/"
```
This reads the run's existing per-step outputs. It does not recompute anything, and writes `YYMMDD_HHMMSS/viewer/`, containing `index.html`, `manifest.js`, and a
`gallery/` of per-nucleus crops. The assay name (read from
`step1_nuclei/sample_manifest.csv`, no separate flag needed) appears in every
step's panel title. `run_all.py` also does this automatically as its last step, so
a run finished via the normal chain already has a ready-to-open viewer when it's
done, no separate `render.py` invocation needed. Re-running `render.py` against
the same run directory is safe and resumable. Open `YYMMDD_HHMMSS/viewer/index.html`
directly in a browser.

**Every image lives inside `viewer/`, nothing referenced by `../`.** Panels
that are just an already-existing step-folder PNG, Step 1's selection
overlay, Steps 2/3's foci/coloc overlay, Step 4's summary plots, the
representative panels, and Step 3b's filmstrip/histogram/CCF images, are all
copied into `viewer/gallery/` at build time (`render.py`'s `_copy_rel`
helper), not referenced by a relative path pointing outside `viewer/`. The
copy is skipped (not re-made) if it already exists, same as every other
resumable step in this pipeline. The per-nucleus DAPI/GFP/partner/merge crops
(crop and full-field) and `gallery/refs/<sample_id>/` (cellSens's own
GREEN/RED FOCI QUANT exports) were already generated straight into `gallery/`
and are unaffected. Because every path resolves to somewhere inside
`viewer/`, the whole `viewer/` folder can be copied out on its own, off the
run folder entirely, onto a different machine, onto Windows, and still open
correctly from `file://`; it no longer needs to stay nested inside
`YYMMDD_HHMMSS/` for its images to load. This does mean images that used to be referenced in
place are now duplicated on disk inside `viewer/gallery/`, an explicit
disk-for-portability tradeoff, since a viewer meant to be shared to another
machine has to actually carry its own images.

**Colours:** DAPI renders as a plain blue channel (not cyan, no green
component), GFP green, the red-channel partner red; the additive merge and the
live composite stack these on top of each other as usual. A header-level
**Grayscale channels** toggle desaturates the standalone DAPI/GFP/RED tiles
(crop and full, everywhere they appear) without touching the merge panel or the
live composite, which always stay in colour, useful for judging a single
channel's own signal/background without its tint affecting perceived brightness.
Persisted like the D/G/R toggle.

**Stats** toggle (header, next to Grayscale channels), Step 4's own toggle,
switches every Step 4 plot between its with-significance-brackets and clean
variant; see [Step 4, Statistics and aggregation](#step-4-statistics-and-aggregation).
Default on; persisted in `localStorage` like every other toggle here.

**What it shows, per step:**
- **Step 1**: one item per selected nucleus: DAPI / GFP / partner channel crops, an
  additive `screen`-blended composite with a D/G/R toggle, and a per-nucleus
  selection overlay (`render_selection_overlay` in `render.py`), that item's own
  nucleus outlined bright yellow, every other selected nucleus in the same image
  outlined muted grey, so in a multi-nucleus image it's unambiguous which nucleus
  an item's row of metrics belongs to. One `selected.png` per nucleus, generated
  fresh (not the whole-image `step1_nuclei/overlays/*_selected.png` referenced in
  place, which is shared/identical across every nucleus in that image and used
  only as an upstream QC artifact now).
- **Steps 2-3**: one item per selected nucleus: the same channel crops plus that
  step's own annotated overlay (foci markers / colocalization highlight) and
  metrics. Step 3's metrics sidebar also carries every chance-corrected
  enrichment/z/p and Costes significance value from `step3_randomization.py`,
  merged in alongside the raw M1/M2/MOC/Pearson, for any nucleus that step has
  processed, absent (not shown) for a nucleus it hasn't reached yet. The
  **ROI + foci (analysis input)** tile, the black-background schematic
  showing just the nucleus outline and the ingested GFP (lime) / partner (red)
  foci Step 3's numbers are actually computed from, has its own **G / R**
  toggle bar, off by default (schematic-only, as before); switching one or
  both on blends that channel's real crop in underneath via the same additive
  `mix-blend-mode:screen` stack the composite panel uses, so the detected foci
  can be checked directly against the real signal without leaving the tile.
  The schematic's outline stays drawn on top regardless. Persisted separately
  from the D/G/R composite toggle (its own localStorage key), since this
  tile's correct default is off while the composite's is on.
- **Foci-source toggle**: a **Foci source** button bar appears in the header
  on Steps 2-4 whenever `config.yaml`'s `foci_source` picked more than one
  combination for the current run (e.g. `partner: "both"`); absent otherwise
  (the default single-combination case looks exactly as it always has). One
  button per combination (`cellsens` / `detected` / ...); clicking switches
  which combination's data the current step shows while keeping the SAME
  nucleus selected, a live A/B toggle for judging whether our detector
  recovers real puncta cellSens's overlay missed, over the same raw channel,
  with the same nucleus outline, rather than a separate unrelated page. The
  step dropdown itself also lists every combination's own step as a separate
  option (e.g. "Step 2, foci source: detected"); the header toggle is a
  faster way to flip between them without re-finding the nucleus.
- **Step 5, Summary plots**: this assay's own quantification, view-only,
  never another assay's data, see [Graph
  exports](#graph-exports-per-replicate-and-combined-replicate-per-assay).
  The sidebar groups every graph BY METRIC FAMILY (a section header per
  metric, MOC, Object overlap, M1, M2, Nearest neighbour, Pearson's r, each with its own variants nested underneath, in "observed ->
  obs_vs_random -> enrichment -> z" order) rather than one long flat
  alphabetical list, so every graph type for one metric is together, `viewer/index.html`'s `STEP4_METRIC_GROUPS` (mirrored in
  `pipeline/metric_groups.py` for the `figures/` folder below). A
  **Combined replicates / Separate replicates** toggle in the header (visible
  only on this page, persisted like the other toggles) switches which of the
  two graph sets is shown, never both at once, so there's no ambiguity about
  which of two same-named metrics ("M1" appears in both sets) is on screen:
  **Combined** (the default) shows `graphs/combined_replicates/`, VEH vs DHT,
  this assay's replicates overlaid and color-coded with a legend; **Separate**
  shows `graphs/per_assay/`, Rep2/Rep3/... as their own columns, unchanged
  from before this toggle existed.
- **Step 6, Representative panels**: the representative-image panel(s) from
  `panels/`, view-only; this collection only appears if
  `build_representative_panels.py` has been run for that run directory (see
  [Representative panels and graph
  exports](#representative-panels-and-graph-exports)).
- **Step 4, Randomization**: one three-column page per selected nucleus,
  view-only: real microscopy crops, an animated stage (plays back actual
  sampled draws, with an Observed/Random toggle), and a single
  null-distribution histogram with a segmented metric-swap control plus the
  Van Steensel CCF plot and a Costes' block-scramble readout, everything
  `step3_randomization/` produced for that nucleus on one page; only appears
  once that step has been run for this run directory (see [Step
  3b](#step-3b-randomization-null-test) above for the full column-by-column
  breakdown). The per-nucleus enrichment/z/p numbers themselves are also in
  Step 3's own metrics sidebar, alongside the raw M1/M2/MOC/Pearson. Unlike
  every other step, this raw-metrics row is NOT shown right under the title. It's the last thing on the page, below the controls, a quiet full-width
  reference row rather than the first thing seen under a nucleus's title.
- **Step 4, Randomization Summary**: the group-level companion to the page above:
  one item per assay (not per nucleus), showing every nucleus's
  chance-corrected enrichment (or z-score) as a dot plot, VEH vs DHT, plus a
  "% of cells above chance" (empirical p < 0.05) table and bar chart, all
  aggregated straight from `step3_randomization/randomization_per_nucleus.csv`
  (no null distributions recomputed). A **metric selector** switches the
  readout across all six null-tested metrics (object overlap, MOC, M1, M2,
  NN mean distance, NN within-threshold); the same **Combined / Separate
  replicates** toggle Step 5 uses (above) pools every replicate's nuclei into
  one VEH/DHT pair, colour-coded by replicate, or splits them into their own
  (replicate, treatment) columns, replicates and assays are never pooled
  together, only optionally overlaid within one assay's own dot plot.

Steps 1-3 also have a **Crop / Full image** toggle above the panel grid. "Full
image" swaps in the whole field's own DAPI / GFP / partner / merge panels, same
D/G/R composite toggle as crop mode, with every nucleus in the field outlined
faintly and this item's own nucleus outlined bright yellow, so which nucleus the
metrics belong to is unambiguous. Each step's own `overlay` panel (selection /
foci / coloc) has no full-field equivalent, so it's only shown in Crop mode.

**Reference-vs-ours comparison (Steps 2-3, Full image scope only).** Once Step 2
has produced foci masks for an image, three extra tiles appear alongside the
usual full-field panels: **GREEN REF (cellSens)** and **RED REF (cellSens)**: cellSens's own exported GREEN/RED FOCI QUANT overlay for that field, copied in
unmodified, and **OUR FOCI**, this pipeline's own ingested GFP/partner foci
(lime/red outlines) drawn over the same merge background, every selected
nucleus outlined and this item's own highlighted yellow, exactly like the other
full-field panels. All three participate in the same synced zoom/pan as
everything else, so a specific focus can be checked pixel-for-pixel against
cellSens's own call. Crop scope doesn't show these, cellSens's export is a
whole-field image, so a meaningful side-by-side only exists at full-field scale.

**Display modes (Step 3, Colocalization, only).** A three-way switch above
the panel grid, in addition to the crop/full toggle, persisted like the other
toggles:
1. **All channels + merge**: today's default view, unchanged.
2. **Green + Red**: DAPI is dropped entirely (no tile, and the live composite
   is rebuilt from just the GFP/red layers, so there's no way to accidentally
   re-enable it), for judging GFP-vs-partner colocalization without the
   nuclear stain visually dominating the frame.
3. **Foci only**: a clean black-background schematic with nothing but the
   nucleus ROI outline (yellow) and the ingested GFP (lime)/partner (red) foci
   the colocalization numbers are actually computed from, no raw channel
   imagery at all. This is the audit view: what Step 3's numbers saw, not what
   the microscope saw. Respects crop/full scope like every other panel.

**Navigating:** `w`/`s` or the arrow keys step through the sidebar list, `0`
resets zoom, `?` shows the full shortcut list.

## Outputs

**Every run folder is a self-contained receipt.** `results/YYMMDD_HHMMSS_<LABELS>/`
is one timestamped folder holding everything that run produced, data,
overlays/galleries, graphs, representative panels, the viewer, and a full
record of the exact parameters and log used to produce it, with nothing
referenced from outside it and nothing ever written to `results_root` itself
or to a shared cross-run folder. Hand someone that one folder (it's zippable
as-is) and they have the data, the figures, the viewer, and the exact
parameters, independent of anything else in `results/`. Never
overwritten/reused: every run gets its own fresh folder.

**Two run-dir shapes, same per-assay contents.** Everything from
`step1_nuclei/` through `panels/` below describes one assay's own tree, identical regardless of how it was produced. A manual/flat invocation
(`step1_extract_nuclei.py --assay X`, or `run_all.py`) puts this tree
directly at `results/YYMMDD_HHMMSS_<LABEL>/` (single assay, no nesting).
`run.py`'s one-command chain nests the same tree (including that assay's own
`panels/` and `graphs/combined_replicates/`) one level down, at
`results/YYMMDD_HHMMSS_<LABELS>/<assay_folder_label>/`, alongside every other
populated assay's own subfolder plus the run-level `viewer/` that covers all
of them together (`panels/` and `graphs/` both stay per-assay, there is no
cross-assay comparison output of any kind), see [How to run](#how-to-run).
`pipeline/run_discovery.py`'s `latest_runs_by_assay()` (used by
`render_combined.py`) looks in both shapes and can never disagree about
which is "the" latest run for a given assay, regardless of which shape
produced it.

**The combined multi-assay viewer always lives inside one run folder, never
at `results_root`.** `render_combined.py` *requires* `--run-dir <path>`: it
inherently spans several assays' runs, so it has no natural home of its own. It attaches to whichever run folder is currently gathering those assays
together (the folder `run.py` just created, or any other existing run folder
passed explicitly) and writes into *that* folder's own `viewer/`. There is
no shared top-level `results/viewer/` location. If you see one on disk, it
predates this and can be deleted once its contents are confirmed reproduced
inside a run folder.

```
results/
  YYMMDD_HHMMSS_<LABEL>/          # one self-contained "receipt" folder per run, timestamped
                                  # by local run-start time and suffixed with that run's
                                  # assay folder_label (IF-MED1/IF-RNAPOLII/PLA, or all
                                  # present '_'-joined in sorted order for a run.py /
                                  # render_combined.py run covering more than one), no
                                  # per-assay subfolder at this level for a single-assay
                                  # run; which assay it belongs to is ALSO recorded in its
                                  # own step1_nuclei/sample_manifest.csv ('assay' column)
    00_RESULTS/                  # every condition's MOC figures + workbook, collected and
                                  # renamed "<partner> <file>" (MED1/RNAPOLII/PLA), built in both
                                  # modes; see How to run and pipeline/collect_results.py
      MED1 moc.png                             (--runFull only)
      MED1 moc_obs_vs_random_VEH.png/.svg
      MED1 moc_obs_vs_random_DHT.png/.svg
      MED1 colocalization summary.xlsx
      RNAPOLII moc.png                         (--runFull only)
      RNAPOLII moc_obs_vs_random_VEH.png/.svg
      RNAPOLII moc_obs_vs_random_DHT.png/.svg
      RNAPOLII colocalization summary.xlsx
      PLA moc.png                              (--runFull only)
      PLA moc_obs_vs_random_VEH.png/.svg
      PLA moc_obs_vs_random_DHT.png/.svg
      PLA colocalization summary.xlsx
      MOC legend.png/.svg          # one shared pair for the whole run, not per condition
      README.txt                 # what each file is, in plain language
    config_used.yaml            # full resolved config snapshot for this run (see Reproducibility)
    foci_params_used.yaml       # top-level nucleus_roi/gfp/partner params actually used, this run
    run_log.txt                 # seed, library versions, per-step timings, every log line
    run_summary.txt             # per-assay images/nuclei counts + randomization coverage table
                                 # (same text run.py prints to stdout at the end)
    inventory.csv                # every DATA/<assay>/ stem discovered for this run's assay(s),
                                  # reusing check_inputs.py's own inventory (has_tiff/green/red/
                                  # ref_nuc, status), what was found and used, in one place
    step1_nuclei/
      overlays/*_selected.png      # whole-field DAPI/GFP/partner merge, every selected nucleus
                                    # outlined and numbered
      masks/*_selected.tif         # int32 label images, 0 = background, one id per selected nucleus
      nucleus_counts_summary.csv   # sample_id, replicate, treatment, image_num, n_nuclei
      sample_manifest.csv          # sample_id, assay, replicate, treatment, image_num,
                                    # tiff_path, green_path, red_path, ref_nuc_path,
                                    # the discovery record Steps 2/3/render.py all read
                                    # (also how downstream tools recover a run's assay)
    step2_foci/
      overlays/*_foci.png          # per nucleus: merged DAPI/GFP/partner, GFP foci green, partner red, counts
      masks/*_gfp_foci.tif          # per-nucleus crop-sized int32 label images
      masks/*_partner_foci.tif
      foci_properties.csv           # centroid/area/mean/integrated intensity per focus (raw TIFF),
                                     # channel in {gfp,partner}, plus red_channel_label
      foci_params_used.yaml         # exact gfp/partner params for this invocation
    ingest_validation_preview/      # from validate_cellsens_ingest.py; never touched by step2_ingest_foci.py
      <sample_id>_validation.png       # masks over the raw TIFF + M1/M2/Pearson printed on the figure
      ingest_stats.csv                 # per-nucleus: area, foci counts, holes filled, M1/M2/Pearson (raw TIFF)
      foci_params_used.yaml
    step3_coloc/
      overlays/*_coloc.png         # per nucleus: foci outlined bright (colocalized) or dim gray (not)
      colocalization_per_nucleus.csv  # every object-based + masked-pixel metric (incl. moc), per nucleus,
                                       # plus nucleus_area_um2 and red_channel_label
    step3_randomization/           # from step3_randomization.py, optional, see Step 3b
      randomization_per_nucleus.csv   # object/MOC/NN null-tested stats (z, p, enrichment), observed
                                       # M1/M2/MOC/Pearson, descriptive NN distances, Costes' p per nucleus
      histograms/*_null_hist.png      # null distribution + observed value, one per processed nucleus
      ccf/*_van_steensel_ccf.png      # Van Steensel CCF, one per processed nucleus
      filmstrips/*_filmstrip.js       # sampled-draw animation data for the viewer's Randomization tab,
                                       # one per nucleus in scope per randomization.viz.nuclei (default:
                                       # the representative subset, not every nucleus)
    step4_summary/
      <assay>_colocalization_summary.xlsx  # MOC rand vs observed, raw data, VEH vs DHT stats: three sheets, values only
      per_image_summary.csv
      per_group_summary.csv
    graphs/
      combined_replicates/moc_obs_vs_random_VEH.png/.svg # default mode writes these TWO figures here:
      combined_replicates/moc_obs_vs_random_DHT.png/.svg # 600 dpi PNG + SVG, each with its significance
                                                          # annotation, no legend of their own (see
                                                          # 00_RESULTS/MOC legend.png/.svg and Graph
                                                          # exports); both are absent if
                                                          # step3_randomization/ never ran
      combined_replicates/moc.png      # --runFull ADDS this plus every other metric alongside these two,
                                        # each as .png + .svg + a no-bracket "_clean" pair
      combined_replicates/{metric}.png / .svg / _clean.png / _clean.svg
        {metric}_enrichment.png / ...                       # chance-corrected readouts too, once Step 3b
        {metric}_z.png / ...                                 # has run for this run (soft dependency)
        {metric}_obs_vs_random.png / ...
      per_assay/                       # --runFull ONLY, not created at all in default mode
        {metric}.png / .svg / _clean.png / _clean.svg     # one dot/jitter plot per key metric, per-replicate
        {metric}_enrichment.png / ...                       # + chance-corrected/obs-vs-random equivalents
        {metric}_z.png / ...
        {metric}_obs_vs_random.png / ...
    panels/                        # --runFull ONLY, from build_representative_panels.py, not part of Step 4
      <assay>_representative_panel.png  # one row per (replicate, treatment) group, see
                                         # Representative panels and graph exports
      <assay>_representative_panel.pdf / .ai   # same figure, vector PDF (Illustrator-openable);
                                                # images embedded, not linked
      README.txt                        # which version to open for what, see Representative panels
      svg/
        <assay>_representative_panel.svg              # linked-TIFF vector version
        <assay>_representative_panel_images/*.tif      # the linked TIFF crops (relative path)
    figures/                      # --runFull ONLY, consolidated BY TYPE across every populated
                                   # assay, see render_combined.py / pipeline/figures_layout.py. A
                                   # convenience copy (never the source of truth the manifest/viewer
                                   # read), safe to delete and rebuild by re-running render_combined.py.
      graphs/<metric_slug>/            # moc/ object_overlap/ m1/ m2/ nearest_neighbour/ pearson/,
                                        # every assay's graphs for that one metric together,
                                        # filenames prefixed <assay_folder_label>__ so assays never collide
      panels/<assay_folder_label>/     # one assay's whole panels/ folder (PNG, PDF/.ai, svg/ + linked
                                        # TIFFs, README.txt) copied in as-is
    viewer/                      # --runFull ONLY, built by `render.py results/YYMMDD_HHMMSS/`
      index.html
      manifest.js
      gallery/                   # every panel the viewer shows, step1/2/3/4/panels/
                                  # randomization included, all copied in, nothing
                                  # referenced by a path outside viewer/ (see Viewer)
        refs/<sample_id>/           # cellSens's own GREEN/RED FOCI QUANT exports, copied in once
                                     # per image (unmodified) for the viewer's reference-vs-ours tiles
```

**The combined multi-assay viewer, always inside whichever run folder you
point `--run-dir` at, never at `results_root`.** `render_combined.py
--run-dir <path>` (required, see [Viewer](#viewer))
writes into `<path>/viewer/`. For `run.py`'s own nested multi-assay folder,
`<path>` is the run's own top level, so this sits there alongside each
assay's own subfolder (as shown in the `run.py` layout above); pointed at a
flat single-assay folder instead, it's added alongside that assay's own
`step1_nuclei/` etc. Either way, the viewer lives inside that one run
folder, not a shared location, there is no cross-assay graph output at any
level; every `graphs/` folder (`per_assay/` and `combined_replicates/`) is
inside its own assay's own subfolder, as shown in the per-assay tree above.

Every run gets its own `results/YYMMDD_HHMMSS/`; nothing is ever
overwritten. Results and viewer for a run always live together in that one
folder, see [Viewer](#viewer).

## Reproducibility

- **Seed:** `config.yaml: seed` (default `0`) seeds `random` and `numpy` at the
  start of every step. Every step is fully deterministic given the same input and
  config, no GPU-accelerated inference is involved anywhere in the pipeline
  (Cellpose/torch removed).
- **Run log:** every run writes `run_log.txt` (seed, every tracked library's
  installed version, start/end timestamps and wall-clock duration per step) and
  `config_used.yaml` (the exact resolved config, including path resolution).
  **Caveat:** `config_used.yaml` is a snapshot written once, the first time a run
  directory is created, a later re-invocation against the same `--run-dir` does
  NOT refresh it, so it can go stale relative to what a later step actually used.
  `step2_ingest_foci.py` works around this for its own parameters by writing a
  fresh `step2_foci/foci_params_used.yaml` on every invocation; `render.py`
  sidesteps it by reading the live `config.yaml` rather than a run's frozen
  snapshot. For anything not covered by one of those two, prefer `run_log.txt`'s
  per-invocation log lines over `config_used.yaml`.
- **Versioned outputs:** every run gets its own self-contained
  `results/YYMMDD_HHMMSS/` (steps, logs, and that run's viewer
  together); nothing is ever overwritten.
- **No manual editing:** every figure in this pipeline is produced by code from
  the raw TIFFs plus `config.yaml`/`foci_params.yaml` alone.
- **Packaged-app equivalence gate:** `verify_frozen_equivalence.py` compares a
  frozen-app run folder against a source-Python run folder (per-step CSVs +
  workbook sheets) and exits nonzero on any numeric mismatch.

