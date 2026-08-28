# Methods

*MED1 / RNAPOLII / PLA foci colocalization pipeline. Author: Nicholas Pinette
(Vancouver Prostate Centre / Lallous Lab). Written to be pasted, in whole or in
part, into a paper or thesis Methods section (see "Software & AI assistance"
and "Software dependencies and citations" below for the disclosure and
citations that should accompany any use of this text).*

## Imaging and image handling

Cells were imaged as single-Z-slice, deconvolved three-channel confocal images
(16-bit, channel order DAPI, GFP-tagged androgen receptor variant 7 (AR-V7),
red-channel partner), exported as multi-channel OME-TIFFs. The isotropic XY
pixel size (0.0788 µm/px for this dataset) was read from each file's own
OME-XML `PhysicalSizeX` metadata where present, with a constant of the same
value as a fallback; this single per-file value is the sole source for every
subsequent physical-unit (µm, µm²) conversion. Two biological replicates (or
as many as an assay provides) were analyzed for each of three assays (MED1,
RNA polymerase II (RNAPOLII), and a proximity ligation assay (PLA)), performed
in 22Rv1 prostate cancer cells against the same GFP-tagged AR-V7 construct,
comparing vehicle (VEH) and DHT (dihydrotestosterone) treatment.
Replicates were never pooled: every aggregate statistic and plot keeps
replicates separate, and treatment comparisons are made within a replicate.

## Nucleus selection

Nuclei were not segmented or otherwise selected algorithmically. Each analyzed
nucleus is a region hand-outlined by the analyst in cellSens (a closed red
contour drawn on a DAPI-plus-merge background), exported as an annotated overlay
image alongside the raw acquisition. That hand-drawn selection constitutes the
sole nucleus-inclusion criterion and quality-control step; no automated
detection, thresholding, or exclusion criteria were applied to nucleus choice.
The red outline was recovered computationally from the overlay image by colour
segmentation (pure-red pixels, thresholded in RGB space) followed by a two-pass
morphological closing-and-fill: outlines that were already a closed loop were
filled directly, and only the remaining, incompletely closed fragments received
a small morphological closing operation before filling. This two-pass design
prevents two separate, closely spaced hand-drawn nuclei from being merged into
a single region, which a single-pass closing at a fixed radius can otherwise
do. A size filter (nucleus area between empirically set bounds) then separates
genuine filled nucleus outlines from unrelated background debris that can pass
the colour threshold. As an internal consistency check, the same procedure was
applied to the nucleus outline independently re-drawn in each of the two foci
overlay exports (see below), and the overlap between that outline and the
canonical selection was logged; this check is informational only and never
alters which nucleus is analyzed.

## Foci source: cellSens ingest or automated detection

Puncta ("foci") for the GFP channel and the assay's red-channel partner were
identified by either of two independent methods, selected per channel
(`cellsens`, `detected`, or `both`, evaluated in parallel and never merged
into one measurement). Unless otherwise stated, the `cellsens` ingest method
below was used throughout.

### cellSens foci ingest

Foci were detected upstream by cellSens's own image-analysis routine and
exported as annotated overlay images
in which foci are marked by small, colour-coded circular markers on the raw
channel background (purple markers for GFP foci, cyan markers for red-channel
foci) within the same hand-drawn nucleus outline described above. This pipeline
recovers those markers by colour segmentation of the overlay image (RGB
thresholds tuned against representative real exports), which yields, for each
channel, a binary foci mask.

Two corrections were applied to each individual foci mask before any
measurement: (1) each connected foci region was closed with a small
morphological closing operation and then filled, independently and in isolation
from every other focus, because a subset of larger foci markers in the cellSens
export are rendered as a hollow ring (the rim only) rather than a filled disc;
left uncorrected, a hollow marker biases both its own area and, more
importantly, which pixels are counted as belonging to that focus for the
overlap and intensity measurements below. Because each focus is closed within a
crop restricted to that focus's own pixels, closely spaced but distinct foci
cannot be merged by this step regardless of the closing radius used. (2)
Markers were excluded if their filled area fell outside an empirically set
size range, or if their filled-shape circularity (4π·area/perimeter²) fell
below a minimum threshold; both criteria remove antialiasing artifacts and
implausible marker shapes without altering genuine circular puncta. Each
resulting focus was assigned to whichever hand-selected nucleus contained its
centroid; a focus whose centroid fell outside every selected nucleus was
excluded rather than assigned to the nearest one.

### Automated foci detection

As an alternative to cellSens ingest, foci were optionally detected directly
from the raw channel, restricted to the same hand-selected nucleus mask
described above, using a locally adaptive threshold (mirroring cellSens's own
adaptive-threshold behaviour) applied to the unmodified raw crop, never a
background-subtracted one, which would make the local threshold trivially
permissive. A white top-hat transform of the same crop was computed
separately, purely to seed local intensity maxima and to score each
candidate's local prominence; a marker-controlled watershed transform, seeded
from those maxima, then split touching puncta so that closely spaced but
distinct foci were not merged. Each resulting candidate region was retained
only if its area fell within an empirically set range, its shape circularity
(4π·area/perimeter², the same formula used for cellSens marker filtering
above) cleared a minimum threshold, and its top-hat prominence cleared a
minimum threshold, together restricting the result to round, discrete puncta
and excluding ragged or diffuse background regions. The intensity-floor and
prominence thresholds were set empirically, by comparing the peak-intensity
and prominence distributions of cellSens-confirmed real foci against the
surrounding background nucleoplasm across a sample of real nuclei, rather than
assumed a priori. This method was intended to recover genuine faint puncta
that cellSens's own adaptive threshold sometimes did not mark, and its output
was inspected against cellSens's own markers, over the raw channel, before
being trusted for quantification.

## Intensity measurement

All quantitative intensity values reported by this pipeline (per-focus mean
and integrated intensity, and every colocalization statistic below) are
computed exclusively from the raw 16-bit OME-TIFF pixel values, read at the
pixel coordinates defined by the masks described above. The cellSens overlay
images are used only for their geometry (the location of the nucleus boundary
and of each focus); their 8-bit, contrast-stretched RGB pixel values are never
read as, or substituted for, intensity data at any stage of the analysis. Where
an overlay image's pixel dimensions did not exactly match its paired raw TIFF,
that image pair was excluded from analysis and logged, rather than being
rescaled to fit.

## Colocalization

Colocalization between the GFP and red-channel-partner foci masks was computed
per nucleus, restricted to those two foci masks, never as a whole-channel or
whole-nucleus intensity correlation, and never between a foci mask and the
raw, unmasked signal of the other channel. Two independent, complementary
definitions were computed, both evaluated in both directions (GFP-referenced
and partner-referenced):

**Object-based overlap.** For each focus in one channel, the fraction of that
focus's own pixel area covered by the union of all foci in the other channel
was computed; a focus was scored as colocalized if this fraction met or
exceeded a fixed threshold (0.3, i.e. at least 30% area overlap). Using the
union of the other channel's foci, rather than requiring overlap with a single
best-matching partner focus, correctly credits a focus that is jointly covered
by two or more smaller foci on the other side. This metric is a measure of
mask geometry only and does not use raw-TIFF intensity.

**Masked-pixel Manders' coefficients and Pearson's correlation.** Restricted to
the union of both channels' foci pixels within a nucleus (i.e., excluding
background and non-focal nucleoplasm entirely), Manders' M1 was computed as the
fraction of total raw GFP intensity within GFP foci that falls at a pixel also
called a red-channel-partner focus; M2 is the symmetric partner-referenced
quantity. The Manders' Overlap Coefficient (MOC; the "R = Overlap Coefficient"
quantity reported by cellSens) was computed over the same pixel population as
sum(Gi·Ri) / sqrt(sum(Gi²)·sum(Ri²)), with no mean subtraction. It is distinct from
both M1/M2 and from Pearson's correlation coefficient, which was computed over
raw GFP and red-channel-partner intensity values at every pixel belonging to a
focus in either channel (the union), not restricted to pixels called a focus
in both. Because this correlation is evaluated only over a sparse,
focus-restricted pixel population rather than the whole nucleus, a negative
value under low object-level overlap is an expected consequence of the
metric's construction (pixels that are a focus in only one channel contribute
near-zero signal from the other channel) and should not, on its own, be
interpreted as evidence of true anti-colocalization.

## Randomization null test

Because GFP foci substantially outnumber the red-channel partner's in this
dataset, raw overlap values alone do not indicate whether the observed
colocalization exceeds what random spatial placement of the same foci would
produce by chance. A per-nucleus Monte Carlo null distribution was therefore
built by repeatedly re-randomizing the positions of GFP foci within that
nucleus's own selected-ROI mask while holding the red-channel-partner foci
fixed (the analysis' reference channel), following the recommended approach
for finite-size, variably-sized condensates: each GFP focus was translated as
a rigid whole (preserving its exact pixel footprint and area, changing only
its position) to a position drawn uniformly at random from every position at
which its entire footprint remains inside the nucleus mask (solved exactly per
focus via FFT cross-correlation between the focus's binary footprint and the
nucleus mask, rather than by rejection sampling), with the additional
constraint that randomized GFP foci may not overlap one another within a
single draw, reflecting the expectation that AR-V7/MED1 condensates do not
occupy the same physical space. This was enforced by attempting a bounded
number of random valid placements per focus before falling back to an exhaustive
search of every remaining valid position for one that is genuinely free of
already-placed foci in that draw; a focus is placed in spite of an overlap
only when no overlap-free position exists anywhere in the nucleus for that
draw (a genuine consequence of high focus density relative to nucleus area),
and such forced overlaps are recorded and reported per nucleus (the fraction
of draws requiring one, and the mean number per draw) rather than silently
permitted or discarded. 10,000 such randomized configurations were drawn per
nucleus (seeded, reproducible), and five quantities were scored on each
draw from the same randomized configuration:
the object-based overlap fraction (as defined above); the Manders' Overlap
Coefficient, with each translated focus carrying its own raw-TIFF intensity
values to its new location and evaluated against the fixed red-channel
intensity at that location; Manders' M1 and M2, computed with the identical
masked-pixel definitions used for the observed values but referenced against
each draw's moved-GFP arrangement rather than the true one (a distinct null
from the Costes' intensity-scramble M1 test described below: this one asks
whether the observed spatial arrangement of GFP foci, not just their overall
intensity distribution, explains the overlap); and the nearest-neighbour
distance from each red focus to the nearest randomized GFP focus centroid,
together with the fraction of red foci within a fixed distance threshold
(0.25 µm) of the nearest GFP focus. For each of these five quantities, the
observed value was compared to its null distribution as a z-score ((observed
− null mean) / null SD), an empirical p-value (the fraction of randomized
draws at least as extreme as the observed value, with the direction of
"extreme" and the enrichment ratio defined so that enrichment > 1 always
indicates more colocalization than chance for that metric, whether the metric
itself increases or decreases with colocalization), and an enrichment ratio.

As a complementary test of the intensity correlation itself, addressing
whether the observed correlation could arise merely from the GFP channel's
much greater density rather than genuine association, Costes' randomization
was additionally applied to Pearson's correlation coefficient and Manders' M1:
the raw GFP intensity field was spatially scrambled in blocks approximately
the size of the optical point-spread function (3 pixels at this dataset's
pixel size), preserving local intensity structure within each block while
destroying its spatial position relative to the fixed red channel, and
Pearson's r / M1 were recomputed via the same masked-pixel definitions above
on each of 2,000 such scrambles. Costes' significance convention is the
fraction of scrambled draws falling below the observed value; a value at or
above 0.95 indicates the observed correlation exceeds chance. (M2 is
invariant under this scrambling by construction, since it depends only on
red-channel-partner intensity at positions that never move, and is reported
for completeness rather than as a meaningful chance-corrected quantity.)

As a validation check rather than a per-nucleus statistic, a Van Steensel
cross-correlation function was computed once for a representative nucleus per
replicate/treatment group per assay: the GFP channel was shifted relative to
the fixed red channel across a range of pixel offsets and Pearson's r computed
at each offset. A correlation peak at zero shift, falling off symmetrically on
either side, supports genuine spatial colocalization rather than a chromatic
or channel-registration artifact; a peak offset from zero would instead
indicate such an artifact.

For communication and quality-review purposes (not a distinct statistical
method), the object-overlap null test above was additionally rendered as an
interactive animation for every nucleus (`randomization.viz.nuclei: all`):
every 100th of the 10,000 randomized draws was captured (GFP focus
positions, per-focus overlap-with-red flags, and that draw's object-overlap
value), directly from the same randomization pass used for the statistics
themselves, so an animated draw's displayed value is guaranteed to match its
corresponding entry in the reported null distribution. Each GFP and
red-channel-partner focus is drawn with its own exact traced pixel footprint
(the same rigid shape translated during the randomization itself), not a
uniform circle or radius approximation, so the animation's visual footprints
match the real segmented foci exactly; only their positions change between
the observed frame and each randomized draw. This produces no new numbers
and does not alter the object-overlap, MOC, nearest-neighbour, or Costes
results reported above; it is a visual aid layered on top of them, viewed in
the checkpoint viewer described in the README.

## Aggregation and statistics

Per-nucleus colocalization metrics were aggregated to the per-image level (mean
across all analyzed nuclei in that image) and to the per-group (replicate ×
treatment) level, the latter computed both as a pooled mean across all nuclei
and as a mean of per-image means; the latter avoids pseudoreplication, since
multiple nuclei from the same image are not independent observations, and is
the basis for the statistical comparison below. Vehicle versus DHT treatment
was compared within each biological replicate separately, never pooling
replicates, using Welch's t-test (unequal-variance two-sample t-test) on
image-level mean values. With few biological replicates this comparison is
exploratory and is not presented as a definitive hypothesis test. A second,
separate comparison, pooling every replicate's images together, is drawn on
the combined-replicate summary plots (all replicates overlaid in one VEH/DHT
pair of columns); this is a visualization convenience, not a substitute for
the per-replicate result, and is reported as its own, separately-labeled test.

For the six null-tested metrics that have both an observed value and a
per-nucleus chance expectation (object overlap, MOC, Manders' M1/M2 in object
mode, and both nearest-neighbour readouts; see
[Randomization null test](#randomization-null-test)), a second statistical
comparison asks whether the observed value is itself significantly above or
below chance: a paired t-test (`scipy.stats.ttest_rel`) between each
nucleus's own observed value and that same nucleus's own null mean, since the
two are not independent samples: they are the same nucleus's real
arrangement versus its own 10,000-draw average. This paired test is reported
per (replicate, treatment) group and, on the combined-replicate plots, pooled
across replicates within each treatment, exactly mirroring the VEH-vs-DHT
split above.

Both comparisons are rendered directly on the summary plots: bars (mean ±
SEM of per-image means) with individual nuclei overlaid as jittered points,
a black significance bracket for VEH-vs-DHT (Welch's t-test) and, on the
observed-vs-randomized overlay plots, an additional blue bracket for
observed-vs-chance (the paired t-test above), each bracket labeled with the
standard `ns`/`*`/`**`/`***`/`****` convention at `stats.alpha` (default
0.05) and its usual 5×/50×/500× tiers, not a raw p-value. Every plot is
written in two variants (with these brackets, and a "clean" version with
them stripped), and the checkpoint viewer's Stats toggle switches between
the two (default: on); this changes only which pre-rendered image is shown,
never the underlying numbers, which are identical either way and also
reported in full in the XLSX stats sheet.

## Software & AI assistance

This analysis pipeline was designed, parameterized, and validated by N.
Pinette. An AI coding assistant (Claude Code, Anthropic) was used for portions
of the implementation; all scientific decisions, parameter choices, and
validation of correctness are the author's.

## Software dependencies and citations

Analysis was performed in Python 3.12. Image processing, array computation,
and colocalization statistics used NumPy (Harris et al., *Nature* 585,
357–362, 2020), SciPy (Virtanen et al., *Nature Methods* 17, 261–272, 2020),
and scikit-image (van der Walt et al., *PeerJ* 2:e453, 2014); tabular data
handling used pandas (McKinney, *Proc. 9th Python in Science Conf.*, 56–61,
2010); figures used Matplotlib (Hunter, *Computing in Science & Engineering*
9(3), 90–95, 2007) and matplotlib-scalebar; raw image I/O used tifffile
(Gohlke, Zenodo, doi:10.5281/zenodo.6795860); the compiled results workbook
used openpyxl. Exact pinned versions are listed in this repository's
`requirements.txt` / `environment.yml` and in the "Dependencies, versions, and
citations" section of `README.md`.
