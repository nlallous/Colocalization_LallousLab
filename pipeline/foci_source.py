"""Resolves config.yaml's per-channel `foci_source` (cellsens/detected/both) into
the concrete set of (gfp_source, partner_source) combinations one pipeline run
actually needs to produce.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

A channel set to "both" contributes both sources to the combination; two channels
each independently selectable means the full set is the cross product of each
channel's own source list — usually 1 combination (both channels a plain single
source, the default), sometimes 2 (one channel "both", the other a single source),
rarely 4 (both channels "both"). Never more than that: there are only two sources.

Exactly one combination is the common case this pipeline has always had (both
channels "cellsens") — that one combination's `label` is `None`, and every step
script writes it to the plain, unlabeled paths (`step2_foci/`, `step3_coloc/`,
`step3_randomization/`) exactly as before this feature existed, so "cellSens path
unchanged by default" is true at the folder-name level, not just the numbers.
Only when a run genuinely produces more than one combination do the extra ones
get their own `_<label>`-suffixed sibling folders, so two combinations' outputs
can never collide or silently overwrite each other.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

SOURCES = ("cellsens", "detected")


@dataclass(frozen=True)
class FociSourceVariant:
    gfp: str  # "cellsens" | "detected"
    partner: str  # "cellsens" | "detected"
    label: str | None  # None iff this is the run's only variant

    def step_dir(self, run_dir: Path, base_name: str) -> Path:
        """`run_dir/base_name` for the plain (single-variant) case, or
        `run_dir/{base_name}_{label}` when this run has more than one variant —
        the one place every step script (2, 3, 3b, 4) decides where a given
        variant's own output lives, so they can never disagree.
        """
        name = base_name if self.label is None else f"{base_name}_{self.label}"
        return run_dir / name


def _sources_for(channel_value: str) -> tuple[str, ...]:
    return SOURCES if channel_value == "both" else (channel_value,)


def resolve_variants(foci_source_cfg: dict[str, str]) -> list[FociSourceVariant]:
    """Every (gfp_source, partner_source) combination this run's `foci_source`
    config actually needs, in a fixed deterministic order (gfp cellsens-before-
    detected, then partner cellsens-before-detected) so a run's variant list —
    and therefore its folder names — never depends on dict/set iteration order.

    A label names only the channel(s) actually configured "both" — the ones a
    variant can differ on — not every channel's value: with the common case
    (one channel "both", the other pinned to a single source), a variant's
    label is simply that one channel's own source name for it ("cellsens" /
    "detected"), matching the plain vocabulary the rest of this feature uses
    (e.g. render.py's `step2_foci_detected` naming below). Only the rare case
    of BOTH channels set to "both" — where a label naming just one channel
    would be ambiguous — falls back to naming both explicitly.
    """
    varying = [ch for ch in ("gfp", "partner") if foci_source_cfg[ch] == "both"]
    gfp_sources = _sources_for(foci_source_cfg["gfp"])
    partner_sources = _sources_for(foci_source_cfg["partner"])
    combos = [(g, p) for g in gfp_sources for p in partner_sources]
    single = len(combos) == 1

    variants = []
    for gfp_source, partner_source in combos:
        if single:
            label = None
        elif len(varying) == 1:
            label = gfp_source if varying[0] == "gfp" else partner_source
        else:
            label = f"gfp-{gfp_source}_partner-{partner_source}"
        variants.append(FociSourceVariant(gfp=gfp_source, partner=partner_source, label=label))
    return variants
