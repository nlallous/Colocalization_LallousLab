#!/usr/bin/env python3
"""Sanity tests for pipeline/foci_source.py's variant-resolution logic.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

No pytest dependency — run directly:
    python3 tests/test_foci_source.py
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import foci_source  # noqa: E402

FAILURES: list[str] = []


def check(condition: bool, message: str) -> None:
    if not condition:
        FAILURES.append(message)
        print(f"FAIL: {message}")
    else:
        print(f"ok: {message}")


def test_default_both_cellsens_is_one_unlabeled_variant():
    variants = foci_source.resolve_variants({"gfp": "cellsens", "partner": "cellsens"})
    check(len(variants) == 1, f"exactly one variant (got {len(variants)})")
    check(variants[0].label is None, f"label is None for the sole default variant (got {variants[0].label!r})")
    check(variants[0].gfp == "cellsens" and variants[0].partner == "cellsens", "both channels cellsens")


def test_single_channel_detected_is_still_one_unlabeled_variant():
    """A deliberate single-source switch (not "both") stays unlabeled — same
    reasoning as any other config knob change, see module docstring.
    """
    variants = foci_source.resolve_variants({"gfp": "detected", "partner": "cellsens"})
    check(len(variants) == 1, f"exactly one variant (got {len(variants)})")
    check(variants[0].label is None, "label is None even though gfp=detected (not 'both')")
    check(variants[0].gfp == "detected" and variants[0].partner == "cellsens", "gfp detected, partner cellsens")


def test_one_channel_both_gives_two_labeled_variants():
    variants = foci_source.resolve_variants({"gfp": "cellsens", "partner": "both"})
    check(len(variants) == 2, f"exactly two variants (got {len(variants)})")
    labels = sorted(v.label for v in variants)
    check(labels == ["cellsens", "detected"], f"labels are cellsens/detected (got {labels})")
    for v in variants:
        check(v.gfp == "cellsens", f"gfp stays cellsens in variant {v}")
    partner_sources = sorted(v.partner for v in variants)
    check(partner_sources == ["cellsens", "detected"], f"partner varies across the two (got {partner_sources})")


def test_both_channels_both_gives_four_variants_no_collisions():
    variants = foci_source.resolve_variants({"gfp": "both", "partner": "both"})
    check(len(variants) == 4, f"exactly four variants (got {len(variants)})")
    labels = {v.label for v in variants}
    check(len(labels) == 4, f"every variant has a distinct label (got {labels})")
    combos = {(v.gfp, v.partner) for v in variants}
    check(
        combos == {("cellsens", "cellsens"), ("cellsens", "detected"), ("detected", "cellsens"), ("detected", "detected")},
        f"all four gfp x partner combinations present (got {combos})",
    )


def test_only_the_varying_channel_names_the_label():
    """gfp is the only channel set to "both" here (partner stays pinned at
    cellsens) — the label should name just gfp's own source per variant, the
    same simple vocabulary the spec itself uses ("foci_source=cellsens vs
    detected"), not a verbose per-channel breakdown.
    """
    variants = foci_source.resolve_variants({"gfp": "both", "partner": "cellsens"})
    labels = sorted(v.label for v in variants)
    check(labels == ["cellsens", "detected"], f"labels name only the varying channel (got {labels})")


def test_both_channels_both_uses_explicit_per_channel_labels():
    """When BOTH channels vary, a single-word label would be ambiguous (which
    channel does "detected" refer to?) — falls back to naming both.
    """
    variants = foci_source.resolve_variants({"gfp": "both", "partner": "both"})
    mixed = [v for v in variants if v.gfp == "detected" and v.partner == "cellsens"]
    check(len(mixed) == 1, "exactly one detected-gfp/cellsens-partner variant")
    check(
        mixed[0].label == "gfp-detected_partner-cellsens",
        f"mixed variant gets an explicit per-channel label (got {mixed[0].label!r})",
    )


def test_step_dir_unlabeled_vs_labeled():
    run_dir = Path("/tmp/some_run")
    plain = foci_source.FociSourceVariant(gfp="cellsens", partner="cellsens", label=None)
    check(
        plain.step_dir(run_dir, "step2_foci") == run_dir / "step2_foci",
        "unlabeled variant writes to the plain step dir name",
    )
    labeled = foci_source.FociSourceVariant(gfp="detected", partner="detected", label="detected")
    check(
        labeled.step_dir(run_dir, "step2_foci") == run_dir / "step2_foci_detected",
        "labeled variant suffixes the step dir name",
    )


def test_variant_order_is_deterministic():
    a = foci_source.resolve_variants({"gfp": "both", "partner": "both"})
    b = foci_source.resolve_variants({"gfp": "both", "partner": "both"})
    check(
        [(v.gfp, v.partner) for v in a] == [(v.gfp, v.partner) for v in b],
        "resolving the same config twice yields the same variant order",
    )


def main() -> None:
    test_default_both_cellsens_is_one_unlabeled_variant()
    test_single_channel_detected_is_still_one_unlabeled_variant()
    test_one_channel_both_gives_two_labeled_variants()
    test_both_channels_both_gives_four_variants_no_collisions()
    test_only_the_varying_channel_names_the_label()
    test_both_channels_both_uses_explicit_per_channel_labels()
    test_step_dir_unlabeled_vs_labeled()
    test_variant_order_is_deterministic()
    if FAILURES:
        print(f"\n{len(FAILURES)} failure(s)")
        sys.exit(1)
    print("\nAll foci_source sanity tests passed.")


if __name__ == "__main__":
    main()
