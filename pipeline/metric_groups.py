"""Canonical metric-family grouping for Step 5's summary graphs.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

One group per underlying quantity — its own raw/observed plot from
step4_aggregate.py's KEY_METRICS, plus that same quantity's
obs_vs_random/enrichment/z trio from RANDOMIZATION_BASE_METRICS, if any — in
sensible variant order (observed -> obs_vs_random -> enrichment -> z).
Exhaustive over the current stem set, not inferred by regex.

Used by pipeline/figures_layout.py to file each graph under
figures/graphs/<slug>/. The SAME grouping is mirrored (JS can't import this
module across the language boundary) in viewer/index.html's
STEP4_METRIC_GROUPS, which groups Step 5's sidebar the same way — keep both
in sync if step4_aggregate.py's KEY_METRICS / RANDOMIZATION_BASE_METRICS ever
change.
"""

from __future__ import annotations

METRIC_GROUPS: list[tuple[str, str, list[str]]] = [
    # (slug, display title, [base stems in this group's own display order])
    ("moc", "MOC", ["moc", "moc_obs_vs_random", "moc_enrichment", "moc_z"]),
    (
        "object_overlap",
        "Object overlap",
        [
            "fraction_gfp_overlapping",
            "fraction_partner_overlapping",
            "area_overlap_fraction_of_gfp",
            "area_overlap_fraction_of_partner",
            "obj_overlap_obs_vs_random",
            "obj_overlap_enrichment",
            "obj_overlap_z",
        ],
    ),
    ("m1", "M1", ["M1", "m1_object_obs_vs_random", "m1_object_enrichment", "m1_object_z"]),
    ("m2", "M2", ["M2", "m2_object_obs_vs_random", "m2_object_enrichment", "m2_object_z"]),
    (
        "nearest_neighbour",
        "Nearest neighbour",
        [
            "nn_mean_um_obs_vs_random",
            "nn_mean_um_enrichment",
            "nn_mean_um_z",
            "nn_within_frac_obs_vs_random",
            "nn_within_frac_enrichment",
            "nn_within_frac_z",
        ],
    ),
    ("pearson", "Pearson’s r", ["pearson_r"]),
]

_BASE_TO_SLUG: dict[str, str] = {base: slug for slug, _title, bases in METRIC_GROUPS for base in bases}


def base_stem(stem: str) -> str:
    """Strips the "combined__" prefix (if present) — the same stem a
    per-replicate and combined-replicate graph share, e.g. "combined__moc"
    and "moc" both base to "moc".
    """
    return stem[len("combined__") :] if stem.startswith("combined__") else stem


def group_slug_for_stem(stem: str) -> str:
    """Folder-safe slug for one step4_summary stem — "other" for anything not
    in METRIC_GROUPS (never raises, never silently drops a file — see
    figures_layout.organize_graphs_by_metric).
    """
    return _BASE_TO_SLUG.get(base_stem(stem), "other")
