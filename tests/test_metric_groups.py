"""pytest tests for pipeline/metric_groups.py.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from pipeline import metric_groups  # noqa: E402


def test_base_stem_strips_combined_prefix():
    assert metric_groups.base_stem("combined__moc") == "moc"
    assert metric_groups.base_stem("moc") == "moc"


def test_every_real_step4_stem_is_grouped_not_other():
    """The exhaustive real stem list (26 base names, per step4_aggregate.py's
    KEY_METRICS + RANDOMIZATION_BASE_METRICS) — none should fall into "other".
    """
    real_stems = [
        "moc", "moc_obs_vs_random", "moc_enrichment", "moc_z",
        "fraction_gfp_overlapping", "fraction_partner_overlapping",
        "area_overlap_fraction_of_gfp", "area_overlap_fraction_of_partner",
        "obj_overlap_obs_vs_random", "obj_overlap_enrichment", "obj_overlap_z",
        "M1", "m1_object_obs_vs_random", "m1_object_enrichment", "m1_object_z",
        "M2", "m2_object_obs_vs_random", "m2_object_enrichment", "m2_object_z",
        "nn_mean_um_obs_vs_random", "nn_mean_um_enrichment", "nn_mean_um_z",
        "nn_within_frac_obs_vs_random", "nn_within_frac_enrichment", "nn_within_frac_z",
        "pearson_r",
    ]
    assert len(real_stems) == 26
    for stem in real_stems:
        assert metric_groups.group_slug_for_stem(stem) != "other", stem
        assert metric_groups.group_slug_for_stem("combined__" + stem) != "other", stem


def test_grouping_matches_expected_metric():
    assert metric_groups.group_slug_for_stem("moc_z") == "moc"
    assert metric_groups.group_slug_for_stem("combined__M1") == "m1"
    assert metric_groups.group_slug_for_stem("m2_object_z") == "m2"
    assert metric_groups.group_slug_for_stem("fraction_gfp_overlapping") == "object_overlap"
    assert metric_groups.group_slug_for_stem("nn_within_frac_z") == "nearest_neighbour"
    assert metric_groups.group_slug_for_stem("pearson_r") == "pearson"


def test_unknown_stem_falls_back_to_other_not_dropped():
    assert metric_groups.group_slug_for_stem("some_future_metric") == "other"
    assert metric_groups.group_slug_for_stem("combined__some_future_metric") == "other"


def test_variant_order_within_each_group_is_observed_then_chance_tests():
    """"observed -> obs_vs_random -> enrichment -> z", checked per underlying
    raw metric — a group can bundle more than one raw metric together (e.g.
    "Nearest neighbour" = nn_mean_um's own trio THEN nn_within_frac's own
    trio), so this checks each metric's own run of variants is internally
    ordered, not that the WHOLE group's bases list is one global sequence.
    """
    suffix_rank = {"_obs_vs_random": 0, "_enrichment": 1, "_z": 2}

    def raw_metric_and_rank(base: str) -> tuple[str, int]:
        for suf, rank in suffix_rank.items():
            if base.endswith(suf):
                return base[: -len(suf)], rank
        return base, -1  # the bare/raw metric name itself, always first

    for _slug, _title, bases in metric_groups.METRIC_GROUPS:
        ranks_by_metric: dict[str, list[int]] = {}
        for b in bases:
            metric, rank = raw_metric_and_rank(b)
            ranks_by_metric.setdefault(metric, []).append(rank)
        for metric, ranks in ranks_by_metric.items():
            assert ranks == sorted(ranks), (metric, bases)
