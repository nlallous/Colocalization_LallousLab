"""pytest tests for step4_aggregate.py's title-free, paper-style figure
changes: the significance-bracket end-tick toggle, the display-only
VEH/DHT tick relabelling, and the fixed [0, 1] y axis with its no-clip
autoscale guard.
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)
"""

from __future__ import annotations

import sys
from pathlib import Path

import matplotlib
import pytest

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import step4_aggregate as s4  # noqa: E402


def test_paper_treatment_display_maps_veh_dht_and_falls_back():
    assert s4._PAPER_TREATMENT_DISPLAY["VEH"] == "-DHT"
    assert s4._PAPER_TREATMENT_DISPLAY["DHT"] == "+DHT"
    # Anything else is not in the map at all, so callers must .get(t, t):
    # a raw, unmapped treatment name is left exactly as it is, never dropped.
    assert "SHAM" not in s4._PAPER_TREATMENT_DISPLAY


def test_end_ticks_false_draws_a_bare_line_not_a_bracket():
    fig, ax = plt.subplots()
    brackets = [(0, 1, "***", "black")]

    artists_with_ticks, _ = _add_and_measure(ax, brackets, end_ticks=True)
    for a in artists_with_ticks:
        a.remove()
    artists_bare, _ = _add_and_measure(ax, brackets, end_ticks=False)

    # end_ticks=True draws a 4-point path (up, across, down); end_ticks=False
    # draws a bare 2-point horizontal line. The bracket's own line is always
    # the first artist (the stars label is the second).
    assert len(artists_with_ticks[0].get_xdata()) == 4
    assert len(artists_bare[0].get_xdata()) == 2
    plt.close(fig)


def _add_and_measure(ax, brackets, end_ticks):
    return s4._add_significance_brackets(ax, brackets, end_ticks=end_ticks)


def test_no_title_left_after_bracket_helpers_run():
    fig, ax = plt.subplots()
    ax.bar([0, 1], [1.0, 2.0])
    s4._add_significance_brackets(ax, [(0, 1, "**", "black")])
    assert ax.get_title() == ""
    plt.close(fig)


def test_bounded_unit_interval_metrics_covers_moc_m1_m2_and_overlap_fractions_only():
    for name in ("moc", "M1", "M2", "m1_object", "m2_object", "obj_overlap",
                 "fraction_gfp_overlapping", "fraction_partner_overlapping",
                 "area_overlap_fraction_of_gfp", "area_overlap_fraction_of_partner"):
        assert name in s4.BOUNDED_UNIT_INTERVAL_METRICS, name
    # Never bounded: masked-pixel Pearson's r (can be genuinely negative),
    # enrichment ratios, z-scores, and the raw nearest-neighbour distance.
    for name in ("pearson_r", "moc_enrichment", "moc_z", "m1_object_z", "nn_mean_um", "nn_within_frac"):
        assert name not in s4.BOUNDED_UNIT_INTERVAL_METRICS, name


def test_max_plotted_value_uses_dots_not_just_bar_top():
    # A dot at 0.9 is the true max even though the bar (mean 0.5) plus its
    # SEM (small) would land well below it; the guard must check dots.
    nuc_vals = [0.1, 0.2, 0.9]
    img_vals = [0.45, 0.55]
    assert s4._max_plotted_value(nuc_vals, img_vals) == pytest.approx(0.9)


def test_finish_axis_pins_zero_to_one_for_bounded_metric_within_range(tmp_path):
    fig, ax = plt.subplots()
    ax.bar([0, 1], [0.3, 0.6])
    log_path = tmp_path / "log.txt"
    log_path.write_text("")
    artists, orig_ylim = s4._finish_axis_and_brackets(
        ax, "moc", overall_max=0.9, brackets_with_tallest=[], end_ticks=True,
        figure_name="moc.png", log_path=log_path,
    )
    assert ax.get_ylim() == (0.0, 1.0)
    assert list(ax.get_yticks()) == [0.0, 0.2, 0.4, 0.6, 0.8, 1.0]
    assert log_path.read_text() == ""
    plt.close(fig)


def test_finish_axis_autoscales_and_warns_when_bounded_metric_exceeds_one(tmp_path):
    fig, ax = plt.subplots()
    ax.bar([0], [1.4])
    log_path = tmp_path / "log.txt"
    log_path.write_text("")
    s4._finish_axis_and_brackets(
        ax, "moc", overall_max=1.4, brackets_with_tallest=[], end_ticks=True,
        figure_name="moc_obs_vs_random_DHT.png", log_path=log_path,
    )
    y0, y1 = ax.get_ylim()
    # Autoscaled, not pinned: the top must actually accommodate 1.4, not be
    # silently clipped at 1.0.
    assert y1 > 1.0
    logged = log_path.read_text()
    assert "moc_obs_vs_random_DHT.png" in logged
    assert "moc" in logged
    assert "1.4" in logged
    plt.close(fig)


def test_finish_axis_never_pins_an_unbounded_metric(tmp_path):
    fig, ax = plt.subplots()
    ax.bar([0, 1], [0.3, 0.6])
    log_path = tmp_path / "log.txt"
    log_path.write_text("")
    s4._finish_axis_and_brackets(
        ax, "moc_enrichment", overall_max=0.9, brackets_with_tallest=[], end_ticks=True,
        figure_name="moc_enrichment.png", log_path=log_path,
    )
    assert ax.get_ylim() != (0.0, 1.0)
    assert log_path.read_text() == ""
    plt.close(fig)


def test_fixed_top_bracket_never_exceeds_the_ceiling():
    fig, ax = plt.subplots()
    ax.set_ylim(0, 1)
    # A dot at 0.99 leaves no room for a line drawn just above it before
    # hitting the axis edge; must clamp so nothing, line or text, reaches
    # or crosses top=1.0.
    artists = s4._add_significance_brackets_fixed_top(ax, [(0, 1, "****", "black", 0.99)], top=1.0)
    line, text = artists
    assert max(line.get_ydata()) < 1.0
    assert text.get_position()[1] < 1.0
    plt.close(fig)


def test_fixed_top_bracket_sits_just_above_a_short_dot():
    fig, ax = plt.subplots()
    ax.set_ylim(0, 1)
    # Plenty of headroom below a dot at 0.5: the line sits just above it,
    # not pinned to the top-of-axis fallback.
    artists = s4._add_significance_brackets_fixed_top(ax, [(0, 1, "**", "black", 0.5)], top=1.0)
    line, _text = artists
    assert min(line.get_ydata()) == pytest.approx(0.53)
    plt.close(fig)
