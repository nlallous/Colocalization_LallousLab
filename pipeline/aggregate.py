"""Aggregation (nucleus -> image -> group) and VEH-vs-DHT statistics — used by
Step 4 (step4_aggregate.py).
Author: Nicholas Pinette (Vancouver Prostate Centre / Lallous Lab)

Two levels of aggregation are reported for every group: pooling every nucleus as
one observation, and averaging within each image first so each image is one
observation. The second avoids pseudoreplication (nuclei within the same image are
not independent samples) and is what VEH-vs-DHT statistics are computed on.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd
from scipy import stats as sp_stats

KEY_METRICS = [
    "fraction_gfp_overlapping",
    "fraction_partner_overlapping",
    "area_overlap_fraction_of_gfp",
    "area_overlap_fraction_of_partner",
    "M1",
    "M2",
    "moc",
    "pearson_r",
]


def aggregate_per_image(nucleus_df: pd.DataFrame, metrics: list[str] = KEY_METRICS) -> pd.DataFrame:
    """Mean of each metric across nuclei within the same image, plus nucleus count."""
    group_cols = ["sample_id", "replicate", "treatment", "image_num"]
    agg = nucleus_df.groupby(group_cols, dropna=False)[metrics].mean().reset_index()
    n_nuclei = nucleus_df.groupby(group_cols, dropna=False).size().reset_index(name="n_nuclei")
    return agg.merge(n_nuclei, on=group_cols)


def _mean_sd_sem_n(values: pd.Series) -> dict[str, float]:
    values = values.dropna()
    n = len(values)
    mean = float(values.mean()) if n else float("nan")
    sd = float(values.std(ddof=1)) if n > 1 else float("nan")
    sem = float(sd / np.sqrt(n)) if n > 1 else float("nan")
    return {"mean": mean, "sd": sd, "sem": sem, "n": n}


def aggregate_per_group(
    nucleus_df: pd.DataFrame, image_df: pd.DataFrame, metrics: list[str] = KEY_METRICS
) -> pd.DataFrame:
    """Mean/SD/SEM/N per (replicate, treatment) group, both aggregation levels."""
    rows = []
    for (replicate, treatment), group in nucleus_df.groupby(["replicate", "treatment"]):
        image_group = image_df[(image_df["replicate"] == replicate) & (image_df["treatment"] == treatment)]
        for metric in metrics:
            pooled = _mean_sd_sem_n(group[metric])
            per_image = _mean_sd_sem_n(image_group[metric])
            rows.append(
                {
                    "replicate": replicate,
                    "treatment": treatment,
                    "metric": metric,
                    "n_images": len(image_group),
                    "nucleus_pooled_mean": pooled["mean"],
                    "nucleus_pooled_sd": pooled["sd"],
                    "nucleus_pooled_sem": pooled["sem"],
                    "nucleus_pooled_n": pooled["n"],
                    "image_averaged_mean": per_image["mean"],
                    "image_averaged_sd": per_image["sd"],
                    "image_averaged_sem": per_image["sem"],
                    "image_averaged_n": per_image["n"],
                }
            )
    return pd.DataFrame(rows)


@dataclass
class VehDhtTestResult:
    replicate: "int | None"  # None = pooled across every replicate (combined-replicate plots only)
    metric: str
    t_statistic: float
    p_value: float
    n_veh: int
    n_dht: int
    mean_veh: float
    mean_dht: float


def welch_ttest_veh_vs_dht(
    image_df: pd.DataFrame, metrics: list[str] = KEY_METRICS
) -> list[VehDhtTestResult]:
    """Welch's t-test (unequal variance) comparing VEH vs DHT on image-level means,
    within each replicate separately — replicates are never pooled together.
    """
    results = []
    for replicate in sorted(image_df["replicate"].unique()):
        rep_df = image_df[image_df["replicate"] == replicate]
        results.extend(_welch_ttest_veh_vs_dht_one(rep_df, metrics, replicate=int(replicate)))
    return results


def welch_ttest_veh_vs_dht_pooled(
    image_df: pd.DataFrame, metrics: list[str] = KEY_METRICS
) -> list[VehDhtTestResult]:
    """Same Welch's t-test, but pooling every replicate's images together —
    the comparison actually drawn on the combined-replicate plots (see
    step4_aggregate.py::build_combined_replicate_plots), which show all
    replicates overlaid in one VEH/DHT pair of columns. A separate,
    explicitly-named function (not a replicate=None special case bolted onto
    welch_ttest_veh_vs_dht) so the per-replicate statistics
    pipeline/aggregate.welch_ttest_veh_vs_dht reports elsewhere (the XLSX
    stats sheet, the per-assay plots) are never silently affected by this.
    """
    return _welch_ttest_veh_vs_dht_one(image_df, metrics, replicate=None)


def _welch_ttest_veh_vs_dht_one(
    df: pd.DataFrame, metrics: list[str], replicate: "int | None"
) -> list[VehDhtTestResult]:
    veh = df[df["treatment"] == "VEH"]
    dht = df[df["treatment"] == "DHT"]
    results = []
    for metric in metrics:
        veh_vals = veh[metric].dropna()
        dht_vals = dht[metric].dropna()
        if len(veh_vals) < 2 or len(dht_vals) < 2:
            t_stat, p_val = float("nan"), float("nan")
        else:
            t_stat, p_val = sp_stats.ttest_ind(veh_vals, dht_vals, equal_var=False)
        results.append(
            VehDhtTestResult(
                replicate=replicate,
                metric=metric,
                t_statistic=float(t_stat),
                p_value=float(p_val),
                n_veh=len(veh_vals),
                n_dht=len(dht_vals),
                # veh_vals/dht_vals are the exact same image-level values the
                # t-test above already drew its two samples from; pandas'
                # own .mean() of an empty Series is nan, matching what an
                # empty group should report, so no separate empty check.
                mean_veh=float(veh_vals.mean()),
                mean_dht=float(dht_vals.mean()),
            )
        )
    return results


@dataclass
class ObservedVsRandomTestResult:
    replicate: "int | None"  # None = pooled across every replicate (combined-replicate plots only)
    treatment: str
    metric: str
    t_statistic: float
    p_value: float
    n: int


def paired_ttest_observed_vs_random(
    nucleus_df: pd.DataFrame, base_metrics: dict[str, tuple[str, str]], pooled: bool = False
) -> list[ObservedVsRandomTestResult]:
    """Paired t-test, per (replicate, treatment) group, of each nucleus's own
    observed value against that SAME nucleus's own null-mean (chance
    expectation) — `scipy.stats.ttest_rel`, the paired form, since the two
    values being compared are not independent samples: they come from the
    same nucleus (see step3_randomization.py's `<metric>_observed` /
    `<metric>_null_mean` columns, which `base_metrics` maps `{base_name:
    (observed_col, null_col)}` for). Answers "is this group's real
    colocalization significantly above/below what chance alone predicts?" —
    a different question from welch_ttest_veh_vs_dht's "does VEH differ from
    DHT," and reported as its own, separately-captioned test everywhere it's
    shown. `pooled=True` collapses every replicate into one row per
    treatment (the combined-replicate plots' own comparison), matching the
    replicate/pooled split welch_ttest_veh_vs_dht_pooled uses for the same
    reason.
    """
    results = []
    groups = (
        [(None, t) for t in sorted(nucleus_df["treatment"].dropna().unique())]
        if pooled
        else sorted(
            {(int(r), t) for r, t in nucleus_df[["replicate", "treatment"]].itertuples(index=False)}
        )
    )
    for replicate, treatment in groups:
        sel = nucleus_df["treatment"] == treatment
        if replicate is not None:
            sel &= nucleus_df["replicate"] == replicate
        group_df = nucleus_df[sel]
        for base_name, (observed_col, null_col) in base_metrics.items():
            paired = group_df[[observed_col, null_col]].dropna()
            n = len(paired)
            if n < 2:
                t_stat, p_val = float("nan"), float("nan")
            else:
                t_stat, p_val = sp_stats.ttest_rel(paired[observed_col], paired[null_col])
            results.append(
                ObservedVsRandomTestResult(
                    replicate=replicate,
                    treatment=treatment,
                    metric=base_name,
                    t_statistic=float(t_stat),
                    p_value=float(p_val),
                    n=n,
                )
            )
    return results


def p_to_stars(p: float, alpha: float = 0.05) -> str:
    """Standard 4-tier significance-star convention (GraphPad Prism style):
    ns (p>=alpha), * (<alpha), ** (<alpha/5), *** (<alpha/50), **** (<alpha/500)
    — the usual 0.05/0.01/0.001/0.0001 ladder at config.yaml's default
    stats.alpha=0.05. `alpha` is a keyword, not config-read directly, so this
    stays trivially testable/callable outside a full config context.
    """
    if p is None or (isinstance(p, float) and np.isnan(p)):
        return "n/a"
    if p < alpha / 500:
        return "****"
    if p < alpha / 50:
        return "***"
    if p < alpha / 5:
        return "**"
    if p < alpha:
        return "*"
    return "ns"
