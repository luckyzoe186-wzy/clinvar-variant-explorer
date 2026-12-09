"""Tests for src/stats.py using small, hand-checkable inputs."""

import math

import pandas as pd
import pytest

from src.stats import BLB, PLP, VUS, am_confusion, calibration, confusion_metrics, format_p, mann_whitney, wilson_ci


def _df(plp, blb, vus=()):
    rows = [(PLP, s) for s in plp] + [(BLB, s) for s in blb] + [(VUS, s) for s in vus]
    return pd.DataFrame(rows, columns=["classification", "am_score"])


def test_mann_whitney_perfect_separation_gives_auc_1():
    res = mann_whitney(_df([0.9, 0.8, 0.95, 0.85, 0.99], [0.1, 0.2, 0.05, 0.15, 0.3]), "am_score")
    row = res[(res.group_1 == PLP) & (res.group_2 == BLB)].iloc[0]
    assert row["auc"] == 1.0
    assert row["p"] < 0.05


def test_mann_whitney_skips_small_groups():
    res = mann_whitney(_df([0.9, 0.8], [0.1, 0.2]), "am_score")
    assert math.isnan(res.iloc[0].get("p", float("nan")))


def test_wilson_ci_contains_estimate_and_stays_in_0_1():
    lo, hi = wilson_ci(0, 10)
    assert lo == pytest.approx(0, abs=1e-12) and 0 < hi < 0.35
    lo, hi = wilson_ci(5, 10)
    assert lo < 0.5 < hi


def test_confusion_and_metrics():
    df = pd.DataFrame({
        "classification": [PLP, PLP, PLP, BLB, BLB],
        "am_class": ["likely_pathogenic", "likely_pathogenic", "ambiguous", "likely_benign", "likely_pathogenic"],
    })
    cm = am_confusion(df)
    assert cm.loc[PLP, "likely_pathogenic"] == 2 and cm.loc[BLB, "likely_pathogenic"] == 1
    m = confusion_metrics(cm)
    assert m["sensitivity"] == 1.0          # 2 / (2 + 0); the ambiguous call is excluded
    assert m["specificity"] == 0.5          # 1 / (1 + 1)
    assert m["ambiguous_rate"] == pytest.approx(1 / 5)


def test_calibration_fraction():
    df = _df(plp=[0.95] * 9, blb=[0.95] + [0.05] * 6)
    cal = calibration(df, "am_score")
    top = cal[cal.bin_mid > 0.9].iloc[0]
    assert top["observed"] == pytest.approx(0.9) and top["n"] == 10


def test_format_p():
    assert format_p(0.0123) == "p = 0.012"
    assert format_p(2.1e-45) == "p = 2.1e-45"
    assert format_p(0.0) == "p < 1e-300"
