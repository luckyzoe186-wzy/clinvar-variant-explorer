"""Statistics for the predictor-score charts (Phase 2).

All comparisons use only variants with a ClinVar classification of
Pathogenic/Likely pathogenic (P/LP) or Likely benign/Benign (B/LB) as the
"truth", unless stated otherwise. VUS have no truth label by definition.
"""

import math

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

PLP, VUS, BLB = "Pathogenic/Likely pathogenic", "VUS", "Likely benign/Benign"
MIN_N = 5  # skip a test when either group is smaller than this

# Thresholds published with AlphaMissense (Cheng et al. 2023):
#   <0.34 likely benign, 0.34-0.564 ambiguous, >0.564 likely pathogenic.
AM_THRESHOLDS = (0.34, 0.564)
AM_CLASS_LABELS = {
    "likely_benign": "Likely benign (<0.34)",
    "ambiguous": "Ambiguous (0.34–0.564)",
    "likely_pathogenic": "Likely pathogenic (>0.564)",
}


# ---------------------------------------------------------------------------
# Mann-Whitney U tests
# ---------------------------------------------------------------------------
PAIRS = [(PLP, BLB), (PLP, VUS), (VUS, BLB)]


def mann_whitney(df: pd.DataFrame, score: str) -> pd.DataFrame:
    """Compare score distributions between classification pairs.

    Mann-Whitney U is used because scores are bounded (0-1) and skewed, so a
    t-test's normality assumption does not hold. For each pair we report:
      * U statistic and two-sided p-value
      * Bonferroni-adjusted p (x3, because we run three comparisons)
      * AUC = U / (n1 * n2): the probability that a random variant from the
        first group scores higher than one from the second (0.5 = no separation).
    """
    rows = []
    for a, b in PAIRS:
        x = df.loc[df["classification"] == a, score].dropna()
        y = df.loc[df["classification"] == b, score].dropna()
        if len(x) < MIN_N or len(y) < MIN_N:
            rows.append({"group_1": a, "group_2": b, "n_1": len(x), "n_2": len(y)})
            continue
        u, p = mannwhitneyu(x, y, alternative="two-sided")
        rows.append({
            "group_1": a, "group_2": b, "n_1": len(x), "n_2": len(y),
            "U": u, "p": p, "p_bonferroni": min(p * len(PAIRS), 1.0), "auc": u / (len(x) * len(y)),
        })
    return pd.DataFrame(rows)


def format_p(p: float) -> str:
    """Readable p-values: 'p = 0.003', 'p = 2.1e-45', 'p < 1e-300'."""
    if p is None or (isinstance(p, float) and math.isnan(p)):
        return "not tested"
    if p == 0:
        return "p < 1e-300"  # below double-precision range
    return f"p = {p:.3f}" if p >= 0.001 else f"p = {p:.1e}"


# ---------------------------------------------------------------------------
# Confusion matrix at AlphaMissense thresholds
# ---------------------------------------------------------------------------
def am_confusion(df: pd.DataFrame) -> pd.DataFrame:
    """Rows = ClinVar truth (P/LP, B/LB); columns = AlphaMissense class.

    AlphaMissense has three classes, so this is a 2 x 3 table: the "ambiguous"
    middle band is reported, not silently assigned to either side.
    """
    d = df[df["classification"].isin([PLP, BLB]) & df["am_class"].notna()]
    table = pd.crosstab(d["classification"].astype(str), d["am_class"])
    return table.reindex(index=[PLP, BLB], columns=list(AM_CLASS_LABELS), fill_value=0)


def confusion_metrics(cm: pd.DataFrame) -> dict:
    """Sensitivity / specificity among confident calls, plus the ambiguous rate."""
    tp, fn = cm.loc[PLP, "likely_pathogenic"], cm.loc[PLP, "likely_benign"]
    tn, fp = cm.loc[BLB, "likely_benign"], cm.loc[BLB, "likely_pathogenic"]
    total = cm.values.sum()
    return {
        "sensitivity": tp / (tp + fn) if tp + fn else float("nan"),
        "specificity": tn / (tn + fp) if tn + fp else float("nan"),
        "ambiguous_rate": cm["ambiguous"].sum() / total if total else float("nan"),
        "n": int(total),
    }


# ---------------------------------------------------------------------------
# Calibration
# ---------------------------------------------------------------------------
def wilson_ci(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """95% Wilson score interval for a proportion k/n.

    Better than the simple p ± 1.96·SE interval when n is small or p is near
    0 or 1, which is common at the ends of the score range.
    """
    if n == 0:
        return float("nan"), float("nan")
    p = k / n
    denom = 1 + z**2 / n
    centre = (p + z**2 / (2 * n)) / denom
    half = z * math.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / denom
    return centre - half, centre + half


def calibration(df: pd.DataFrame, score: str, n_bins: int = 10) -> pd.DataFrame:
    """Observed fraction P/LP (among P/LP + B/LB) in equal-width score bins."""
    d = df[df["classification"].isin([PLP, BLB])].dropna(subset=[score])
    edges = np.linspace(0, 1, n_bins + 1)
    d = d.assign(bin=pd.cut(d[score], edges, include_lowest=True))
    rows = []
    for interval, grp in d.groupby("bin", observed=True):
        n, k = len(grp), int((grp["classification"] == PLP).sum())
        if n < MIN_N:
            continue  # too few variants for a meaningful proportion
        lo, hi = wilson_ci(k, n)
        rows.append({"bin_mid": interval.mid, "mean_score": grp[score].mean(), "n": n,
                     "observed": k / n, "ci_low": lo, "ci_high": hi})
    return pd.DataFrame(rows)
