"""One-sentence takeaway captions, computed from the data shown in each chart.

Captions are generated rather than hard-coded so they stay true for any gene.
Each function returns a single sentence.
"""

import pandas as pd

PLP = "Pathogenic/Likely pathogenic"
MIN_GROUP = 20  # don't make claims about tiny groups


def _pct(part: float, whole: float) -> str:
    """Whole-number percent, but '<1%' instead of a misleading '0%'."""
    if not whole or not part:
        return "0%"
    value = 100 * part / whole
    return "<1%" if value < 1 else f"{value:.0f}%"


def lollipop(gdf: pd.DataFrame, transcript: str, protein: dict | None) -> str:
    d = gdf[gdf["transcript"] == transcript].dropna(subset=["protein_position"])
    plp = d[d["classification"] == PLP]
    domains = (protein or {}).get("domains", [])
    if domains and len(plp) >= MIN_GROUP and protein:
        in_dom = plp["protein_position"].apply(
            lambda p: any(x["start"] <= p <= x["end"] for x in domains)
        )
        covered = sum(x["end"] - x["start"] + 1 for x in domains) / protein["length"]
        return (
            f"{_pct(in_dom.sum(), len(plp))} of pathogenic/likely pathogenic variants fall inside "
            f"annotated domains, which cover {min(covered, 1):.0%} of the protein."
        )
    top = d["protein_position"].value_counts()
    if top.empty:
        return "No protein-level variants are available for this gene."
    return f"The most frequently reported residue is {int(top.index[0])}, with {top.iloc[0]} variants."


def consequence(gdf: pd.DataFrame) -> str:
    t = pd.crosstab(gdf["consequence"], gdf["classification"])
    t = t[t.sum(axis=1) >= MIN_GROUP]
    if t.empty or PLP not in t:
        return "Too few variants per consequence type to compare."
    share = t[PLP] / t.sum(axis=1)
    top = share.idxmax()
    if share[top] < 0.25:
        return (f"Few variants of any consequence type are classified pathogenic/likely pathogenic; "
                f"the highest share is {share[top]:.0%} ({top.lower()}).")
    sentence = f"{top} variants are most often pathogenic/likely pathogenic ({share[top]:.0%})"
    if "Missense" in t.index and "VUS" in t and top != "Missense":
        mis = t.loc["Missense"]
        if mis["VUS"] / mis.sum() > 0.5:
            sentence += f", while most missense variants remain uncertain ({_pct(mis['VUS'], mis.sum())} VUS)"
    return sentence + "."


def review(gdf: pd.DataFrame) -> str:
    n = len(gdf)
    low = (gdf["stars"] <= 1).sum()
    high = (gdf["stars"] >= 3).sum()
    expert = f"only {_pct(high, n)} have" if high else "none have"
    return (
        f"{_pct(low, n)} of variants have 0–1 review stars, and {expert} been reviewed "
        f"by an expert panel or practice guideline (3–4 stars)."
    )


def trend(gdf: pd.DataFrame) -> str:
    years = gdf["last_evaluated_year"].dropna()
    if years.empty:
        return "No evaluation dates are available."
    recent = (years >= years.max() - 4).sum()
    return (
        f"{_pct(recent, len(years))} of dated variants were last evaluated in the past five years "
        f"({int(years.max()) - 4}–{int(years.max())}), because re-reviewing a variant moves its date forward."
    )


# ---------------------------------------------------------------------------
# Phase 2: predictor scores
# ---------------------------------------------------------------------------
def violins(scores: pd.DataFrame) -> str:
    from src import stats  # local import keeps Phase 1 free of the scipy dependency
    mw = stats.mann_whitney(scores, "am_score")
    r = mw[(mw["group_1"] == stats.PLP) & (mw["group_2"] == stats.BLB)]
    if r.empty or pd.isna(r.iloc[0].get("auc")):
        return "Too few benign or pathogenic variants to compare score distributions."
    auc = r.iloc[0]["auc"]
    return (f"A randomly chosen P/LP variant outscores a random B/LB variant {auc:.0%} of the time "
            f"(AUC {auc:.2f}), while VUS are spread across the full score range.")


def along_protein(scores: pd.DataFrame) -> str:
    from src import stats
    vus = scores[scores["classification"] == stats.VUS]
    if vus.empty:
        return "No VUS with scores in this gene."
    high = (vus["am_score"] > stats.AM_THRESHOLDS[1]).sum()
    return (f"{high:,} of {len(vus):,} VUS ({_pct(high, len(vus))}) score above the likely-pathogenic "
            f"threshold; these are candidates for re-review, not conclusions.")


def confusion(cm: pd.DataFrame) -> str:
    from src import stats
    m = stats.confusion_metrics(cm)
    if not m["n"]:
        return "No classified variants have AlphaMissense scores."
    return (f"Among confident calls, AlphaMissense flags {m['sensitivity']:.0%} of P/LP variants as likely "
            f"pathogenic and {m['specificity']:.0%} of B/LB as likely benign; {m['ambiguous_rate']:.0%} "
            f"of variants fall in the ambiguous middle band.")


def calibration(scores: pd.DataFrame) -> str:
    from src import stats
    cal = stats.calibration(scores, "am_score")
    if len(cal) < 2:
        return "Too few classified variants to assess calibration."
    lo, hi = cal.iloc[0], cal.iloc[-1]
    return (f"The observed pathogenic fraction rises from {lo['observed']:.0%} in the lowest score bin "
            f"to {hi['observed']:.0%} in the highest, but these fractions also reflect ClinVar's mix "
            f"of submitted variants, not true population risk.")
