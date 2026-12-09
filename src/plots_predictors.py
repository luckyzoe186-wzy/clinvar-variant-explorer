"""Plotly figures for Phase 2: AlphaMissense scores vs. ClinVar classifications.

Uses the same classification colors and layout helper as src/plots.py.
Chart types: violin+box, score-along-protein scatter, confusion-matrix heatmap,
calibration line.
"""

import pandas as pd
import plotly.graph_objects as go

from src import stats
from src.plots import COLORS, DOMAIN_FILL, GRID, SHORT, TEXT, _legend_below, _style

# Classes that make sense on a score axis ("Other" is excluded).
SCORE_CLASSES = [stats.PLP, stats.VUS, stats.BLB, "Conflicting"]
THRESHOLD_LINE = dict(color="#9A9A9A", width=1, dash="dot")
CAL_COLOR = "#334155"  # neutral ink: the calibration line is not a classification


def _threshold_annotations(fig: go.Figure, axis: str = "y") -> None:
    """Dotted lines at AlphaMissense's published cut-offs, labelled once."""
    lo, hi = stats.AM_THRESHOLDS
    for t, label in [(lo, "likely benign below"), (hi, "likely pathogenic above")]:
        if axis == "y":
            fig.add_hline(y=t, line=THRESHOLD_LINE, annotation_text=f"{t} ({label})",
                          annotation_position="top right", annotation_font=dict(size=10, color="#777"))
        else:
            fig.add_vline(x=t, line=THRESHOLD_LINE)


# ---------------------------------------------------------------------------
# 1. Violin + box plot with Mann-Whitney U
# ---------------------------------------------------------------------------
def score_violins(df: pd.DataFrame, gene: str) -> go.Figure:
    """One violin (with an inner box plot) per classification.

    The violin shows the full distribution shape; the box marks the median and
    interquartile range, so the plot works both for skewed and bimodal groups.
    """
    present = [c for c in SCORE_CLASSES if (df["classification"] == c).any()]
    fig = go.Figure()
    for cls in present:
        vals = df.loc[df["classification"] == cls, "am_score"].dropna()
        fig.add_trace(go.Violin(
            x=[f"{SHORT[cls]}<br>n={len(vals):,}"] * len(vals), y=vals, name=SHORT[cls],
            line_color=COLORS[cls], fillcolor=COLORS[cls], opacity=0.55, width=0.8,
            box=dict(visible=True, fillcolor="white", line=dict(color=TEXT, width=1)),
            points=False, spanmode="hard", showlegend=False,
            hovertemplate=f"<b>{cls}</b><br>AlphaMissense: %{{y:.3f}}<extra></extra>",
        ))
    _threshold_annotations(fig)

    mw = stats.mann_whitney(df, "am_score")
    main = mw[(mw["group_1"] == stats.PLP) & (mw["group_2"] == stats.BLB)]
    if not main.empty and pd.notna(main.iloc[0].get("p")):
        r = main.iloc[0]
        subtitle = (f"P/LP vs B/LB: Mann-Whitney U {stats.format_p(r['p_bonferroni'])} "
                    f"(Bonferroni), AUC {r['auc']:.2f}")
    else:
        subtitle = "P/LP vs B/LB: too few variants to test"

    _style(fig, f"{gene}: AlphaMissense score by ClinVar classification<br>"
                f"<span style='font-size:12px;color:#555'>{subtitle}</span>", height=460)
    fig.update_layout(margin=dict(t=95))
    fig.update_yaxes(range=[0, 1.02], title_text="AlphaMissense score (0 = benign, 1 = pathogenic)")
    fig.update_xaxes(title_text="ClinVar classification (missense SNVs)")
    return fig


# ---------------------------------------------------------------------------
# 2. Score along the protein
# ---------------------------------------------------------------------------
def score_along_protein(df: pd.DataFrame, gene: str, protein: dict | None) -> go.Figure:
    """x = residue, y = AlphaMissense score, color = ClinVar classification.

    Domains are shaded so you can see whether high-scoring variants (including
    VUS) concentrate in structured regions.
    """
    d = df.dropna(subset=["protein_position", "am_score"])
    fig = go.Figure()
    for dom in (protein or {}).get("domains", []):
        fig.add_vrect(x0=dom["start"], x1=dom["end"], fillcolor=DOMAIN_FILL, opacity=0.5,
                      line_width=0, layer="below")
    # Draw the large gray VUS cloud first so classified variants sit on top.
    for cls in [stats.VUS, "Conflicting", stats.BLB, stats.PLP]:
        sub = d[d["classification"] == cls]
        if sub.empty:
            continue
        fig.add_trace(go.Scattergl(
            x=sub["protein_position"], y=sub["am_score"], mode="markers",
            name=f"{SHORT[cls]} (n={len(sub):,})", legendrank=SCORE_CLASSES.index(cls),
            marker=dict(color=COLORS[cls], size=5, opacity=0.75, line=dict(color="white", width=0.5)),
            customdata=sub[["protein_change"]],
            hovertemplate=f"<b>%{{customdata[0]}}</b> ({cls})<br>AlphaMissense %{{y:.3f}}<extra></extra>",
        ))
    _threshold_annotations(fig)
    _style(fig, f"{gene}: AlphaMissense score along the protein (n = {len(d):,})", height=480)
    _legend_below(fig)
    fig.update_layout(legend_entrywidth=0)  # long labels: size each entry to its text
    fig.update_xaxes(title_text="Amino-acid position (residue number); shaded = UniProt domain")
    fig.update_yaxes(title_text="AlphaMissense score", range=[0, 1.02])
    return fig


# ---------------------------------------------------------------------------
# 3. Confusion matrix heatmap
# ---------------------------------------------------------------------------
def confusion_heatmap(cm: pd.DataFrame, gene: str) -> go.Figure:
    """Counts with row percentages. One-hue sequential scale (magnitude, not identity)."""
    row_pct = cm.div(cm.sum(axis=1).replace(0, 1), axis=0) * 100
    text = [[f"{cm.iat[i, j]:,}<br>({row_pct.iat[i, j]:.0f}%)" for j in range(cm.shape[1])]
            for i in range(cm.shape[0])]
    fig = go.Figure(go.Heatmap(
        z=row_pct.values,
        x=[stats.AM_CLASS_LABELS[c].replace(" (", "<br>(") for c in cm.columns],
        y=[f"ClinVar {SHORT[r]}<br>n={int(cm.loc[r].sum()):,}" for r in cm.index],
        text=text, texttemplate="%{text}", textfont=dict(size=13),
        colorscale=[[0, "#F1F5F9"], [1, "#1E3A5F"]], zmin=0, zmax=100,
        colorbar=dict(title="Row %", ticksuffix="%", len=0.9, thickness=12), xgap=3, ygap=3,
        hovertemplate="%{y}<br>AlphaMissense: %{x}<br>%{text}<extra></extra>",
    ))
    _style(fig, f"{gene}: AlphaMissense calls vs ClinVar (n = {int(cm.values.sum()):,})", height=480)
    fig.update_xaxes(title_text="AlphaMissense class (published thresholds)", showline=False, ticks="")
    fig.update_yaxes(autorange="reversed", showgrid=False, showline=False)
    return fig


# ---------------------------------------------------------------------------
# 4. Calibration plot
# ---------------------------------------------------------------------------
def calibration_plot(df: pd.DataFrame, gene: str) -> go.Figure:
    """Observed fraction P/LP per score bin vs. the score itself.

    A perfectly calibrated score would follow the diagonal: of variants scored
    ~0.8, ~80% would be pathogenic.
    """
    cal = stats.calibration(df, "am_score")
    fig = go.Figure()
    fig.add_trace(go.Scatter(x=[0, 1], y=[0, 1], mode="lines", name="Perfect calibration",
                             line=dict(color="#B0B0B0", dash="dot", width=1), hoverinfo="skip"))
    if not cal.empty:
        fig.add_trace(go.Scatter(
            x=cal["mean_score"], y=cal["observed"], mode="lines+markers", name="AlphaMissense",
            line=dict(color=CAL_COLOR, width=2),
            marker=dict(size=8, color=CAL_COLOR, line=dict(color="white", width=1)),
            error_y=dict(type="data", symmetric=False, array=cal["ci_high"] - cal["observed"],
                         arrayminus=cal["observed"] - cal["ci_low"], thickness=1, width=3, color=CAL_COLOR),
            customdata=cal[["n", "ci_low", "ci_high"]],
            hovertemplate=("Mean score %{x:.2f}<br>Observed P/LP %{y:.0%} "
                           "(95% CI %{customdata[1]:.0%}–%{customdata[2]:.0%})<br>n = %{customdata[0]}<extra></extra>"),
        ))
    n = int(df["classification"].isin([stats.PLP, stats.BLB]).sum())
    _style(fig, f"{gene}: AlphaMissense calibration against ClinVar P/LP vs B/LB (n = {n:,})", height=440)
    fig.update_layout(legend_entrywidth=0)  # long labels: size each entry to its text
    fig.update_xaxes(title_text="AlphaMissense score (mean within each 0.1-wide bin)", range=[0, 1.01],
                     showgrid=True, gridcolor=GRID)
    fig.update_yaxes(title_text="Observed fraction P/LP", range=[0, 1.05], tickformat=".0%")
    return fig
