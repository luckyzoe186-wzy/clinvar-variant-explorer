"""Plotly figure builders. Each function takes one gene's variants and returns a figure.

Design rules applied everywhere:
  * One fixed color per classification (never re-assigned when filters change).
  * Colors checked for color-vision deficiency (worst-case pair ΔE ≥ 8).
  * A legend on every multi-series chart, sample sizes (n) in titles/labels,
    light gridlines, no 3D or pie charts.
"""

import math

import pandas as pd
import plotly.graph_objects as go
from plotly.subplots import make_subplots

from src.preprocess_clinvar import CLASS_ORDER, OTHER_CONSEQUENCE

COLORS = {
    "Pathogenic/Likely pathogenic": "#C62828",  # red
    "VUS": "#8A8A8A",                           # gray = uncertain
    "Likely benign/Benign": "#2B7BD6",          # blue
    "Conflicting": "#9C2F8F",                   # purple
    "Other": "#CFCFCF",                         # light gray
}
SHORT = {  # compact names for legends / labels
    "Pathogenic/Likely pathogenic": "P/LP",
    "VUS": "VUS",
    "Likely benign/Benign": "B/LB",
    "Conflicting": "Conflicting",
    "Other": "Other",
}
DOMAIN_FILL, DOMAIN_LINE = "#E4DFD3", "#8C8574"   # neutral, so it never looks like a class
TEXT, GRID = "#333333", "#EBEBEB"

STAR_LABELS = {
    0: "0★ no criteria",
    1: "1★ single submitter / conflicting",
    2: "2★ multiple submitters, agree",
    3: "3★ expert panel",
    4: "4★ practice guideline",
}


def _style(fig: go.Figure, title: str, height: int = 420) -> go.Figure:
    """Shared layout: white background, left title, legend on top."""
    fig.update_layout(
        template="simple_white",
        title=dict(text=title, x=0, xanchor="left", yref="container", y=0.98, yanchor="top",
                   font=dict(size=16)),
        font=dict(family="Inter, Helvetica, Arial, sans-serif", size=13, color=TEXT),
        height=height,
        margin=dict(l=10, r=20, t=90, b=50),
        # Fixed-width legend entries keep all five classes on one line in half-width charts.
        legend=dict(orientation="h", yanchor="bottom", y=1.01, x=0, title_text="",
                    entrywidth=78, entrywidthmode="pixels", font=dict(size=12)),
        hoverlabel=dict(bgcolor="white", font_size=12),
    )
    fig.update_xaxes(showgrid=False, ticks="outside")
    fig.update_yaxes(showgrid=True, gridcolor=GRID, ticks="")
    return fig


def _legend_below(fig: go.Figure) -> go.Figure:
    """For half-width charts: the legend wraps onto several lines, so put it
    under the x-axis title where extra lines can't cover the chart title."""
    top, bottom = 50, 140
    plot_height = fig.layout.height - top - bottom
    # Legend y is a fraction of the plot height; convert "62 px below the axis"
    # (room for tick labels + axis title) so it holds for any chart height.
    fig.update_layout(legend=dict(yanchor="top", y=-62 / plot_height), margin=dict(t=top, b=bottom))
    return fig


# ---------------------------------------------------------------------------
# 1. Lollipop plot
# ---------------------------------------------------------------------------
LOLLIPOP_CLASSES = [c for c in CLASS_ORDER if c != "Other"]


def lollipop(gdf: pd.DataFrame, gene: str, transcript: str, protein: dict | None) -> go.Figure:
    """Variants along the protein, drawn as one track per classification.

    x = residue number, stem height = number of variants at that residue.
    Separate tracks ("small multiples") avoid overplotting: in a large gene like
    FBN1, thousands of lollipops in one panel would hide each other, and red
    would cover every other class.
    """
    d = gdf[gdf["transcript"] == transcript].dropna(subset=["protein_position"])

    # One row per (position, classification): count + up to 4 example changes.
    agg = (
        d.groupby(["protein_position", "classification"], observed=True)["protein_change"]
        .agg(n="size", examples=lambda s: ", ".join(sorted(set(s))[:4]) + (" …" if s.nunique() > 4 else ""))
        .reset_index()
    )
    # "Other" (not provided, drug response, ...) is left out: it is usually a
    # handful of variants and has no clinical meaning on this axis.
    classes = [c for c in LOLLIPOP_CLASSES if (agg["classification"] == c).any()]
    length = max(protein["length"] if protein else 0, int(d["protein_position"].max()))
    domains = protein["domains"] if protein else []
    dense = len(agg) > 1500  # smaller heads when there are many lollipops

    n_rows = len(classes) + 1  # + domain track at the bottom
    fig = make_subplots(rows=n_rows, cols=1, shared_xaxes=True, vertical_spacing=0.025,
                        row_heights=[1.0] * len(classes) + [0.4])

    for row, cls in enumerate(classes, start=1):
        sub = agg[agg["classification"] == cls]
        # Stems: one trace of vertical segments separated by None (fast to draw).
        xs, ys = [], []
        for pos, n in zip(sub["protein_position"], sub["n"]):
            xs += [pos, pos, None]
            ys += [0, n, None]
        fig.add_trace(go.Scatter(x=xs, y=ys, mode="lines", line=dict(color=COLORS[cls], width=1),
                                 opacity=0.55, hoverinfo="skip", showlegend=False), row=row, col=1)
        fig.add_trace(go.Scatter(
            x=sub["protein_position"], y=sub["n"], mode="markers", showlegend=False,
            marker=dict(color=COLORS[cls], size=5 if dense else 8, line=dict(color="white", width=1)),
            customdata=sub[["examples"]],
            hovertemplate=f"<b>{cls}</b><br>Residue %{{x}}<br>Variants: %{{y}}<br>%{{customdata[0]}}<extra></extra>",
        ), row=row, col=1)
        # Track label: colored square carries identity, text stays in neutral ink.
        fig.add_annotation(
            text=f"<span style='color:{COLORS[cls]}'>■</span> {SHORT[cls]} · n={sub['n'].sum():,}",
            xref=f"x{row} domain" if row > 1 else "x domain", yref=f"y{row} domain" if row > 1 else "y domain",
            x=0.005, y=1, xanchor="left", yanchor="top", showarrow=False,
            font=dict(size=12, color=TEXT), bgcolor="rgba(255,255,255,0.85)",
        )
        top = int(sub["n"].max())
        fig.update_yaxes(rangemode="tozero", row=row, col=1,  # whole numbers only
                         **({"dtick": 1} if top <= 3 else {"nticks": 3, "tickformat": ",d"}))

    # Domain track: a thin gray backbone for the whole protein, boxes for domains.
    fig.add_shape(type="rect", x0=1, x1=length, y0=0.4, y1=0.6, fillcolor="#D0D0D0", line_width=0,
                  row=n_rows, col=1)
    for dom in domains:
        fig.add_shape(type="rect", x0=dom["start"], x1=dom["end"], y0=0.1, y1=0.9,
                      fillcolor=DOMAIN_FILL, line=dict(color=DOMAIN_LINE, width=1), row=n_rows, col=1)
        if (dom["end"] - dom["start"]) / length > 0.06:  # label only boxes wide enough to fit text
            fig.add_annotation(x=(dom["start"] + dom["end"]) / 2, y=0.5, text=dom["name"][:22],
                               showarrow=False, font=dict(size=10, color=TEXT),
                               xref=f"x{n_rows}", yref=f"y{n_rows}")
    if domains:  # invisible markers give every domain a hover label
        fig.add_trace(go.Scatter(
            x=[(x["start"] + x["end"]) / 2 for x in domains], y=[0.5] * len(domains), mode="markers",
            marker=dict(size=14, opacity=0), showlegend=False,
            text=[f"{x['name']}: {x['start']}–{x['end']}" for x in domains], hovertemplate="%{text}<extra></extra>",
        ), row=n_rows, col=1)

    _style(fig, f"{gene} variants along the protein (n = {len(d):,} on {transcript})",
           height=120 * len(classes) + 150)
    fig.update_layout(showlegend=False, margin=dict(l=70))
    fig.add_annotation(text="Variants per residue (n)", textangle=-90, xref="paper", yref="paper",
                       x=-0.055, y=0.6, showarrow=False, font=dict(size=13, color=TEXT))
    fig.update_xaxes(range=[0, length * 1.01])
    fig.update_xaxes(title_text="Amino-acid position (residue number)", row=n_rows, col=1)
    fig.update_yaxes(range=[0, 1], showticklabels=False, showgrid=False, showline=False,
                     title_text="Domains" if domains else "", title_font=dict(size=11), row=n_rows, col=1)
    return fig


# ---------------------------------------------------------------------------
# 2. Stacked proportion bars by consequence
# ---------------------------------------------------------------------------
MIN_BAR_N = 10  # a 100% bar built from 1-9 variants would look more certain than it is


def small_consequences(gdf: pd.DataFrame) -> list[str]:
    """Consequence groups too small for their own bar."""
    n = gdf["consequence"].value_counts()
    return sorted(c for c in n[(n > 0) & (n < MIN_BAR_N)].index if c != OTHER_CONSEQUENCE)


def consequence_bars(gdf: pd.DataFrame, gene: str) -> go.Figure:
    small = small_consequences(gdf)
    cons = gdf["consequence"].astype(str).where(~gdf["consequence"].isin(small), OTHER_CONSEQUENCE)
    counts = (
        gdf.assign(consequence=cons).groupby(["consequence", "classification"], observed=True).size()
        .unstack(fill_value=0).reindex(columns=CLASS_ORDER, fill_value=0)
    )
    n = counts.sum(axis=1)
    counts, n = counts.loc[n.sort_values().index], n.sort_values()  # largest group on top
    pct = counts.div(n, axis=0) * 100
    labels = [f"{c}  (n={k:,})" for c, k in zip(counts.index, n)]

    fig = go.Figure()
    for cls in CLASS_ORDER:
        fig.add_trace(go.Bar(
            y=labels, x=pct[cls], orientation="h", name=SHORT[cls],
            marker=dict(color=COLORS[cls], line=dict(color="white", width=1.5)),
            customdata=counts[cls], hovertemplate=f"<b>{cls}</b><br>%{{y}}<br>%{{x:.1f}}% (%{{customdata:,}} variants)<extra></extra>",
        ))
    _style(fig, f"{gene}: classification by variant consequence (n = {int(n.sum()):,})",
           height=max(380, 190 + 34 * len(labels)))
    fig.update_layout(barmode="stack", bargap=0.3, legend_traceorder="normal")
    _legend_below(fig)
    fig.update_xaxes(title_text="Share of variants in group (%)", range=[0, 100], ticksuffix="%")
    fig.update_yaxes(showgrid=False)
    return fig


# ---------------------------------------------------------------------------
# 3. Review-status dot plot
# ---------------------------------------------------------------------------
def review_dots(gdf: pd.DataFrame, gene: str) -> go.Figure:
    """Cleveland dot plot: one row per star level, one dot per classification.

    Dots are nudged vertically by class so they don't hide each other, and the
    x-axis is logarithmic because counts range from 1 to thousands.
    """
    counts = gdf.groupby(["stars", "classification"], observed=True).size().reset_index(name="n")
    offsets = {cls: (i - 2) * 0.17 for i, cls in enumerate(CLASS_ORDER)}

    fig = go.Figure()
    for cls in CLASS_ORDER:
        sub = counts[(counts["classification"] == cls) & (counts["n"] > 0)]
        if sub.empty:
            continue
        fig.add_trace(go.Scatter(
            x=sub["n"], y=sub["stars"] + offsets[cls], mode="markers", name=SHORT[cls],
            marker=dict(color=COLORS[cls], size=11, line=dict(color="white", width=1.5)),
            customdata=sub["stars"].map(STAR_LABELS),
            hovertemplate=f"<b>{cls}</b><br>%{{customdata}}<br>%{{x:,}} variants<extra></extra>",
        ))
    _style(fig, f"{gene}: review status by classification (n = {len(gdf):,})", height=460)
    ticks = [1, 10, 100, 1_000, 10_000, 100_000]
    fig.update_xaxes(type="log", title_text="Number of variants (log scale)", showgrid=True, gridcolor=GRID,
                     tickvals=ticks, ticktext=[f"{t:,}" for t in ticks],
                     range=[-0.15, math.log10(max(counts["n"].max(), 10)) + 0.2])
    _legend_below(fig)
    fig.update_yaxes(tickvals=list(STAR_LABELS), ticktext=list(STAR_LABELS.values()),
                     range=[-0.5, 4.5], showgrid=True, gridcolor=GRID, title_text="")
    return fig


# ---------------------------------------------------------------------------
# 4. Trend over LastEvaluated year
# ---------------------------------------------------------------------------
FIRST_YEAR = 2000  # a handful of records carry very old dates; they would squash the axis


def trend_lines(gdf: pd.DataFrame, gene: str) -> go.Figure:
    d = gdf.dropna(subset=["last_evaluated_year"])
    d = d[d["last_evaluated_year"] >= FIRST_YEAR]
    years = range(int(d["last_evaluated_year"].min()), int(d["last_evaluated_year"].max()) + 1)
    counts = (
        d.groupby(["last_evaluated_year", "classification"], observed=True).size()
        .unstack(fill_value=0).reindex(index=years, columns=CLASS_ORDER, fill_value=0)
    )
    fig = go.Figure()
    for cls in CLASS_ORDER:
        fig.add_trace(go.Scatter(
            x=counts.index, y=counts[cls], mode="lines+markers", name=SHORT[cls],
            line=dict(color=COLORS[cls], width=2), marker=dict(size=5),
            hovertemplate=f"<b>{cls}</b><br>%{{x}}: %{{y:,}} variants<extra></extra>",
        ))
    _style(fig, f"{gene}: variants by year last evaluated (n = {len(d):,})", height=400)
    fig.update_layout(hovermode="x unified")
    fig.update_xaxes(title_text="Year last evaluated", dtick=2)
    fig.update_yaxes(title_text="Variants (n)", rangemode="tozero")
    return fig
