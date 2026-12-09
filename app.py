"""ClinVar Variant Explorer: Streamlit entry point.

Run locally:  streamlit run app.py

This file only handles layout and user input. Data loading lives in
src/data.py, figures in src/plots.py and captions in src/takeaways.py.
"""

import pandas as pd
import streamlit as st

from src import plots, plots_predictors, stats, takeaways
from src.data import (
    PROTEIN_CONSEQUENCES, gene_variants, load_domains, load_metadata, load_scores, load_variants,
    main_transcript,
)
from src.gene_list import EXAMPLE_GENES, GENE_CATEGORY, GENES, PREDICTOR_GENES
from src.preprocess_clinvar import CLASS_ORDER

st.set_page_config(page_title="ClinVar Variant Explorer", page_icon="🧬", layout="wide")


# --- Data (cached: loaded once per server process, not on every click) -------
@st.cache_data
def get_variants() -> pd.DataFrame:
    return load_variants()


@st.cache_data
def get_domains() -> dict:
    return load_domains()


@st.cache_data
def get_scores() -> pd.DataFrame:
    return load_scores()


variants, domains, meta = get_variants(), get_domains(), load_metadata()

# --- Styles for the summary cards --------------------------------------------
st.markdown(
    """
    <style>
    .card {border: 1px solid #E6E6E6; border-radius: 8px; padding: 10px 14px; background: white;}
    .card .label {font-size: 0.85rem; color: #555; display: flex; align-items: center; gap: 6px;}
    .card .swatch {width: 10px; height: 10px; border-radius: 2px; display: inline-block;}
    .card .value {font-size: 1.6rem; font-weight: 600; color: #222; line-height: 1.3;}
    .card .sub {font-size: 0.8rem; color: #777;}
    </style>
    """,
    unsafe_allow_html=True,
)

# --- Sidebar -----------------------------------------------------------------
with st.sidebar:
    st.header("About")
    st.write(
        "Explore public ClinVar classifications for the 84 genes on the "
        "ACMG Secondary Findings list (v3.3)."
    )
    if meta:
        st.caption(f"ClinVar release downloaded {meta['clinvar_file_date']} · {meta['n_variants']:,} variants (GRCh38)")
    st.markdown(
        "**Sources:** [ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/) (NCBI) · "
        "[UniProt](https://www.uniprot.org/) domains · ACMG SF v3.3 gene list · "
        "[AlphaMissense](https://zenodo.org/records/10813168) (CC BY 4.0)"
    )
    st.warning("For education only. Not for clinical decision-making.", icon="⚠️")

# --- Header and gene search --------------------------------------------------
st.title("ClinVar Variant Explorer")
st.caption("How are variants in a gene classified, where do they fall in the protein, and how well reviewed are they?")

if "gene" not in st.session_state:
    st.session_state.gene = EXAMPLE_GENES[0]


def _pick(g: str) -> None:  # button callback: runs before the selectbox is redrawn
    st.session_state.gene = g


col_search, col_examples = st.columns([1, 2], vertical_alignment="bottom")
with col_search:
    gene = st.selectbox("Search a gene (type to filter)", GENES, key="gene")
with col_examples:
    st.write("Examples:")
    for c, g in zip(st.columns(len(EXAMPLE_GENES)), EXAMPLE_GENES):
        c.button(g, on_click=_pick, args=(g,), width="stretch")

gdf = gene_variants(variants, gene)
st.subheader(f"{gene} · {GENE_CATEGORY[gene]}")

# --- 1. Summary cards ---------------------------------------------------------
counts = gdf["classification"].value_counts()
cards = [("Total variants", len(gdf), None)] + [(c, int(counts.get(c, 0)), plots.COLORS[c]) for c in CLASS_ORDER]
for col, (label, value, color) in zip(st.columns(len(cards)), cards):
    swatch = f'<span class="swatch" style="background:{color}"></span>' if color else ""
    sub = f"{value / len(gdf):.1%} of total" if color else "GRCh38, this gene"
    col.markdown(
        f'<div class="card"><div class="label">{swatch}{label}</div>'
        f'<div class="value">{value:,}</div><div class="sub">{sub}</div></div>',
        unsafe_allow_html=True,
    )
st.write("")

# --- Tabs: Phase 1 (ClinVar only) and Phase 2 (predictor scores) ------------
tab_overview, tab_scores = st.tabs(["ClinVar overview", "AlphaMissense scores"])

with tab_overview:
    # --- 2. Lollipop plot ---------------------------------------------------------
    st.markdown("### Where variants fall in the protein")
    present = [c for c in PROTEIN_CONSEQUENCES if c in set(gdf["consequence"])]
    chosen = st.multiselect("Consequence types to show", present,
                            default=[c for c in present if c != "Synonymous"], key=f"lolli_{gene}")
    transcript = main_transcript(gdf)
    lolli_df = gdf[gdf["consequence"].isin(chosen)]
    if transcript and not lolli_df.empty:
        protein = domains.get(gene)
        st.plotly_chart(plots.lollipop(lolli_df, gene, transcript, protein), width="stretch")
        st.caption(takeaways.lollipop(lolli_df, transcript, protein))
        st.caption("Each track is one classification; “Other” classifications are not shown. "
                   "Gray boxes are UniProt domains (hover for names).")
        # +1 allows for the stop codon itself (stop-lost variants sit at length + 1).
        if protein and lolli_df.loc[lolli_df["transcript"] == transcript, "protein_position"].max() > protein["length"] + 1:
            st.caption(f"Note: {transcript} is longer than the UniProt canonical isoform ({protein['accession']}), "
                       "so domain coordinates may be slightly offset.")
    else:
        st.info("No protein-level variants to plot for this selection.")

    # --- 3. Consequence stacked bars + 4. review-status dot plot ------------------
    left, right = st.columns(2)
    with left:
        st.markdown("### Classification by consequence")
        st.plotly_chart(plots.consequence_bars(gdf, gene), width="stretch")
        st.caption(takeaways.consequence(gdf))
        if small := plots.small_consequences(gdf):
            st.caption(f"Groups with fewer than {plots.MIN_BAR_N} variants ({', '.join(small)}) "
                       f"are combined into “Complex / other”.")
    with right:
        st.markdown("### How well reviewed are the classifications?")
        st.plotly_chart(plots.review_dots(gdf, gene), width="stretch")
        st.caption(takeaways.review(gdf))

    # --- 5. Trend -----------------------------------------------------------------
    st.markdown("### When were variants last evaluated?")
    st.plotly_chart(plots.trend_lines(gdf, gene), width="stretch")
    st.caption(takeaways.trend(gdf))

    # --- 6. Variant table ---------------------------------------------------------
    st.markdown("### Variant table")
    f1, f2, f3, f4 = st.columns([1.2, 1.2, 0.8, 1.4])
    cls_filter = f1.pills("Classification", CLASS_ORDER, selection_mode="multi", default=CLASS_ORDER,
                          format_func=plots.SHORT.get, key=f"cls_{gene}")
    cons_filter = f2.multiselect("Consequence", sorted(gdf["consequence"].unique()), key=f"cons_{gene}",
                                 placeholder="All consequences")
    min_stars = f3.slider("Minimum stars", 0, 4, 0, key=f"stars_{gene}")
    query = f4.text_input("Search HGVS or condition", placeholder="e.g. Arg1170 or Marfan", key=f"q_{gene}")

    table = gdf[gdf["classification"].isin(cls_filter) & (gdf["stars"] >= min_stars)]
    if cons_filter:
        table = table[table["consequence"].isin(cons_filter)]
    if query:
        hit = table["name"].str.contains(query, case=False, na=False, regex=False) | \
              table["conditions"].str.contains(query, case=False, na=False, regex=False)
        table = table[hit]

    show = table.assign(
        clinvar=lambda t: "https://www.ncbi.nlm.nih.gov/clinvar/variation/" + t["variation_id"].astype(str) + "/"
    )[["name", "protein_change", "consequence", "classification", "stars",
       "last_evaluated_year", "n_submitters", "conditions", "clinvar"]]
    st.caption(f"Showing {len(show):,} of {len(gdf):,} variants")
    st.dataframe(
        show, hide_index=True, width="stretch", height=420,
        column_config={
            "name": st.column_config.TextColumn("HGVS name", width="large"),
            "protein_change": "Protein change",
            "consequence": "Consequence",
            "classification": "Classification",
            "stars": st.column_config.NumberColumn("Stars", format="%d ★"),
            "last_evaluated_year": st.column_config.NumberColumn("Last evaluated", format="%d"),
            "n_submitters": "Submitters",
            "conditions": st.column_config.TextColumn("Conditions", width="large"),
            "clinvar": st.column_config.LinkColumn("ClinVar", display_text="open ↗"),
        },
    )
    st.download_button("Download filtered table (CSV)", show.to_csv(index=False), f"{gene}_clinvar_variants.csv",
                       mime="text/csv")

# --- Phase 2: predictor scores -------------------------------------------------
with tab_scores:
    if gene not in PREDICTOR_GENES:
        st.info(f"AlphaMissense scores are precomputed for {', '.join(PREDICTOR_GENES)} only, to keep the "
                "app small. Pick one of these genes to see this tab.")
    else:
        sc = get_scores()
        sc = sc[sc["gene"] == gene].merge(
            gdf[["variation_id", "classification", "protein_position"]], on="variation_id")
        sc = sc[sc["classification"] != "Other"]
        st.caption(
            f"{sc['am_score'].notna().sum():,} ClinVar missense single-nucleotide variants in {gene} with an "
            "AlphaMissense score. Dotted lines mark AlphaMissense's published thresholds (0.34 and 0.564). "
            "P/LP and B/LB serve as truth labels; VUS and conflicting variants are shown for context only."
        )

        left2, right2 = st.columns(2)
        with left2:
            st.markdown("### Do scores separate pathogenic from benign?")
            st.plotly_chart(plots_predictors.score_violins(sc, gene), width="stretch")
            st.caption(takeaways.violins(sc))
        with right2:
            st.markdown("### Calls at the recommended thresholds")
            cm = stats.am_confusion(sc)
            st.plotly_chart(plots_predictors.confusion_heatmap(cm, gene), width="stretch")
            st.caption(takeaways.confusion(cm))

        with st.expander("Mann-Whitney U test details (all pairs)"):
            tests = stats.mann_whitney(sc, "am_score")
            tests["group_1"], tests["group_2"] = tests["group_1"].map(plots.SHORT), tests["group_2"].map(plots.SHORT)
            for col in ["p", "p_bonferroni"]:
                tests[col] = tests[col].map(stats.format_p) if col in tests else "not tested"
            st.dataframe(tests[["group_1", "group_2", "n_1", "n_2", "U", "p", "p_bonferroni", "auc"]],
                         hide_index=True, width="stretch",
                         column_config={"U": st.column_config.NumberColumn(format="%.0f"),
                                        "auc": st.column_config.NumberColumn("AUC", format="%.2f")})
            st.caption("Two-sided tests with Bonferroni correction for 3 comparisons. "
                       "AUC = probability that a random variant from group 1 scores higher than one from group 2.")

        st.markdown("### Where do high scores fall in the protein?")
        st.plotly_chart(plots_predictors.score_along_protein(sc, gene, domains.get(gene)), width="stretch")
        st.caption(takeaways.along_protein(sc))

        st.markdown("### Are the scores calibrated?")
        st.plotly_chart(plots_predictors.calibration_plot(sc, gene), width="stretch")
        st.caption(takeaways.calibration(sc))
        st.caption("Error bars: 95% Wilson confidence intervals. Bins with fewer than 5 classified variants are hidden. "
                   "AlphaMissense's thresholds were themselves tuned using ClinVar, so agreement here is partly "
                   "circular and likely overstates performance on truly new variants.")
