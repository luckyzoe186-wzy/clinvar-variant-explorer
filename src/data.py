"""Load the processed files and slice them per gene.

Kept separate from the Streamlit code so it can be tested or reused in a
notebook without starting the app.
"""

import json
from pathlib import Path

import pandas as pd

PROCESSED = Path(__file__).resolve().parents[1] / "data" / "processed"
VARIANTS_PATH = PROCESSED / "clinvar_variants.parquet"
DOMAINS_PATH = PROCESSED / "uniprot_domains.json"
METADATA_PATH = PROCESSED / "metadata.json"
SCORES_PATH = PROCESSED / "predictor_scores.parquet"

# Consequences that change the protein sequence: the only ones that can be
# placed on an amino-acid axis in the lollipop plot.
PROTEIN_CONSEQUENCES = [
    "Missense", "Nonsense", "Frameshift", "Inframe indel", "Start lost", "Stop lost",
]


def load_variants() -> pd.DataFrame:
    return pd.read_parquet(VARIANTS_PATH)


def load_domains() -> dict:
    return json.loads(DOMAINS_PATH.read_text()) if DOMAINS_PATH.exists() else {}


def load_scores() -> pd.DataFrame:
    """AlphaMissense scores (Phase 2), precomputed for a few genes."""
    return pd.read_parquet(SCORES_PATH)


def load_metadata() -> dict:
    return json.loads(METADATA_PATH.read_text()) if METADATA_PATH.exists() else {}


def gene_variants(df: pd.DataFrame, gene: str) -> pd.DataFrame:
    """All variants for one gene, with unused category levels dropped."""
    out = df[df["gene"] == gene].copy()
    for col in ["transcript", "consequence", "variant_type", "review_status"]:
        out[col] = out[col].cat.remove_unused_categories()
    return out


def main_transcript(gdf: pd.DataFrame) -> str | None:
    """The transcript most variants are named on (normally the MANE Select one).

    ClinVar names a few variants on other isoforms, where residue numbering
    differs, so the lollipop plot uses only this transcript.
    """
    with_pos = gdf.dropna(subset=["protein_position"])
    if with_pos.empty:
        return None
    return with_pos["transcript"].value_counts().idxmax()
