"""Turn ClinVar's raw variant_summary.txt.gz into a small, app-ready parquet file.

Usage:
    python -m src.preprocess_clinvar                 # the 84 ACMG SF v3.3 genes (default)
    python -m src.preprocess_clinvar --genes FBN1 TP53 BRCA1
    python -m src.preprocess_clinvar --all-genes     # every gene (~160 MB, local use only)

Pipeline (one pass over the raw file, in chunks to keep memory low):
    1. Keep GRCh38 rows only (the raw file lists each variant once per assembly).
    2. Keep variants assigned to exactly one gene.
    3. Clean the free-text classification into 5 groups.
    4. Convert ReviewStatus text into 0-4 "gold stars" (ClinVar's own scale).
    5. Parse the HGVS name into protein change, protein position and consequence.
    6. Extract the year from LastEvaluated.
    7. Save to data/processed/clinvar_variants.parquet.
"""

import argparse
import json
import re
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from src.gene_list import GENES

ROOT = Path(__file__).resolve().parents[1]
RAW_PATH = ROOT / "data" / "raw" / "variant_summary.txt.gz"
OUT_PATH = ROOT / "data" / "processed" / "clinvar_variants.parquet"

# Only the raw columns we need: reading fewer columns is much faster.
RAW_COLUMNS = [
    "VariationID",
    "Type",
    "Name",
    "GeneSymbol",
    "ClinicalSignificance",
    "LastEvaluated",
    "PhenotypeList",
    "Assembly",
    "Chromosome",
    "Start",
    "ReviewStatus",
    "NumberSubmitters",
    "PositionVCF",          # VCF-style coordinates: used to join predictor scores
    "ReferenceAlleleVCF",
    "AlternateAlleleVCF",
]

# Display order used everywhere in the app (legends, stacked bars, tables).
CLASS_ORDER = [
    "Pathogenic/Likely pathogenic",
    "VUS",
    "Likely benign/Benign",
    "Conflicting",
    "Other",
]


# ---------------------------------------------------------------------------
# 1. Classification: ~hundreds of raw strings -> 5 groups
# ---------------------------------------------------------------------------
PATHOGENIC_TERMS = {
    "pathogenic",
    "likely pathogenic",
    "pathogenic, low penetrance",
    "likely pathogenic, low penetrance",
}
BENIGN_TERMS = {"benign", "likely benign"}


def clean_classification(raw: str) -> str:
    """Map a raw ClinicalSignificance string to one of CLASS_ORDER.

    Examples of raw values:
        "Pathogenic/Likely pathogenic"            -> Pathogenic/Likely pathogenic
        "Benign/Likely benign"                    -> Likely benign/Benign
        "Uncertain significance"                  -> VUS
        "Conflicting classifications of pathogenicity" -> Conflicting
        "Pathogenic; risk factor"                 -> Pathogenic/Likely pathogenic
        "not provided", "drug response", ...      -> Other
    """
    if not isinstance(raw, str):
        return "Other"
    text = raw.strip().lower()
    if "conflicting" in text:
        return "Conflicting"

    # Text after ";" is a secondary label (e.g. "; risk factor"); the germline
    # classification comes first, so we only look at that part.
    primary = text.split(";")[0].strip()
    # "Pathogenic/Likely pathogenic" -> {"pathogenic", "likely pathogenic"}
    terms = {t.strip() for t in primary.split("/")}

    if terms <= PATHOGENIC_TERMS:
        return "Pathogenic/Likely pathogenic"
    if terms <= BENIGN_TERMS:
        return "Likely benign/Benign"
    if terms == {"uncertain significance"}:
        return "VUS"
    return "Other"


# ---------------------------------------------------------------------------
# 2. Review status -> 0-4 stars (https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/)
# ---------------------------------------------------------------------------
def review_status_to_stars(status: str) -> int:
    if not isinstance(status, str):
        return 0
    s = status.lower()
    if "practice guideline" in s:
        return 4
    if "expert panel" in s:
        return 3
    if "multiple submitters, no conflicts" in s:
        return 2
    # "criteria provided, single submitter" and
    # "criteria provided, conflicting classifications" both earn 1 star.
    if s.startswith("criteria provided"):
        return 1
    return 0  # "no assertion criteria provided", "no classification provided", ...


# ---------------------------------------------------------------------------
# 3. HGVS name -> protein change, position, consequence
# ---------------------------------------------------------------------------
# A ClinVar Name looks like:  NM_000138.5(FBN1):c.3509G>A (p.Arg1170His)
PROTEIN_RE = re.compile(r"\(p\.([^)]+)\)")   # text inside "(p. ... )"
CDNA_RE = re.compile(r":(c\.[^\s]+)")         # "c.3509G>A"
TRANSCRIPT_RE = re.compile(r"^(N[MR]_\d+\.\d+)\(")  # "NM_000138.5"

AA3 = r"[A-Z][a-z]{2}"                        # three-letter amino acid, e.g. Arg
MISSENSE_RE = re.compile(rf"^{AA3}\d+{AA3}$")           # Arg1170His
NONSENSE_RE = re.compile(rf"^{AA3}\d+(Ter|\*)$")        # Arg1170Ter
POSITION_RE = re.compile(rf"^{AA3}(\d+)")               # first residue number
SPLICE_SITE_RE = re.compile(r"^c\.-?\*?\d+[+-][12](?!\d)")  # c.6038+1G>A (canonical +/-1,2)
INTRONIC_RE = re.compile(r"^c\.-?\*?\d+[+-]\d+")            # c.6038+15G>A


def parse_protein_change(name: str) -> str | None:
    """'NM_..(FBN1):c.3509G>A (p.Arg1170His)' -> 'Arg1170His' (or None)."""
    if not isinstance(name, str):
        return None
    m = PROTEIN_RE.search(name)
    return m.group(1) if m else None


def parse_cdna_change(name: str) -> str | None:
    if not isinstance(name, str):
        return None
    m = CDNA_RE.search(name)
    return m.group(1) if m else None


def parse_transcript(name: str) -> str | None:
    """'NM_000138.5(FBN1):c.3509G>A ...' -> 'NM_000138.5'.

    Protein positions are only comparable within one transcript, so the app
    plots variants on the gene's most common (usually MANE Select) transcript.
    """
    if not isinstance(name, str):
        return None
    m = TRANSCRIPT_RE.match(name)
    return m.group(1) if m else None


def protein_position(p_change: str | None) -> float:
    """'Arg1170His' -> 1170. NaN if there is no protein change."""
    if not p_change:
        return np.nan
    m = POSITION_RE.match(p_change)
    return float(m.group(1)) if m else np.nan


# Named differently from the "Other" *classification* so the two never get confused.
OTHER_CONSEQUENCE = "Complex / other"


def classify_consequence(p_change: str | None, c_change: str | None) -> str:
    """Infer the variant consequence from HGVS notation.

    The protein change is checked first because it is the most specific; if
    there is none (intronic / UTR variants), we fall back to the cDNA change.
    Order matters: e.g. 'Ter' must be checked before the generic missense rule.
    """
    if p_change:
        p = p_change
        if "fs" in p:
            return "Frameshift"
        if p.endswith("="):
            return "Synonymous"
        if p.startswith("Ter") or "ext" in p:
            return "Stop lost"
        # Arg1170Ter, or an indel that ends in a stop: Arg27_Ile28delinsLeuLeuTer
        if NONSENSE_RE.match(p) or p.endswith(("Ter", "*")):
            return "Nonsense"
        if re.match(r"^Met1(?!\d)", p):
            return "Start lost"
        if any(k in p for k in ("del", "ins", "dup")):
            return "Inframe indel"
        if MISSENSE_RE.match(p):
            return "Missense"
        return OTHER_CONSEQUENCE

    if c_change:
        if SPLICE_SITE_RE.match(c_change):
            return "Splice site"
        if INTRONIC_RE.match(c_change):
            return "Intronic"
        if c_change.startswith(("c.-", "c.*")):
            return "UTR"
    return OTHER_CONSEQUENCE


# ---------------------------------------------------------------------------
# Main pipeline
# ---------------------------------------------------------------------------
def load_grch38(raw_path: Path, genes: set[str] | None, chunksize: int = 500_000) -> pd.DataFrame:
    """Read the raw file in chunks, keeping only GRCh38, single-gene rows."""
    kept = []
    reader = pd.read_csv(
        raw_path,
        sep="\t",
        usecols=RAW_COLUMNS,
        dtype=str,            # read everything as text; we convert explicitly later
        chunksize=chunksize,
        low_memory=False,
    )
    for i, chunk in enumerate(reader, start=1):
        chunk = chunk[chunk["Assembly"] == "GRCh38"]
        # GeneSymbol is "-" for intergenic variants and "A;B;C" for large
        # multi-gene CNVs; neither fits a per-gene view.
        chunk = chunk[(chunk["GeneSymbol"] != "-") & ~chunk["GeneSymbol"].str.contains(";", na=True)]
        if genes:
            chunk = chunk[chunk["GeneSymbol"].isin(genes)]
        kept.append(chunk)
        print(f"  chunk {i}: kept {len(chunk):,} rows")
    return pd.concat(kept, ignore_index=True)


def clean(df: pd.DataFrame) -> pd.DataFrame:
    out = pd.DataFrame()
    out["variation_id"] = df["VariationID"].astype("int64")
    out["gene"] = df["GeneSymbol"]
    out["name"] = df["Name"]
    out["variant_type"] = df["Type"]
    out["chromosome"] = df["Chromosome"]
    out["position_grch38"] = pd.to_numeric(df["Start"], errors="coerce").astype("Int64")
    # Exact genomic allele (chrom, pos, ref, alt): the reliable key for joining
    # AlphaMissense scores, since protein numbering can differ between isoforms.
    out["pos_vcf"] = pd.to_numeric(df["PositionVCF"], errors="coerce").astype("Int64")
    out["ref_vcf"] = df["ReferenceAlleleVCF"].replace("na", None)
    out["alt_vcf"] = df["AlternateAlleleVCF"].replace("na", None)

    # Map each *unique* raw string once, then broadcast: far faster than
    # calling the function on millions of rows.
    out["clinsig_raw"] = df["ClinicalSignificance"]
    out["classification"] = df["ClinicalSignificance"].map(
        {v: clean_classification(v) for v in df["ClinicalSignificance"].unique()}
    )
    out["review_status"] = df["ReviewStatus"]
    out["stars"] = df["ReviewStatus"].map(
        {v: review_status_to_stars(v) for v in df["ReviewStatus"].unique()}
    ).astype("int8")
    out["n_submitters"] = pd.to_numeric(df["NumberSubmitters"], errors="coerce").astype("Int16")

    # HGVS parsing
    out["transcript"] = df["Name"].map(parse_transcript)
    out["protein_change"] = df["Name"].map(parse_protein_change)
    out["cdna_change"] = df["Name"].map(parse_cdna_change)
    out["protein_position"] = out["protein_change"].map(protein_position).astype("Int32")
    out["consequence"] = [
        classify_consequence(p, c) for p, c in zip(out["protein_change"], out["cdna_change"])
    ]

    # LastEvaluated looks like "Jun 29, 2010" or "-" when missing.
    dates = pd.to_datetime(df["LastEvaluated"], format="%b %d, %Y", errors="coerce")
    out["last_evaluated_year"] = dates.dt.year.astype("Int16")

    out["conditions"] = df["PhenotypeList"]

    # The same VariationID can appear more than once (e.g. alleles in a haplotype).
    out = out.drop_duplicates("variation_id")

    # Categorical dtypes shrink the file and keep a fixed legend order.
    out["classification"] = pd.Categorical(out["classification"], categories=CLASS_ORDER)
    for col in ["gene", "transcript", "variant_type", "chromosome", "consequence", "review_status"]:
        out[col] = out[col].astype("category")
    return out.reset_index(drop=True)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--raw", type=Path, default=RAW_PATH)
    parser.add_argument("--out", type=Path, default=OUT_PATH)
    parser.add_argument("--genes", nargs="*", help="Only keep these gene symbols")
    parser.add_argument("--all-genes", action="store_true", help="Keep every gene (large file)")
    args = parser.parse_args()

    genes = None if args.all_genes else set(args.genes or GENES)

    if not args.raw.exists():
        raise SystemExit(f"{args.raw} not found. Run: python -m src.download_clinvar")

    print(f"Reading {args.raw} ...")
    raw = load_grch38(args.raw, genes)
    print(f"Cleaning {len(raw):,} GRCh38 rows ...")
    df = clean(raw)

    args.out.parent.mkdir(parents=True, exist_ok=True)
    df.to_parquet(args.out, index=False, compression="zstd")
    size_mb = args.out.stat().st_size / 1e6
    print(f"Saved {len(df):,} variants in {df['gene'].nunique():,} genes -> {args.out} ({size_mb:.1f} MB)")
    print(df["classification"].value_counts().to_string())

    # Record which ClinVar release the app is showing (raw file's download date).
    meta = {
        "clinvar_file_date": date.fromtimestamp(args.raw.stat().st_mtime).isoformat(),
        "processed_on": date.today().isoformat(),
        "n_variants": int(len(df)),
        "n_genes": int(df["gene"].nunique()),
    }
    (args.out.parent / "metadata.json").write_text(json.dumps(meta, indent=1))


if __name__ == "__main__":
    main()
