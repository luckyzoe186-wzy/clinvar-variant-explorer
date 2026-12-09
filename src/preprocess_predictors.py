"""Attach AlphaMissense scores to ClinVar missense variants.

Usage (after src.download_predictors and src.preprocess_clinvar):
    python -m src.preprocess_predictors

Only the genes in PREDICTOR_GENES are kept, so the output is tiny (KB, not GB).

How the join works
------------------
AlphaMissense is keyed by genomic allele: (chromosome, GRCh38 position,
reference base, alternate base). ClinVar's VCF-style columns use the same key,
so we match on all four. This is more reliable than matching on protein
changes like "Arg1170His", whose numbering depends on the transcript isoform.
We additionally require the amino-acid change to agree with ClinVar's, so a
score is only attached when both sources describe the same protein change.
"""

from pathlib import Path

import pandas as pd

from src.gene_list import PREDICTOR_GENES

ROOT = Path(__file__).resolve().parents[1]
AM_PATH = ROOT / "data" / "raw" / "AlphaMissense_hg38.tsv.gz"
PROCESSED = ROOT / "data" / "processed"
OUT_PATH = PROCESSED / "predictor_scores.parquet"
KEY = ["chrom", "pos", "ref", "alt"]

AA3_TO_1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E",
    "Gly": "G", "His": "H", "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F",
    "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}


def clinvar_missense_snvs() -> pd.DataFrame:
    """The variants we want scores for: single-nucleotide missense changes."""
    cv = pd.read_parquet(PROCESSED / "clinvar_variants.parquet")
    keep = (
        cv["gene"].isin(PREDICTOR_GENES)
        & (cv["consequence"] == "Missense")
        & (cv["variant_type"] == "single nucleotide variant")
        & cv["pos_vcf"].notna()
    )
    cv = cv.loc[keep, ["variation_id", "gene", "chromosome", "pos_vcf", "ref_vcf", "alt_vcf", "protein_change"]]
    cv = cv.rename(columns={"chromosome": "chrom", "pos_vcf": "pos", "ref_vcf": "ref", "alt_vcf": "alt"})
    cv["chrom"] = cv["chrom"].astype(str)
    cv["pos"] = cv["pos"].astype("int64")
    cv["gene"] = cv["gene"].astype(str)
    # "Arg1170His" -> ("R", "H") for the amino-acid agreement check
    cv["aa_ref"] = cv["protein_change"].str[:3].map(AA3_TO_1)
    cv["aa_alt"] = cv["protein_change"].str[-3:].map(AA3_TO_1)
    return cv.reset_index(drop=True)


def scan_alphamissense(wanted: pd.DataFrame, chunksize: int = 2_000_000) -> pd.DataFrame:
    """Stream the ~70-million-row file, keeping rows at positions we need.

    Filtering each chunk by position *before* any merge keeps memory small.
    """
    positions, chroms = set(wanted["pos"]), set(wanted["chrom"])
    # The file starts with 3 copyright lines, then a header beginning "#CHROM".
    reader = pd.read_csv(
        AM_PATH, sep="\t", skiprows=3, chunksize=chunksize, dtype=str,
        usecols=["#CHROM", "POS", "REF", "ALT", "protein_variant", "am_pathogenicity", "am_class"],
    )
    kept = []
    for i, chunk in enumerate(reader, start=1):
        chunk = chunk.rename(columns={"#CHROM": "chrom", "POS": "pos", "REF": "ref", "ALT": "alt"})
        chunk["chrom"] = chunk["chrom"].str.removeprefix("chr")
        chunk["pos"] = chunk["pos"].astype("int64")
        kept.append(chunk[chunk["chrom"].isin(chroms) & chunk["pos"].isin(positions)])
        if i % 10 == 0:
            print(f"  {i * chunksize / 1e6:.0f}M rows scanned")
    am = pd.concat(kept, ignore_index=True)
    am["am_score"] = am["am_pathogenicity"].astype(float)
    # protein_variant looks like "R1170H": first and last letters are the amino acids.
    am["am_aa_ref"], am["am_aa_alt"] = am["protein_variant"].str[0], am["protein_variant"].str[-1]
    return am


def main() -> None:
    wanted = clinvar_missense_snvs()
    print(f"ClinVar missense SNVs in {', '.join(PREDICTOR_GENES)}: {len(wanted):,}")
    print("Scanning AlphaMissense ...")
    am = scan_alphamissense(wanted)

    out = wanted.merge(
        am, left_on=KEY + ["aa_ref", "aa_alt"], right_on=KEY + ["am_aa_ref", "am_aa_alt"], how="left"
    ).drop_duplicates("variation_id")  # overlapping genes can give a second row per allele

    # QA: alleles found at the right position but describing a different amino-acid change.
    allele_hits = wanted.merge(am[KEY].drop_duplicates(), on=KEY)
    scored = out["am_score"].notna().sum()
    print(f"Scored {scored:,} of {len(wanted):,} variants "
          f"({len(allele_hits) - scored:,} allele matches dropped for amino-acid disagreement)")

    result = out[["variation_id", "gene", "protein_change", "am_score", "am_class"]]
    result.to_parquet(OUT_PATH, index=False)
    print(f"Saved {len(result):,} rows -> {OUT_PATH} ({OUT_PATH.stat().st_size / 1e3:.0f} KB)")
    print(result.groupby("gene")["am_score"].agg(["size", "count"]).rename(
        columns={"size": "missense SNVs", "count": "with score"}).to_string())


if __name__ == "__main__":
    main()
