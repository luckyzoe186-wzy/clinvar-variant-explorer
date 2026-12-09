"""The genes included in the deployed app.

We use the ACMG Secondary Findings list v3.3 (84 genes): a public, peer-reviewed
list of genes where a pathogenic variant is medically actionable. Using a cited
list (rather than hand-picking) keeps the selection objective and keeps the
processed data file small enough for GitHub and Streamlit Community Cloud.

Sources:
  v3.2 (81 genes): Miller DT et al. Genet Med. 2023;25(8):100866. PMID: 37347242
  v3.3 adds PLN, ABCD1, CYP27A1: Lee K et al. Genet Med. 2025. PMID: 40568962
"""

ACMG_SF_V3_3 = {
    "Cancer predisposition": [
        "APC", "BMPR1A", "BRCA1", "BRCA2", "MAX", "MEN1", "MLH1", "MSH2", "MSH6",
        "MUTYH", "NF2", "PALB2", "PMS2", "PTEN", "RB1", "RET", "SDHAF2", "SDHB",
        "SDHC", "SDHD", "SMAD4", "STK11", "TMEM127", "TP53", "TSC1", "TSC2",
        "VHL", "WT1",
    ],
    "Cardiovascular": [
        # aortopathy
        "ACTA2", "COL3A1", "FBN1", "MYH11", "SMAD3", "TGFBR1", "TGFBR2",
        # cardiomyopathy
        "ACTC1", "BAG3", "DES", "DSC2", "DSG2", "DSP", "FLNC", "LMNA", "MYBPC3",
        "MYH7", "MYL2", "MYL3", "PKP2", "PLN", "PRKAG2", "RBM20", "TMEM43",
        "TNNC1", "TNNI3", "TNNT2", "TPM1", "TTN",
        # arrhythmia
        "CALM1", "CALM2", "CALM3", "CASQ2", "KCNH2", "KCNQ1", "RYR2", "SCN5A", "TRDN",
        # familial hypercholesterolemia
        "APOB", "LDLR", "PCSK9",
    ],
    "Metabolic and other": [
        "ABCD1", "ACVRL1", "ATP7B", "BTD", "CACNA1S", "CYP27A1", "ENG", "GAA",
        "GLA", "HFE", "HNF1A", "OTC", "RPE65", "RYR1", "TTR",
    ],
}

# Flat lookups used by the preprocessing script and the app.
GENE_CATEGORY = {g: cat for cat, genes in ACMG_SF_V3_3.items() for g in genes}
GENES = sorted(GENE_CATEGORY)

# Buttons shown under the search box.
EXAMPLE_GENES = ["FBN1", "BRCA1", "TP53", "MYH7", "LDLR"]

# Phase 2 (AlphaMissense) is precomputed for these genes only, to keep
# the deployed data small. One or more per disease area, including the examples.
PREDICTOR_GENES = ["BRCA1", "TP53", "FBN1", "MYH7", "LDLR"]

assert len(GENES) == 84, len(GENES)
