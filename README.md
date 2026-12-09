# ClinVar Variant Explorer

An interactive web app for exploring how genetic variants in a gene are classified in
[ClinVar](https://www.ncbi.nlm.nih.gov/clinvar/), where they fall in the protein, and
how well reviewed those classifications are.

**Live demo:** https://clinvar-variant-explorer.streamlit.app/ (hosted on Streamlit Community Cloud;
the app may take ~30 s to wake up if nobody has opened it recently)

<!-- Screenshots: add after deployment
![Overview](docs/screenshot_overview.png)
![Lollipop plot](docs/screenshot_lollipop.png)
-->

## What it shows

Pick one of the 84 genes on the ACMG Secondary Findings list (e.g. FBN1, BRCA1, TP53) to see:

| View | Question it answers |
|---|---|
| Summary cards | How many variants, and how are they classified? |
| Lollipop plot (one track per classification) + UniProt domains | Where along the protein do pathogenic vs. benign variants fall? |
| Stacked proportion bars | Does the consequence type (missense, nonsense, splice …) predict classification? |
| Review-status dot plot | How much expert review stands behind each classification? |
| Trend lines | When were variants last evaluated? |
| Filterable table | Which specific variants match my filters? (links to ClinVar, CSV export) |

Each chart has a one-sentence takeaway that is computed from the data, so it stays accurate for every gene.

### AlphaMissense tab (BRCA1, TP53, FBN1, MYH7, LDLR)

| View | Question it answers |
|---|---|
| Violin + box plot, Mann-Whitney U | Do AlphaMissense scores separate P/LP from B/LB variants? (Bonferroni-corrected p, AUC) |
| Confusion matrix | How do AlphaMissense's published classes (likely benign / ambiguous / likely pathogenic) line up with ClinVar? |
| Score along the protein | Where do high-scoring variants, including VUS, fall relative to protein domains? |
| Calibration plot | Of variants scored around 0.8, what fraction are actually P/LP? (95% Wilson CIs) |

## Run locally

```bash
git clone <this repo> && cd clinvar-variant-explorer
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
streamlit run app.py
```

The processed data (`data/processed/`, ~13 MB) is included, so the app runs without downloading anything.

### Rebuild the data from scratch (optional)

```bash
python -m src.download_clinvar       # ~440 MB → data/raw/ (gitignored)
python -m src.preprocess_clinvar     # → data/processed/clinvar_variants.parquet
python -m src.fetch_uniprot          # → data/processed/uniprot_domains.json
python -m src.download_predictors    # ~640 MB AlphaMissense → data/raw/
python -m src.preprocess_predictors  # → data/processed/predictor_scores.parquet (~330 KB)
python -m pytest -q                  # unit tests for the cleaning rules
```

`python -m src.preprocess_clinvar --all-genes` processes every gene (~160 MB, for local use).

## How the data is processed

`src/preprocess_clinvar.py` reads ClinVar's `variant_summary.txt.gz` in chunks and:

1. **Keeps GRCh38 rows only** (the file lists each variant once per genome build) and variants assigned to a single gene.
2. **Groups classifications into 5 categories**: Pathogenic/Likely pathogenic, VUS,
   Likely benign/Benign, Conflicting, Other. Secondary labels after `;` (e.g. "; risk factor") are ignored.
3. **Converts review status to 0–4 stars** following [ClinVar's definitions](https://www.ncbi.nlm.nih.gov/clinvar/docs/review_status/).
4. **Parses the HGVS name** (e.g. `NM_000138.5(FBN1):c.3509G>A (p.Arg1170His)`) into the transcript,
   protein change, residue number and consequence (missense, nonsense, frameshift, in-frame indel,
   start/stop lost, synonymous, canonical splice site ±1/2, intronic, UTR).
5. **Extracts the year** from `LastEvaluated`.

The lollipop plot uses each gene's most common transcript (normally MANE Select), because residue numbers differ between isoforms.

`src/preprocess_predictors.py` streams the genome-wide AlphaMissense file (~70 million rows) in chunks and
keeps only ClinVar missense SNVs in five genes. Scores are joined on the exact genomic allele
(chromosome, GRCh38 position, ref, alt) **and** a matching amino-acid change, rather than on protein
position, which depends on the isoform. 17,508 of 17,509 variants matched.

Statistics (`src/stats.py`): two-sided Mann-Whitney U tests (scores are bounded and skewed, so no
normality assumption) with Bonferroni correction for three pairwise comparisons, AUC as effect size,
and 95% Wilson intervals for calibration bins.

## Project structure

```
app.py                    Streamlit layout and widgets only
src/
  gene_list.py            ACMG SF v3.3 genes (with citations)
  download_clinvar.py     fetch raw ClinVar file
  preprocess_clinvar.py   cleaning pipeline (pure, unit-tested functions)
  fetch_uniprot.py        protein lengths + domains from the UniProt REST API
  download_predictors.py  fetch AlphaMissense genome-wide scores
  preprocess_predictors.py  join AlphaMissense scores to ClinVar missense variants
  stats.py                Mann-Whitney U, confusion matrix, calibration (unit-tested)
  plots_predictors.py     Phase 2 Plotly figures
  data.py                 load processed files, per-gene helpers
  plots.py                one Plotly figure function per chart
  takeaways.py            data-driven one-sentence captions
tests/                    pytest tests for the cleaning rules and statistics
data/processed/           small app-ready files (committed)
data/raw/                 raw downloads (gitignored)
```

## Design choices

- **Color**: one fixed color per classification: pathogenic = red, VUS = gray, benign = blue,
  conflicting = purple. The red/blue/purple set was checked with a color-vision-deficiency
  simulator (worst-case pair ΔE ≥ 8), and every chart also has a legend and hover labels, so color is never the only cue.
- **Gene scope**: the deployed app includes the 84 ACMG SF v3.3 genes, a cited, objective list that
  keeps the data small enough for GitHub and Streamlit Community Cloud.
- No pie charts, 3D charts or dual axes.

## Data sources

- **ClinVar**: Landrum MJ, et al. ClinVar: improvements to accessing data. *Nucleic Acids Res.* 2020;48(D1):D835–D844.
  Data from `ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz` (release date shown in the app sidebar).
- **UniProt**: The UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025. *Nucleic Acids Res.* 2025;53(D1):D609–D617.
- **AlphaMissense** (CC BY 4.0): Cheng J, et al. Accurate proteome-wide missense variant effect prediction with
  AlphaMissense. *Science.* 2023;381:eadg7492. Scores from [Zenodo record 10813168](https://zenodo.org/records/10813168);
  this repo contains an extract for five genes only.
- **ACMG SF gene list**: Miller DT, et al. ACMG SF v3.2 list for reporting of secondary findings in clinical exome and genome sequencing.
  *Genet Med.* 2023;25(8):100866 (PMID 37347242); v3.3 update: Lee K, et al. *Genet Med.* 2025 (PMID 40568962).

All data used is public. No private, unpublished or controlled-access data is included.

## Limitations

- **For education only. Not for clinical decisions.** ClinVar classifications are submitted by many labs,
  change over time, and should be interpreted by qualified professionals.
- Classification groups are simplified; e.g. "Pathogenic/Benign" mixtures and somatic-only records fall under "Other".
- Consequences are inferred from HGVS text rather than a variant effect predictor, so complex variants
  (e.g. those spanning an exon–intron boundary) are labeled "Complex / other".
- `LastEvaluated` is the date of the most recent review, not first submission, so the trend chart over-represents recent years.
- UniProt's canonical isoform can differ from ClinVar's transcript (notably TTN and WT1), so domain positions may be offset for those genes.
- Only variants assigned to a single gene are included; large multi-gene copy-number variants are excluded.
- **Predictor results are partly circular.** AlphaMissense's thresholds were tuned using ClinVar, so its
  agreement with ClinVar here likely overstates performance on genuinely new variants.
- Calibration reflects ClinVar's mix of submitted variants (e.g. very few benign missense variants in some genes),
  not true population risk.
- AlphaMissense scores are included for five genes only. REVEL was considered but left out because its terms
  do not address redistribution.
