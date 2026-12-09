"""Download the genome-wide AlphaMissense score file into data/raw/.

Usage:
    python -m src.download_predictors

The file is large (~640 MB) and stays in data/raw/ (gitignored).
src/preprocess_predictors.py then extracts only the few genes the app needs.

Source (CC BY 4.0): Cheng J, et al. Accurate proteome-wide missense variant
effect prediction with AlphaMissense. Science. 2023;381:eadg7492.
https://zenodo.org/records/10813168

(REVEL was considered but left out: its terms allow non-commercial use but do
not address redistribution, so an extract could not be shared in a public repo.)
"""

from src.download_clinvar import RAW_DIR, download

FILES = {
    "AlphaMissense_hg38.tsv.gz":
        "https://zenodo.org/records/10813168/files/AlphaMissense_hg38.tsv.gz?download=1",
}

if __name__ == "__main__":
    for name, url in FILES.items():
        dest = RAW_DIR / name
        if dest.exists():
            print(f"{name} already downloaded")
            continue
        print(f"Downloading {name} ...")
        download(url, dest)
