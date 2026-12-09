"""Download ClinVar's variant_summary.txt.gz from the NCBI FTP site.

Usage:
    python -m src.download_clinvar

The file is ~400 MB compressed, so it lives in data/raw/ (which is gitignored).
NCBI updates it weekly; re-running this script fetches the latest release.
"""

from pathlib import Path

import requests

CLINVAR_URL = (
    "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
)
RAW_DIR = Path(__file__).resolve().parents[1] / "data" / "raw"
RAW_PATH = RAW_DIR / "variant_summary.txt.gz"


def download(url: str = CLINVAR_URL, dest: Path = RAW_PATH) -> Path:
    """Stream the file to disk in 1 MB chunks so it never sits fully in memory."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(dest.suffix + ".part")  # avoid leaving a half file on failure

    with requests.get(url, stream=True, timeout=60) as resp:
        resp.raise_for_status()
        total = int(resp.headers.get("Content-Length", 0))
        done = 0
        with open(tmp, "wb") as fh:
            for chunk in resp.iter_content(chunk_size=1 << 20):
                fh.write(chunk)
                done += len(chunk)
                if total:
                    print(f"\r{done / 1e6:,.0f} / {total / 1e6:,.0f} MB", end="")
    print()
    tmp.replace(dest)
    return dest


if __name__ == "__main__":
    path = download()
    print(f"Saved to {path}")
