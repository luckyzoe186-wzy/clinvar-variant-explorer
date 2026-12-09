"""Fetch protein length and domain annotations from UniProt for each app gene.

Usage:
    python -m src.fetch_uniprot

Saves data/processed/uniprot_domains.json (a few KB). Fetching once here,
instead of on every page load, keeps the app fast and working offline.

Source: UniProt Consortium. UniProt: the Universal Protein Knowledgebase in 2025.
Nucleic Acids Res. 2025;53(D1):D609-D617. REST API docs: https://www.uniprot.org/help/api
"""

import json
import time
from pathlib import Path

import requests

from src.gene_list import GENES

OUT_PATH = Path(__file__).resolve().parents[1] / "data" / "processed" / "uniprot_domains.json"
SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
# Structured features we draw under the lollipop plot.
FEATURE_TYPES = {"Domain", "DNA binding", "Zinc finger"}


def fetch_gene(gene: str) -> dict | None:
    """Return {accession, length, domains:[{name,start,end}]} for the human,
    reviewed (Swiss-Prot) entry of a gene, or None if not found."""
    params = {
        # gene_exact avoids matching e.g. "BRCA1-associated protein"
        "query": f"gene_exact:{gene} AND organism_id:9606 AND reviewed:true",
        "fields": "accession,gene_primary,length,ft_domain,ft_dna_bind,ft_zn_fing",
        "format": "json",
        "size": 10,
    }
    resp = requests.get(SEARCH_URL, params=params, timeout=30)
    resp.raise_for_status()
    # gene_exact also matches old aliases (e.g. a query for GLA can return a
    # different protein), so keep only the entry whose *primary* name matches.
    results = [
        r for r in resp.json().get("results", [])
        if r.get("genes") and r["genes"][0].get("geneName", {}).get("value") == gene
    ]
    if not results:
        return None
    entry = results[0]
    domains = [
        {
            # Some features have an empty description (e.g. TP53's DNA-binding
            # region), so fall back to the feature type.
            "name": f.get("description") or f.get("type", "Domain"),
            "start": f["location"]["start"]["value"],
            "end": f["location"]["end"]["value"],
        }
        for f in entry.get("features", [])
        if f.get("type") in FEATURE_TYPES
    ]
    return {
        "accession": entry["primaryAccession"],
        "length": entry["sequence"]["length"],
        "domains": domains,
    }


def main() -> None:
    out = {}
    for gene in GENES:
        info = fetch_gene(gene)
        if info is None:
            print(f"  {gene}: not found")
            continue
        out[gene] = info
        print(f"  {gene}: {info['accession']}, {info['length']} aa, {len(info['domains'])} domains")
        time.sleep(0.2)  # be polite to the public API
    OUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    OUT_PATH.write_text(json.dumps(out, indent=1))
    print(f"Saved {len(out)} genes -> {OUT_PATH}")


if __name__ == "__main__":
    main()
