"""Unit tests for the cleaning rules. Run with:  python -m pytest -q"""

import pytest

from src.preprocess_clinvar import (
    classify_consequence,
    clean_classification,
    parse_cdna_change,
    parse_protein_change,
    parse_transcript,
    protein_position,
    review_status_to_stars,
)


@pytest.mark.parametrize(
    "raw, expected",
    [
        ("Pathogenic", "Pathogenic/Likely pathogenic"),
        ("Pathogenic/Likely pathogenic", "Pathogenic/Likely pathogenic"),
        ("Likely pathogenic, low penetrance", "Pathogenic/Likely pathogenic"),
        ("Pathogenic; risk factor", "Pathogenic/Likely pathogenic"),
        ("Benign/Likely benign", "Likely benign/Benign"),
        ("Uncertain significance", "VUS"),
        ("Conflicting classifications of pathogenicity", "Conflicting"),
        ("not provided", "Other"),
        ("drug response", "Other"),
        ("Pathogenic/Benign", "Other"),  # contradictory mix is not P/LP or B/LB
        (None, "Other"),
    ],
)
def test_clean_classification(raw, expected):
    assert clean_classification(raw) == expected


@pytest.mark.parametrize(
    "status, stars",
    [
        ("practice guideline", 4),
        ("reviewed by expert panel", 3),
        ("criteria provided, multiple submitters, no conflicts", 2),
        ("criteria provided, single submitter", 1),
        ("criteria provided, conflicting classifications", 1),
        ("no assertion criteria provided", 0),
        ("no classification provided", 0),
    ],
)
def test_review_stars(status, stars):
    assert review_status_to_stars(status) == stars


NAME = "NM_000138.5(FBN1):c.3509G>A (p.Arg1170His)"


def test_parse_name():
    assert parse_protein_change(NAME) == "Arg1170His"
    assert parse_cdna_change(NAME) == "c.3509G>A"
    assert parse_transcript(NAME) == "NM_000138.5"
    assert protein_position("Arg1170His") == 1170


@pytest.mark.parametrize(
    "p, c, expected",
    [
        ("Arg1170His", "c.3509G>A", "Missense"),
        ("Arg529Ter", "c.1585C>T", "Nonsense"),
        ("Arg27_Ile28delinsLeuLeuTer", "c.80_83delinsTGCTG", "Nonsense"),
        ("Gly100fs", "c.298del", "Frameshift"),
        ("Leu100=", "c.300G>A", "Synonymous"),
        ("Met1?", "c.1A>G", "Start lost"),
        ("Ter2872GlnextTer?", "c.8614T>C", "Stop lost"),
        ("Cys1086del", "c.3256_3258del", "Inframe indel"),
        (None, "c.6038+1G>A", "Splice site"),
        (None, "c.6038-2A>G", "Splice site"),
        (None, "c.6038+15G>A", "Intronic"),
        (None, "c.-30C>T", "UTR"),
        (None, "c.*120A>G", "UTR"),
        (None, None, "Complex / other"),
    ],
)
def test_consequence(p, c, expected):
    assert classify_consequence(p, c) == expected
