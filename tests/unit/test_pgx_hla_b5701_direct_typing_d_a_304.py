# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PGx card's HLA-B*57:01 call reads the direct typing when one covers it (RC7 D-A-304, "Wire them in"). SYNTHETIC TYPING, NOT A REAL PERSON.

The card and grid called B*57:01 from the rs2395029 tag while the allergy section, from the same run, said a typing had been supplied. These tests require the card to take the typing's answer, to keep the tag beside it,
to leave an uncovered allele on the tag, and to leave every recommendation string exactly as it was.
"""
from __future__ import annotations

import pandas as pd

from pgx import hla_direct
from pgx.core import GENES, analyze_pgx

TYPING = {"method": "direct", "resolution": "two_field", "source": "T1K on this WGS alignment: computational typing from the reads, not a clinical laboratory result"}


def _frame(genotype: str | None):
    rows = [] if genotype is None else [{"rsid": "rs2395029", "chrom": "6", "pos": 31464002, "genotype": genotype}]
    df = pd.DataFrame(rows, columns=["rsid", "chrom", "pos", "genotype"]).set_index("rsid", drop=False)
    df.attrs["build"] = "grch38"
    return df


def _card(frame, typing):
    return analyze_pgx(frame, hla_direct_typing=typing)["per_gene"]["HLA-B*57:01"]


def test_a_typed_carrier_is_positive_beside_a_negative_tag_and_says_direct_typing():
    typing = {**TYPING, "alleles": ["B*57:01", "B*07:02", "A*01:01", "A*02:01"]}
    tag = _card(_frame("TT"), None)
    card = _card(_frame("TT"), typing)
    assert tag["phenotype_code"] == "NEG" and "tag" in tag["phenotype"]
    assert card["phenotype_code"] == "POS" and "direct typing" in card["phenotype"] and card["typing_method"] == "direct"
    assert card["tag_result"]["phenotype_code"] == "NEG", "the tag call stays beside the typing and does not decide"
    assert card["typed_alleles"] == ["B*57:01", "B*07:02"] and "T1K" in card["typing_source"]


def test_a_typed_non_carrier_is_negative_even_where_the_tag_is_not_read():
    typing = {**TYPING, "alleles": ["B*35:01", "B*07:02"]}
    card = _card(_frame(None), typing)
    assert card["phenotype_code"] == "NEG" and card["indeterminate"] is False and "direct typing" in card["phenotype"]
    assert _card(_frame(None), None)["phenotype_code"] == "IND"


def test_a_typing_that_does_not_cover_the_allele_leaves_the_card_on_the_tag():
    only_one_b = {**TYPING, "alleles": ["B*57:01", "A*01:01", "A*02:01"]}
    assert _card(_frame("GG"), only_one_b) == _card(_frame("GG"), None)
    assert hla_direct.apply({"is_binary": True, "phenotype_code": "IND"}, {"method": "inferred", "alleles": ["B*57:01", "B*57:01"]})["phenotype_code"] == "IND"


def test_no_recommendation_text_changes():
    typing = {**TYPING, "alleles": ["B*57:01", "B*07:02"]}
    assert _card(_frame("GG"), typing)["drug_recs"] == GENES["HLA-B*57:01"]["drug_recs"] == _card(_frame("GG"), None)["drug_recs"]
