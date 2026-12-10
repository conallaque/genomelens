# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""DPYD c.557A>G is scored as a decreased-function allele (ledger E-908, 2026-12-05; owner: "Yes, apply it"). Every recommendation string and every phenotype band stays byte-identical.

CPIC's diplotype table makes c.557A>G an Intermediate Metabolizer alone or homozygous (activity score 1.0), and the AEMPS/SEFF/SEOM table lists it as decreased function (cpic_data/PA166254881.json). Only the call changes.
"""
from __future__ import annotations

import json
from pathlib import Path

from pgx import core, dpyd

HERE = Path(__file__).resolve().parent


def test_recommendation_strings_and_bands_are_byte_identical_to_before():
    g = core.GENES["DPYD"]
    now = json.dumps({"drug_recs": g["drug_recs"], "bins": g["phenotype_bins"]}, sort_keys=True)
    assert now == (HERE / "dpyd_recs_pinned.json").read_text().strip()


def test_c557_is_a_verified_decreased_function_allele_at_its_own_position():
    a = dpyd.DPYD_ALLELES["rs115232898"]
    assert (a.coding, a.pos_grch38, a.plus_ref, a.plus_alt, a.activity_value) == ("c.557A>G", 97_699_474, "T", "C", 0.5)
    assert "rs115232898" in dpyd.verified_alleles() and not dpyd.audit_identity_declarations()


def test_scores_follow_cpics_table():
    assert dpyd.activity_score({"rs115232898": 1}) == (1.5, "")
    assert dpyd.activity_score({"rs115232898": 2}) == (1.0, "")
    assert dpyd.activity_score({"rs115232898": 1, "rs67376798": 1}) == (1.0, "")       # two decreased-function copies
    assert dpyd.phenotype_for(1.5) == "Intermediate Metabolizer (IM)"


def test_the_coverage_sentence_no_longer_lists_c557_as_untyped():
    text = " ".join(dpyd.NOT_TYPED_DPYD_ALLELES)
    assert "c.557A>G" not in text and "five rarer variants" in text


def test_the_dose_keys_state_the_existing_sentences_only():
    keys = {k: v for k, v in dpyd.DPYD_DOSE_BY_GENOTYPE.items() if k.startswith("c.557")}
    assert keys == {"c.557AA": "100% of the normal dose", "c.557AG": "50% of the normal dose", "c.557GG": "50% of the normal dose"}
