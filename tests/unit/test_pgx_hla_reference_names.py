# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""PGx and HLA names follow PharmVar 6.2.29, CPIC and IPD-IMGT/HLA 3.66.0 (E-338, E-339; Lane E's ground-truth check of 2026-11-30).

E-338: SLCO1B1 rs2306283 is *37 (formerly *1B); UGT1A1 rs887829 T is CPIC's *80, a tag for *28/*37; SLCO1B1 *17 is no longer defined.
E-339: a null HLA allele keeps its N through the two-field reduction and is never read as carried; program text uses colon-separated names;
the IPD-IMGT/HLA licence record cites the database's three papers and says T1K fetches it. SYNTHETIC inputs only.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pgx.core as pc
from core.data_licence import ASSETS
from core.hla_t1k import HlaAllele, HlaTyping, two_field
from pgx.hla import apply_direct_typing
from pgx.state import PGX_CAPABILITY

ROOT = Path(__file__).resolve().parents[2]


def _star(gene: str, rsid: str) -> str:
    return next(v["star_allele"] for v in pc.GENES[gene]["variants"] if v["rsid"] == rsid)


def test_slco1b1_and_ugt1a1_use_the_current_allele_names():
    assert _star("SLCO1B1", "rs2306283") == "*37" and _star("UGT1A1", "rs887829") == "*80"
    assert PGX_CAPABILITY["SLCO1B1"].tested_star_alleles == ("*37", "*5/*15")
    assert PGX_CAPABILITY["UGT1A1"].tested_star_alleles == ("*80",)
    assert not any("*17" in a for a in PGX_CAPABILITY["SLCO1B1"].untested_significant_alleles)


def test_the_ugt1a1_tag_names_the_repeat_it_stands_in_for():
    v = next(v for v in pc.GENES["UGT1A1"]["variants"] if v["rsid"] == "rs887829")
    # E-455 moved the -1.0 off `function_impact`: CPIC gives *80 itself an unknown function, and the tag's
    # inference now prints as an estimate beside an Indeterminate call (test_pgx_ugt1a1_tag_indeterminate.py).
    assert v["inferred_impact"] == -1.0 and "*28" in v["name"]


def test_a_null_allele_keeps_its_n_and_expressed_suffixes_keep_the_two_field_name():
    assert two_field("A*31:01:02:03N") == "A*31:01N"
    assert two_field("HLA-A*31:01:02:30Q") == "A*31:01" and two_field("B*57:01:01:01") == "B*57:01" and two_field("B*57:01") == "B*57:01"


def test_a_null_allele_is_not_carried_by_either_reading_of_a_direct_typing():
    t = HlaTyping(status="called", genes={"HLA-A": (HlaAllele(two_field("A*31:01:02:03N"), 5.0, 50.0), HlaAllele("A*02:01", 5.0, 50.0))})
    assert t.carries("A*31:01") is False
    row = apply_direct_typing({"status": "untested"}, {"allele": "HLA-A*31:01"}, {"alleles": ["A*31:01N", "A*02:01"], "source": "synthetic"})
    assert row["status"] == "negative" and row["dosage"] == 0
    row = apply_direct_typing({"status": "untested"}, {"allele": "HLA-A*31:01"}, {"alleles": ["A*31:01", "A*02:01"], "source": "synthetic"})
    assert row["status"] == "carrier (heterozygous)"


LEGACY = re.compile(r"\b(?:HLA-)?(?:A|B|C|DRB1|DRB5|DQB1|DQA1)\*\d{4}\b")
QUOTED_KEYS = {"citation", "effect_allele_quote", "effect_allele_quote_extra", "guideline", "statement", "title",
               "entry_locus_terms_found", "alternative_names", "hla_resolution_needed"}


def test_the_allergy_registrys_own_text_uses_colon_separated_hla_names():
    hits: list[str] = []

    def walk(node, key=""):
        if isinstance(node, dict):
            for k, v in node.items():
                walk(v, k)
        elif isinstance(node, list):
            for v in node:
                walk(v, key)
        elif isinstance(node, str) and key not in QUOTED_KEYS and LEGACY.search(node):
            hits.append(f"{key}: {node[:80]}")
    walk(json.loads((ROOT / "data/allergy/registry.json").read_text(encoding="utf-8")))
    assert hits == [], "a source's own wording may keep its legacy name; the program's text may not"


def test_the_imgt_hla_licence_record_cites_the_three_papers_and_names_the_t1k_fetch():
    a = ASSETS["ipd_imgt_hla"]
    assert "2026;54(D1):D1152-D1158" in a.attribution and "e15549" in a.attribution and "55:280-287" in a.attribution
    assert "T1K" in a.version and "no HLA caller" not in a.version
