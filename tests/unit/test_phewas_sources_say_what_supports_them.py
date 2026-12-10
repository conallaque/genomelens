# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-506: a biomarker-profile trait whose variants its cited GWAS does not report says so, instead of printing that GWAS as its source.

The GWAS Catalog record (data/validation/phewas_gwas_source_check.json, tools/research/build_phewas_gwas_source_check.py) shows that no
variant of six traits comes from the study each cites: WHR adjusted for BMI is scored with BMI and adiposity variants, CRP and risk
tolerance with candidate-gene variants, hearing loss with an HLA-DRB1*15:01 tag. The scores stay (the project's rule); each names what
its variants are.
"""
from __future__ import annotations

import html as _html
import json
import re
from pathlib import Path

import pandas as pd

from report.pages.polygenic import build_phewas_html
from risk import phewas
from tools.research import build_phewas_gwas_source_check as B

ROOT = Path(__file__).resolve().parents[2]
DOC = json.loads((ROOT / "data" / "validation" / "phewas_gwas_source_check.json").read_text())


def _text(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def test_the_record_checks_exactly_the_tables_variants():
    assert B.check(DOC) == []


def test_a_trait_none_of_whose_variants_its_cited_gwas_reports_carries_a_source_note():
    for name, rec in DOC["traits"].items():
        if all(v["from_cited_study"] == 0 for v in rec["variants"]):
            note = phewas.PHEWAS_TRAITS[name].get("source_note", "")
            assert note and "GWAS Catalog" in note, name


def test_the_page_prints_the_note_and_not_gwas_source_for_those_traits():
    g = {v[0]: v[1] + v[1] for n in B.TRAIT_WORDS for v in phewas.PHEWAS_TRAITS[n]["variants"]}
    res = phewas.analyze_phewas(pd.DataFrame({"genotype": g}))
    t = _text(build_phewas_html(res))
    for name in B.TRAIT_WORDS:
        note = phewas.PHEWAS_TRAITS[name]["source_note"]
        assert f"Source of the variants: {note}" in t, name
    for name in B.TRAIT_WORDS:
        assert f"GWAS source: {phewas.PHEWAS_TRAITS[name]['reference']}" not in t, name
