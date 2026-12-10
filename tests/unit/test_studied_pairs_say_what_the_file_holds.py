# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 H-16: the urinary section listed 26 gene-condition pairs "studied but not read as findings" and said "nothing is said about them
either way". Each pair now states what this file holds in its gene: the gene-detection reading where the gene has a transcript model, else
the ClinVar screen's pathogenic count for the gene. Research only, never a headline. SYNTHETIC results -- NOT A REAL PERSON.
"""
from __future__ import annotations

import html as _html
import re

from report.urologic_detection_html import _not_read


def _t(h: str) -> str:
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


ENTRIES = [{"gene": "CHRM3", "disease": "d1", "name": "Condition one", "inheritance": "autosomal recessive", "validity": "MODERATE", "reasons": []},
           {"gene": "ZZZ9", "disease": "d2", "name": "Condition two", "inheritance": "autosomal dominant", "validity": "LIMITED", "reasons": []},
           {"gene": "GENEM", "disease": "d3", "name": "Condition three", "inheritance": "autosomal dominant", "validity": "LIMITED", "reasons": []}]


def test_each_pair_says_what_the_file_holds():
    res = {"genes": {"GENEM": {"n_variants": 4, "n_pathogenic": 0, "n_plp_limited_review": 0}}}
    cv = {"available": True, "findings": [{"gene": "CHRM3", "significance": "Pathogenic", "is_vus": False},
                                          {"gene": "CHRM3", "significance": "Uncertain_significance", "is_vus": True}]}
    t = _t(_not_read(ENTRIES, res, cv))
    assert "nothing is said about them either way" not in t and "In this file" in t
    assert "1 pathogenic or likely pathogenic variant in the ClinVar screen" in t                 # CHRM3: no model, read by the ClinVar screen
    assert "no pathogenic or likely pathogenic variant in the ClinVar screen" in t                 # ZZZ9
    assert "4 small variants read in GENEM; none pathogenic" in t                                  # a gene with a transcript model


def test_without_the_clinvar_screen_the_cell_says_so():
    t = _t(_not_read(ENTRIES[1:2], {"genes": {}}, None))
    assert "not read here: no transcript model and no ClinVar screen result for this file" in t
