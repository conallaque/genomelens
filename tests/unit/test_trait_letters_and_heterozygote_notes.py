# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Owner 12-03 "fix letters/labels" on D-A-508: only the wrong allele letters and labels change, every other word stays as written, and
the two-class sections gain one new sentence for heterozygotes with the paper's own figure and citation. SYNTHETIC genotypes -- NOT A
REAL PERSON.
"""
from __future__ import annotations

import pandas as pd
import pytest

from report.pages.polygenic import build_polygenic_traits_html, build_traits_html
from report.pages.wellness import build_wellness_html
from risk import polygenic_traits as PT
from risk import traits as T
from wellness import core as WC
from wellness import holistic_synthesis as HS


def df(rs: str, gt: str) -> pd.DataFrame:
    return pd.DataFrame({"genotype": {rs: gt}})


def test_cilantro_and_asparagus_name_the_risk_allele():
    assert "C-allele carriers are more likely to perceive cilantro" in PT._or6a2_cilantro(df("rs72921001", "CC"))["detail"]
    assert "Near OR2M7; G-allele carriers are less able" in PT._asparagus_anosmia(df("rs4481887", "GG"))["detail"]


def test_clock_labels_use_plus_strand_letters():
    calls = [PT._clock_chronotype(df("rs1801260", g))["call"] for g in ("AA", "AG", "GG")]
    assert calls == ["Morning-leaning tendency (A/A)", "Intermediate chronotype (A/G)", "Evening-leaning tendency (G/G)"]


def test_cyp1a2_star_label_and_intermediate_wording():
    assert T._trait_caffeine_speed(df("rs762551", "AA"))["result"] == "Fast caffeine metabolizer (CYP1A2 *1F/*1F)"
    assert WC._w_caffeine(df("rs762551", "AC"))["result"] == "Intermediate caffeine metabolism"
    assert WC._w_caffeine(df("rs762551", "AA"))["result"] == "Faster caffeine metabolism"
    nc = {"composite": {"cyp1a2_rs762551": "AC"}}
    assert "the intermediate caffeine-metabolism genotype" in HS._detect_coffee_synthesis(nc, None)["explanation"]
    assert "the faster caffeine-metabolism genotype" in HS._detect_coffee_synthesis({"composite": {"cyp1a2_rs762551": "AA"}}, None)["explanation"]


HET = [(T._trait_photic_sneeze, "rs10427255", "CT", "32.1%"), (PT._photic_sneeze, "rs10427255", "CT", "32.1%"),
       (T._trait_asparagus_smell, "rs4481887", "AG", "29.1%"), (PT._asparagus_anosmia, "rs4481887", "AG", "29.1%"),
       (T._trait_cilantro_aversion, "rs72921001", "AC", "0.81"), (PT._or6a2_cilantro, "rs72921001", "AC", "0.81"),
       (T._trait_chronotype, "rs1801260", "AG", "10 to 44 minutes"), (WC._w_chronotype, "rs1801260", "AG", "10 to 44 minutes")]


@pytest.mark.parametrize(("fn", "rs", "het", "figure"), HET, ids=[h[0].__name__ for h in HET])
def test_heterozygotes_get_a_cited_sentence_and_homozygotes_do_not(fn, rs, het, figure):
    note = fn(df(rs, het))["genotype_note"]
    assert figure in note and ("PMID" in note or "arXiv" in note)
    for hom in (het[0] * 2, het[1] * 2):
        assert "genotype_note" not in fn(df(rs, hom)), (fn.__name__, hom)


def test_the_pages_print_the_heterozygote_sentence():
    note = T._trait_photic_sneeze(df("rs10427255", "CT"))["genotype_note"]
    assert note in build_traits_html({"predictions": [T._trait_photic_sneeze(df("rs10427255", "CT"))]})
    f = PT._photic_sneeze(df("rs10427255", "CT"))
    assert f["genotype_note"] in build_polygenic_traits_html({"available": True, "categories": [f["category"]], "by_category": {f["category"]: [f]},
                                                               "n_findings": 1})
    w = WC._w_chronotype(df("rs1801260", "AG"))
    assert w["genotype_note"] in build_wellness_html({"predictions": [w], "by_category": {w["category"]: [w]}, "n_predictions": 1, "categories": [w["category"]]})
