# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CYP2B6 (efavirenz, sertraline) and ABCG2 (rosuvastatin): labeled estimates beside their rows, in no total (E-849). Synthetic rows only."""
from __future__ import annotations

from core import provenance_labels as pl
from econ.totals import row_estimates as re_

WTP = 118_891.36
KW = dict(pgx_unresolved=[], wtp=WTP, sex="m")


def _r(gene, drug):
    return [{"gene": gene, "drug": drug, "finding": f"{gene} ({drug})"}]


def test_each_estimate_is_built_only_for_its_own_gene_and_drug_row():
    assert [e["kind"] for e in re_.build(**KW, rows=_r("CYP2B6", "efavirenz"))] == ["cyp2b6_efavirenz"]
    assert [e["kind"] for e in re_.build(**KW, rows=_r("CYP2B6", "sertraline"))] == ["cyp2b6_sertraline"]
    assert [e["kind"] for e in re_.build(**KW, rows=_r("ABCG2", "rosuvastatin"))] == ["abcg2_rosuvastatin"]
    assert not re_.build(**KW, rows=_r("ABCG2", "atorvastatin")) and not re_.build(**KW, rows=_r("CYP2B6", "bupropion"))


def test_each_is_shown_on_its_row_only_with_no_dollar_value():
    est = re_.build(**KW, rows=_r("CYP2B6", "efavirenz") + _r("ABCG2", "rosuvastatin"))
    got = re_.shown_for(_r("ABCG2", "rosuvastatin")[0], est)
    assert [g["estimate"] for g in got] == ["abcg2_rosuvastatin"] and got[0]["value_usd"] == 0.0
    assert not re_.shown_for(_r("CYP2B6", "sertraline")[0], est)


def test_each_is_labeled_cited_and_flagged():
    for e in (re_.efavirenz_cyp2b6_estimate(wtp=WTP), re_.sertraline_cyp2b6_estimate(wtp=WTP), re_.rosuvastatin_abcg2_estimate(wtp=WTP)):
        assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and e["flag"] and "FLAG" in e["basis"] and "Not in any total" in e["basis"] and e["value_usd"] == 0.0
    r = re_.rosuvastatin_abcg2_estimate(wtp=WTP)["basis"]
    assert "PMID 29950617" in r and "PMID 41105685" in r and "ClinCalc" in r
    assert "September 24, 2026" in re_.efavirenz_cyp2b6_estimate(wtp=WTP)["basis"]


def test_the_exposure_arithmetic_follows_the_counts():
    p = 1.0 - (1.0 - 14_395_580 / 267_010_990) ** 10
    assert f"{p:.0%}" in re_.rosuvastatin_abcg2_estimate(wtp=WTP)["text"]
    q = 1.0 - (1.0 - 10_233_568 / 267_010_990) ** 10
    assert f"{q:.0%}" in re_.sertraline_cyp2b6_estimate(wtp=WTP)["text"]


def test_no_drug_recommendation_text_is_written():
    for e in (re_.efavirenz_cyp2b6_estimate(wtp=WTP), re_.sertraline_cyp2b6_estimate(wtp=WTP), re_.rosuvastatin_abcg2_estimate(wtp=WTP)):
        assert "should" not in e["text"].lower() and "prescribe" not in e["text"].lower()
