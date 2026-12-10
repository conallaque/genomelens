# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""G6PD deficiency: a labeled estimate beside the oxidative-drug row (E-847). Synthetic rows only; the row's own refusal and every total are unchanged."""
from __future__ import annotations

import econ.health_economics as he
from core import provenance_labels as pl
from econ.pathway import economic_refusal
from econ.totals import row_estimates as re_

WTP = 118_891.36
ROW = {"gene": "G6PD", "finding": "G6PD deficiency — oxidative drug avoidance", "label": "", "drug": ""}


def test_the_estimate_is_built_only_for_the_oxidative_drug_row():
    kw = dict(pgx_unresolved=[], wtp=WTP, sex="m")
    assert [e["kind"] for e in re_.build(**kw, rows=[ROW])] == ["g6pd_oxidant_drugs"]
    assert not re_.build(**kw, rows=[{"gene": "G6PD", "drug": "rasburicase", "finding": "G6PD (rasburicase)"}])
    assert not re_.build(**kw, rows=[{"gene": "TPMT", "drug": "thiopurines", "finding": "TPMT (thiopurines)"}])


def test_it_is_shown_on_that_row_only_and_forms_no_dollar_total():
    est = re_.build(pgx_unresolved=[], wtp=WTP, sex="m", rows=[ROW])
    got = re_.shown_for(ROW, est)
    assert len(got) == 1 and got[0]["value_usd"] == 0.0 and got[0]["estimate"] == "g6pd_oxidant_drugs"
    assert not re_.shown_for({"gene": "G6PD", "drug": "rasburicase", "finding": "G6PD (rasburicase)"}, est)


def test_it_is_labeled_cited_flagged_and_states_what_it_leaves_out():
    e = re_.g6pd_estimate(wtp=WTP)
    assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and e["flag"] and "Not in any total" in e["basis"]
    for needle in ("Medical Expenditure Panel Survey", "PMID 28830424", "PMID 21478917", "NOT counted", "FLAG: ceiling"):
        assert needle in e["basis"], needle
    assert "1 in " in e["text"] and "at most about $" in e["text"]


def test_the_ceiling_follows_the_ten_year_exposure():
    e = re_.g6pd_estimate(wtp=WTP)
    p10 = 1.0 - (1.0 - 116_358 / 267_010_990) ** 10
    assert abs(float(e["text"].split("$")[1].split(" ")[0].replace(",", "")) - p10 * 20_000) < 1


def test_the_row_stays_unvalued_in_every_total_with_its_own_refusal():
    econ = he.analyze_health_economics({}, None, metal_oxidative_result={"predictions": [{"econ_gene": "G6PD", "risk_allele_dose": 1, "trait": "G6PD", "result": "carrier"}]})
    row = next(f for f in econ["findings_with_economics"] if "G6PD" in f["finding"])
    assert economic_refusal(row) == he._g6pd_not_valued() and row["roi"] is None
