# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ABCA3 (2026-09-30): the carrier table and the published estimates
disagree by more than an order of magnitude, and the report says so beside
the partner figure. The cost of the condition is a labeled default (project,
2026-10-30, under the 2026-10-15 rule that everything has a cost): built from
US prices of its first-year hospital events, shown with its parts and
assumptions, and never the carrier's own money or part of any total.
Synthetic findings; no personal data."""
from __future__ import annotations

import contextlib
import dataclasses
import io
import json
import re

import pytest

import econ.totals.health_economics as he
import econ.voi.value_of_information as voi
from econ.parameters.currency import inflate_usd, usd
from econ.pathways.reproductive import reproductive_information as ri
from econ.pathways.reproductive.reproductive_risk_costs import HYPOTHETICAL_LABEL
from report.findings_first import render_page_one
from report.pages.economics.summary import render_modeled_total_section
from report.payload import build_report_payload
from risk.clinical_variants import _classify
from tests.unit.test_audit_regressions_round7 import _cv


def _abca3():
    return {**_cv("ABCA3"), "chrom": "16", "pos": 2319591}


def test_an_abca3_heterozygote_is_a_recessive_carrier():
    cvr = _classify([_abca3()], 1000, "female")
    (f,) = cvr["findings"]
    assert f["inheritance"] == "AR" and f["category"] == "carrier"


def test_the_disagreement_holds_for_every_ancestry_in_the_table():
    """A refreshed table that reaches the published range makes this record
    stale; it must then be revisited, not left asserting a gap."""
    row = ri._table()["ABCA3"]
    rarest = max(e["one_in"] for e in
                 ri.CONDITION_EVIDENCE["ABCA3"]["published_incidence"])
    for key in ["het_freq_all"] + [f"het_{a}" for a in ri.ANCESTRIES]:
        assert ri._implied_one_in(row[key]) > rarest, key


def test_every_published_estimate_carries_an_identifier_and_a_basis():
    for e in ri.CONDITION_EVIDENCE["ABCA3"]["published_incidence"]:
        assert re.search(r"PMID:\d+", e["source"]) and "doi:10." in e["source"]
        assert e["basis"] and e["status"]


def test_the_cost_of_the_condition_is_a_labeled_default_built_from_its_parts():
    r = ri.partner_testing("ABCA3")
    c = r["condition_evidence"]["cost_of_condition"]
    assert c["state"] == "labeled_default" and c["label"] == HYPOTHETICAL_LABEL
    assert c["price_year"] == 2026 and "a floor" in c["note"]     # the year its figure is in (it said 2024 before D-038 restated it)
    # 81% x the HCUP newborn respiratory-distress stay ($55,000, 2011) + 9% x
    # the CY2024 Medicare lung-transplant payment ($186,440.33): the shares are
    # 149 and 17 of the 185 children in Wambach 2014, to two places. Both are
    # restated to the engine's price year (2026, D-038); the 2024 payment by x1.05095.
    assert c["usd"] == pytest.approx(0.81 * inflate_usd(55_000.0, 2011, 2026)
                                     + 0.09 * usd(186_440.33, 2024), abs=0.01)
    assert c["usd"] == pytest.approx(83_589.70, abs=0.01)
    for p, (n, of) in zip(c["parts"], ((149, 185), (17, 185))):
        assert p["share"] == round(n / of, 2) and f"{n} of {of}" in p["share_basis"]
    assert c["usd"] == pytest.approx(sum(p["share"] * p["usd_target_year"]
                                         for p in c["parts"]), abs=0.01)
    for p in c["parts"]:
        assert p["source"] and "Wambach 2014" in p["share_basis"]
    assert any("PMID:24871971" in v for v in vars(ri).values() if isinstance(v, str))
    assert c["assumptions"] and any("not priced" in a for a in c["assumptions"])
    # the partner-testing row itself carries no value of its own
    assert r["partner_test_price"]["usd"] == 2448.56 and "81443" in r["partner_test_price"]["source"]   # coordinator, 2026-12-03
    assert r["cost_per_at_risk_couple_identified"] == r["partner_test_price"]["usd"] / r["p_at_risk_couple"]
    assert not any(k in r for k in ("nmb", "value", "qaly"))


def test_the_record_is_a_copy_a_caller_cannot_change():
    c = ri.partner_testing("ABCA3")["condition_evidence"]["cost_of_condition"]
    c["parts"][0]["share"] = 1.0
    c["assumptions"].append("x")
    again = ri.partner_testing("ABCA3")["condition_evidence"]["cost_of_condition"]
    assert again["parts"][0]["share"] == 0.81 and "x" not in again["assumptions"]
    json.dumps(again)


def test_other_genes_carry_no_condition_evidence():
    assert "condition_evidence" not in ri.partner_testing("CFTR")


@pytest.fixture(scope="module")
def run():
    cvr = _classify([_abca3(), _cv("BRCA2")], 1000, "female")
    person = {"sex": "female", "age": 45}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, clinical_variants_result=cvr,
                                           person=person)
        r = voi.analyze_value_of_information(econ, cvr, None, input_type="wgs",
                                             n_mc=40, seed=1, person=person)
        pers = he.analyze_personal_economics(econ, clinical_variants_result=cvr)
        p = build_report_payload(econ, r, pers, {},
                                 metadata={"is_synthetic": True,
                                           "input_label": "ABCA3"})
    return r, p


def test_the_evidence_reaches_the_payload_and_the_page(run):
    r, p = run
    mt = r["modeled_total"]
    (rec,) = [x for x in mt["reproductive_information"] if x["gene"] == "ABCA3"]
    assert rec["condition_evidence"]["published_incidence"]
    html = render_modeled_total_section(p)
    li = html[html.index("<strong>ABCA3</strong>"):]
    text = re.sub(r"<[^>]+>", "", li[:li.index("</li>")])
    cost = f"${ri.CONDITION_EVIDENCE['ABCA3']['cost_of_condition']['usd']:,.0f}"
    for shown in ("1 in 3,100", "1 in 18,000", "1 in 40,000", "7.9 million",
                  # RC7 D-A-312: the cost sits in the parity audit's illustration container, under its visible badge
                  f"HYPOTHETICAL: cost of the condition: about {cost} first-year hospital cost "
                  "per affected child (2026 USD), Hypothetical, based on assumptions",
                  "81% x a newborn stay", "9% x a lung transplant", "a floor",
                  "Assumptions:"):
        assert shown in text, shown


_MONEY_KEY = re.compile(r"nmb|value|cost|price|usd", re.I)


def _money_on_abca3_rows(obj, path="$"):
    """Every non-zero number under a money-like key in any dict that names
    ABCA3, across the whole analysis result or payload."""
    hits = []
    if ".reproductive_information" in path:
        # the partner-testing decision's own prices (the test, CMS CPT 81443, and its cost per at-risk couple found) and a prospective
        # child's priced risk sit outside every total; since 2026-12-03 (coordinator) every recessive gene's test is priced. The carrier's
        # own money is what this checks.
        return hits
    if isinstance(obj, dict):
        if any(isinstance(v, str) and "ABCA3" in v for v in obj.values()):
            hits += [f"{path}.{k}={v}" for k, v in obj.items()
                     if _MONEY_KEY.search(str(k)) and not isinstance(v, bool)
                     and isinstance(v, (int, float)) and v]
        for k, v in obj.items():
            hits += _money_on_abca3_rows(v, f"{path}.{k}")
    elif isinstance(obj, (list, tuple)):
        for i, v in enumerate(obj):
            hits += _money_on_abca3_rows(v, f"{path}[{i}]")
    return hits


def test_the_carrier_carries_no_money_of_its_own_anywhere_on_the_path(run):
    """The only money on the path is the labeled cost of a prospective
    child's condition; the carrier is given no value, and no total moves."""
    r, p = run
    (rec,) = [x for x in r["modeled_total"]["reproductive_information"] if x["gene"] == "ABCA3"]
    assert rec["condition_evidence"]["cost_of_condition"]["usd"] > 0      # shown, labeled
    assert not _money_on_abca3_rows(r)
    assert not _money_on_abca3_rows(dataclasses.asdict(p))
    for f in p.findings:
        if "ABCA3" in f"{f.gene} {f.display_name}":
            assert f.canonical_expected_nmb in (None, 0.0), f
            assert not f.legacy_curated_value, f
    html = render_page_one(p)
    assert "ABCA3" in html
    for text in re.findall(r">([^<]*ABCA3[^<]*)<", html):
        assert "$" not in text, text
    top = html.find("What rises to the top")
    assert top < 0 or "ABCA3" not in html[top:]
