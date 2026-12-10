# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A finding left out of the totals still shows what its source printed and what the model calculates, each under its provenance label (inventory HV-64, HV-41).

Two findings carried a computed value that no page printed:

  * HV-64, a NUDT15 carrier. The thiopurine decision is built, priced and then dropped because its trial (TOPIC) genotyped TPMT only; the exclusion printed its reason and nothing else.
    The page now shows what the trial printed for the gene it tested (`Published`, named as not a result for NUDT15) and, beside it, the net value the model's own arithmetic gives if
    that per-carrier effect held (`Calculated from published data`), per carrier who starts the drug. The project's 2026-09-28 ruling stands: the transfer is not established and
    no figure enters a total; this is what the reader sees next to that ruling.
  * HV-41, an Alport (COL4A5) finding with no observed age. The value depends on the boy's age at identification and no age was observed, so nothing was computed. One default age
    would be a guess that moves the figure several-fold, so the model's values at several ages are shown, labeled, and no single age is chosen.

The project's ruling of 2026-11-29 ("fix ALL hidden values that are calculated"; "visible but marked"). Nothing here moves a total, a headline or a decision row. Public genomes and
synthetic rows only.
"""
from __future__ import annotations

import html as _html
import json
import pathlib
import re

import pytest

from core import provenance_labels as pl
from econ import modeled_total as MT
from econ import params as _params
from econ import qualified_surface as QS
from econ import value_of_information as voi
from econ.health_economics import PGX_ECONOMICS
from econ.value_of_information import _evidence_haircut
from report import econ_anchor as ea
from report.components.provenance_label import shown_values_html
from risk import clinical_variants as clinvar

FIX = pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "production_inputs"
_LAB_KEYS = ("total_cholesterol", "hdl", "ldl", "triglycerides", "systolic_bp", "hba1c", "fasting_glucose", "ferritin", "transferrin_sat", "iron", "tibc", "apob", "lp_a", "alt", "fib4")
TOTALS = ("nmb", "evidence_supported_value", "research_value", "nmb_on_sourced_parameters_only", "nmb_resting_on_defaults", "value_net_of_test")


@pytest.fixture(autouse=True)
def _public_run():
    from core import input_provenance as ip
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK))      # every fixture is a declared public genome
    yield
    ip.record(ip.InputProvenance())


def _text(h: str) -> str:
    h = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", h, flags=re.S | re.I)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def _nudt15() -> dict:
    kw = json.loads((FIX / "HG007.mt_inputs.json").read_text())
    assert kw.pop("labs_supplied") is False
    kw["labs"] = {k: None for k in _LAB_KEYS}
    kw["wtp"] = _params.value("wtp_per_qaly")
    return MT.build(pgx_table=PGX_ECONOMICS, evidence_haircut=_evidence_haircut, **kw)


WTP = 1e5


def _alport(sex="male", age=None) -> dict:
    row = {"chrom": "X", "pos": 100, "ref": "C", "alt": "T", "gene": "COL4A5", "condition": "Alport syndrome", "sig": "Pathogenic", "significance": "Pathogenic", "stars": 2,
           "vc": "snv", "is_vus": 0, "zygosity": "hemizygous", "allele_fraction": None, "depth": None}
    r = clinvar._classify([row], 1, sex)
    r["available"] = True
    return MT.build(disease_rows=[], fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0, alt_wtp=None, sex=sex, age=age,
                    carrier_candidates=voi._xlinked_candidates(r), current_drugs=[])


def _payload(mt: dict) -> dict:
    q = QS.collect(voi_result={"modeled_total": mt})
    return {"modeled_total": mt, "qualified_economics": q.as_dict()}


# ── HV-64: a NUDT15 carrier ────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_nudt15_carrier_shows_what_the_trial_printed_for_tpmt_and_the_transferred_value(monkeypatch):
    seen = []
    orig = MT._drop_not_established_for_gene

    def spy(decisions, routed_out, excluded):
        seen.extend(d for d in decisions if str(d.get("decision")) == "thiopurine")
        return orig(decisions, routed_out, excluded)
    monkeypatch.setattr(MT, "_drop_not_established_for_gene", spy)
    mt = _nudt15()
    assert seen, "anti-vacuity: the thiopurine decision was built for this genome before it was dropped"
    rows = [e for e in mt["excluded"] if "NUDT15" in str(e.get("label")) and e.get("shown_values")]
    assert len(rows) == 2, "the decision's own row and the top-drug row the pharmacogenomic table raises for the same gene both carry the values"
    pub, calc = rows[0]["shown_values"]
    assert pub["label"] == pl.PUBLISHED and "PMID 26072396" in pub["basis"]
    assert "RR 0.11 (95% CI 0.01 to 0.85)" in pub["text"] and "2.6% vs 22.9%" in pub["text"] and "not a result for NUDT15" in pub["text"]
    assert calc["label"] == pl.CALCULATED_FROM_PUBLISHED and "research tier, in no total" in calc["basis"]
    v = float(seen[0]["value_if_exposed"])
    assert f"${abs(v):,.0f} per carrier who starts the drug" in calc["text"], "the figure is the decision's own value if exposed"
    assert "no expected value is calculated for you" in calc["text"]
    assert rows[0]["shown_values"] == rows[1]["shown_values"]


def test_the_reason_and_the_exclusion_are_unchanged_and_no_total_moves(monkeypatch):
    with_values = _nudt15()
    monkeypatch.setattr(MT, "_transferred_shown_values", lambda *a, **k: [])
    without = _nudt15()
    for k in TOTALS:
        assert with_values[k] == without[k], k
    assert [d["decision"] for d in with_values["decisions"]] == [d["decision"] for d in without["decisions"]]
    assert not [d for d in with_values["decisions"] if str(d["decision"]).startswith("thiopurine")], "the decision itself stays dropped"
    strip = lambda mt: [{k: v for k, v in e.items() if k != "shown_values"} for e in mt["excluded"]]    # noqa: E731
    assert strip(with_values) == strip(without), "only the values are new; every reason, label and method is as it was"
    assert any("genotyped TPMT only" in e["reason"] for e in with_values["excluded"] if "NUDT15" in str(e.get("label")))


def test_the_three_pages_that_list_an_excluded_finding_show_its_values_under_their_labels():
    from report.economic_opportunity import render_economic_opportunity
    from report.pages.economics import summary as S
    from report.renderers import render_economic_categories
    mt = _nudt15()
    pl_ = _payload(mt)
    pages = {"categories": render_economic_categories(pl_), "page 4": render_economic_opportunity(pl_, "HG007", public=True), "summary list": S._excluded_items({"projected_values": {}}, mt)}
    for name, html in pages.items():
        t = _text(html)
        i = t.index("In carriers of TPMT variants")
        assert pl.PUBLISHED in t[max(0, i - 400):i] and "RR 0.11 (95% CI 0.01 to 0.85)" in t[i:i + 300], name
        j = t.index("the model's net value would be about $")
        assert pl.CALCULATED_FROM_PUBLISHED in t[max(0, j - 900):j] and "in no total" in t[max(0, j - 400):j + 400], name
        assert "title=" not in "".join(re.findall(r"<[^>]*prov-label[^>]*>", html)) and "<details" not in html, name
    # a finding that shows values of its own is not also given a chip that says "no model yet" beside them
    items = [li for li in re.findall(r"<li>.*?</li>", pages["summary list"], flags=re.S) if "NUDT15" in li]
    assert len(items) == 2 and all("HYPOTHETICAL" not in li and "Calculated from published data" in li for li in items)


def test_a_finding_with_no_values_of_its_own_still_gets_the_projected_chip():
    from report.pages.economics import summary as S
    mt = _nudt15()
    stripped = {**mt, "excluded": [{k: v for k, v in e.items() if k != "shown_values"} for e in mt["excluded"]]}
    text = _text(S._excluded_items({"projected_values": {}}, stripped))
    assert "HYPOTHETICAL" in text and "Calculated from published data" not in text


# ── HV-41: an Alport finding with no observed age ──────────────────────────────────────────────────────────────────────────────────

def _cv():
    return next(c for c in MT.CARRIER_VALUES if c.key == "carrier_xl_alport_early_raas")


def test_an_alport_finding_with_no_age_shows_the_values_at_four_ages_and_chooses_none():
    out = _alport(age=None)
    assert not [d for d in out["decisions"] if d["decision"] == "carrier_xl_alport_early_raas"], "no decision row: no age was observed"
    ex = [e for e in out["excluded"] if e.get("code") == "EXCL_AGE_REQUIRED"]
    assert ex and ex[0]["shown_values"], "the exclusion carries the series"
    (v,) = ex[0]["shown_values"]
    assert v["label"] == pl.CALCULATED_FROM_PUBLISHED and "research tier, in no total" in v["basis"] and "KIDNEY FAILURE is not measured" in v["basis"]
    cv = _cv()
    rows = sorted(r for r in cv.rows if r[0] <= cv.max_age)
    stated = re.findall(r"at age (\d+), (-?)\$([\d,]+)", v["text"])
    assert len(stated) == 4 and stated[0][0] == "0", "the first age the model runs and three more across its range"
    ages = [int(a) for a, _s, _x in stated]
    assert ages == sorted(set(ages)) and max(ages) == max(int(r[0]) for r in rows)
    for (age, sign, amount) in stated:
        row = next(r for r in rows if r[0] == float(age))
        want = MT._carrier_value(cv, row, WTP)[0]
        assert float(amount.replace(",", "")) == pytest.approx(abs(round(want)), abs=1) and (sign == "-") == (want < 0), age
    assert "no single age is chosen" in v["text"]
    values = [float(a.replace(",", "")) for _, _, a in stated]
    assert values[0] > values[-1] > 0, "the model's value falls with age at identification: why one default age would mislead"


def test_an_observed_age_gets_the_decision_row_and_no_series_and_no_total_moves(monkeypatch):
    young = _alport(age=5)
    assert [d for d in young["decisions"] if d["decision"] == "carrier_xl_alport_early_raas"]
    assert not [e for e in young["excluded"] if e.get("code") == "EXCL_AGE_REQUIRED" or e.get("shown_values")]
    with_series = _alport(age=None)
    monkeypatch.setattr(MT, "_value_by_age_shown", lambda *a, **k: [])
    without = _alport(age=None)
    for k in TOTALS:
        assert with_series[k] == without[k], k
    strip = lambda mt: [{k: v for k, v in e.items() if k != "shown_values"} for e in mt["excluded"]]     # noqa: E731
    assert strip(with_series) == strip(without)


def test_the_alport_series_reaches_the_categories_page_and_page_4():
    from report.economic_opportunity import render_economic_opportunity
    from report.renderers import render_economic_categories
    mt = _alport(age=None)
    pl_ = _payload(mt)
    for name, html in (("categories", render_economic_categories(pl_)), ("page 4", render_economic_opportunity(pl_, "x", public=True))):
        t = _text(html)
        i = t.index("Net value per carrier identified, by age: at age 0, $")
        assert pl.CALCULATED_FROM_PUBLISHED in t[max(0, i - 700):i] and "no single age is chosen" in t[i:i + 400], name


# ── the helper ─────────────────────────────────────────────────────────────────────────────────────────────────────────────────────

def test_a_published_text_sits_in_an_input_span_and_a_calculation_in_the_illustration_container():
    out = shown_values_html([
        {"label": pl.PUBLISHED, "basis": "A trial, PMID 1", "text": "2.6% vs 22.9%, RR 0.11"},
        {"label": pl.CALCULATED_FROM_PUBLISHED, "basis": "the model", "text": "about $984 per carrier"}])
    assert f'<span{ea.INPUT}>2.6% vs 22.9%, RR 0.11</span>' in out
    assert out.count(ea.ILLUSTRATIVE) == 1 and out.index(pl.CALCULATED_FROM_PUBLISHED) < out.index("$984")
    assert "title=" not in out and "<details" not in out
    assert shown_values_html(None) == "" and shown_values_html([]) == ""


def test_the_marked_calculation_passes_the_parity_audit_and_a_planted_neighbor_does_not():
    from tools.audit import econ_parity as ep
    out = shown_values_html([{"label": pl.CALCULATED_FROM_PUBLISHED, "basis": "the model", "text": "about $984 per carrier"}])
    html = f"<p>{out}</p><p>A figure of $9,876 planted beside it.</p>"
    art = ep._Artifact("t.html", html, whole_scope=True)
    i, j = art.doc.text.index("$984"), art.doc.text.index("$9,876")
    assert art.is_illustrative(i, i + 4) and not art.is_illustrative(j, j + 6)


def test_a_text_that_is_not_a_label_is_refused():
    with pytest.raises(ValueError):
        shown_values_html([{"label": "Hypothetical", "basis": None, "text": "x"}])


def test_a_refusal_that_is_not_a_transfer_between_genes_gets_no_transferred_value():
    """The allopurinol model's refusal (an ancestry stratum not modeled) shares the registry with NUDT15 but is not a gene the trial missed: no
    "if that effect held for this gene" figure is written for it, and its chip stays as it was."""
    others = [k for k in MT.NOT_ESTABLISHED_FOR_GENE if k not in MT.PRINTED_FOR_TESTED_GENE]
    assert others, "anti-vacuity: the registry holds a refusal of another kind"
    for key, gene in others:
        assert MT._transferred_shown_values({"value_if_exposed": 6030.0}, key, gene) == [], (key, gene)
