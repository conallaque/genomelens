# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The release review of the public package (2026-09-28): each report defect
the two independent reviewers confirmed, fixed at its source or at the write
boundary, with the regression that catches it coming back.
"""
from __future__ import annotations

import re

import pytest

from econ import modeled_total as MT
from econ import params as ep


def _public(on: bool):
    from core import input_provenance as ip
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK) if on else ip.InputProvenance())


@pytest.fixture(autouse=True)
def _personal_by_default():
    _public(False)
    yield
    _public(False)


def _build(fwe_rows, age=45, sex="male"):
    from test_modeled_total import PGX_TABLE
    from econ.value_of_information import _evidence_haircut
    return MT.build(disease_rows=[], fwe_rows=list(fwe_rows), pgx_table=PGX_TABLE,
                    evidence_haircut=_evidence_haircut, wtp=100_000.0,
                    test_cost=599.0, age=age, sex=sex)


def _pgx(gene, drug, phenotype, label=None):
    from test_modeled_total import _pgx_row
    return _pgx_row(gene, drug, label=label, phenotype=phenotype)


# ── C2: no curated action text beside a finding with no dollar figure ──────
def test_a_not_priced_finding_prints_no_curated_action():
    """'Decision: selenium 100-200 mcg/day ...', 'Enhanced screening +
    risk-reducing surgery' (a man) and 'Limit caffeine' were printed as the
    decision of rows the report does not price."""
    from report.pages.economics import personal_sheet as ps
    html = ps._render_not_monetized_html([{
        "finding": "Oxidative Stress Defense", "state": "HYPOTHETICAL_NO_MODEL",
        "decision": "selenium 100-200 mcg/day for GPx; CoQ10 100-200 mg/day",
        "indicative_cost": None, "reason": "Not priced."}])
    assert "Oxidative Stress Defense" in html
    assert "Decision:" not in html and "selenium" not in html


# ── C3: no uncalibrated composite about a public donor ─────────────────────
def test_the_longevity_composite_is_not_printed_about_a_public_donor():
    from econ import health_economics as he
    rows = lambda: [r for r in he._exercise_longevity_findings({"longevity_percentile": 20})
                    if "longevity composite" in str(r.get("finding"))]
    assert rows()                       # the project's personal report keeps it
    _public(True)
    assert not rows()


# ── I3: no development-log sentence in a report ─────────────────────────────
def test_no_development_log_sentence_reaches_a_page():
    import inspect
    from econ import health_economics as he
    src = inspect.getsource(he)
    assert "The second pricing that ran here" not in src
    assert "Not priced: no economic model covers this finding" in src


# ── P5 / P4: no personal-mode content on a public genome's pages ───────────
def test_a_public_report_names_no_blood_work_and_no_local_time():
    from econ import health_economics as he
    from report.pages.economics import personal_sheet as ps
    from core import build_stamp as bs
    econ = he.analyze_personal_economics()
    assert "where supplied" in ps.render_economic_analysis_html(econ)
    assert len(bs.build_stamp()["marker"].split()) == 3
    _public(True)
    assert "blood-work" not in ps.render_economic_analysis_html(econ)
    m = bs.build_stamp()["marker"]
    assert len(m.split()) == 2 and bs.commit_of(m) == bs.build_stamp()["commit"]


# ── I1: section F never prints a decision key ───────────────────────────────
def test_section_f_prints_no_decision_key():
    from report.renderers import render_economic_categories
    mt = _build([_pgx("OPRM1", "naltrexone", "A118G carrier",
                      label="OPRM1 A118G (naltrexone)")])
    reasons = (mt.get("assessment") or {}).get("reasons") or {}
    keys = [k for k in reasons.get("SUPPORTED_ZERO_OR_NEGATIVE") or ()
            if re.fullmatch(r"[a-z0-9_]+", str(k))]
    assert keys, "the fixture must exercise a decision key"
    html = render_economic_categories({"modeled_total": mt})
    assert "F. Valued at zero" in html
    for k in keys:
        assert f"<strong>{k}</strong>" not in html


# ── I2 / I4: reader wording at the write boundary ───────────────────────────
def test_every_page_is_written_in_reader_words():
    import pipeline
    raw = ("<html><body>Wilson Disease carrier -- recessive_carrier; "
           "HFE -- dominant_risk_het; actionable finding with no economic anchor "
           "yet: in the monetization discovery queue; valued at zero: the "
           "genotype does not change care (guideline, in the no-change table); "
           "CYP2C19 — top-drug actionable (amitriptyline); no causal pair is "
           "authored for this decision; excluded from the ledger</body></html>")
    out = pipeline._stamp_html(raw)
    for bad in (" -- ", "recessive_carrier", "discovery queue", "no-change table",
                "top-drug", "causal pair", "ledger"):
        assert bad not in out, bad
    assert "(recessive carrier)" in out and "(heterozygous, dominant risk)" in out
    # applied twice it changes nothing
    from report.reader_text import reader_text
    assert reader_text(reader_text(raw)) == reader_text(raw)


# ── C1: the placeholder frontier never reaches a report ────────────────────
def test_the_placeholder_frontier_is_never_printed():
    from econ.frontier import cost_effectiveness_frontier
    from report.findings_first import render_page_seven
    from test_findings_first import _fixture_like, _text
    fr = cost_effectiveness_frontier()
    assert fr["illustrative"] is True
    assert cost_effectiveness_frontier([{"name": "a", "cost": 0, "qaly": 1},
                                        {"name": "b", "cost": 1, "qaly": 2}])["illustrative"] is False
    p = _fixture_like()
    p.testing_decision.strategies = []
    txt = _text(render_page_seven(p))
    assert "Not shown" in txt and "20.120" not in txt and "/QALY" not in txt


# ── stroke: no source incidence below 45 is not a zero ──────────────────────
@pytest.mark.parametrize("age", [25, 35])
def test_no_source_band_below_45_is_not_calculated_not_zero(age):
    out = _build([_pgx("CYP2C19", "clopidogrel", "Intermediate Metabolizer")], age=age)
    (r,) = [d for d in out["decisions"] if d["decision"] == "clopidogrel_stroke"]
    assert r["nmb"] is None and r["status"] == MT.STATUS_NOT_CALCULATED
    assert "no incidence below age 45" in r["today_reason"]
    at45 = _build([_pgx("CYP2C19", "clopidogrel", "Intermediate Metabolizer")], age=45)
    (r45,) = [d for d in at45["decisions"] if d["decision"] == "clopidogrel_stroke"]
    assert r45["nmb"] and r45["nmb"] > 0


# ── tiers: a figure the engine changed is derived; a printed one published ──
def test_each_input_carries_its_true_provenance_tier(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    def tier_of(rows, name_start):
        return {i["tier"] for r in rows for i in r.get("inputs") or ()
                if str(i["name"]).startswith(name_start)}
    lynch = MT.build(disease_rows=[{"kind": "coi", "gene": "MSH2", "label": "MSH2 pathogenic",
                                    "coi_key": "Colorectal", "condition": "Colorectal",
                                    "econ_inert": False, "clinical_state": ""}],
                     fwe_rows=[], pgx_table={}, evidence_haircut=lambda *a, **k: 1.0,
                     wtp=100_000.0, test_cost=599.0, age=45, sex="male")
    ben = [r for r in lynch["alternatives"] if r["decision"] == "carrier_lynch_b45"]
    # Table 2's $3,500 plus Table 1's $345 counseling: derived, not printed
    assert tier_of(ben, "incremental cost per carrier identified") == {MT.TIER_DERIVED}
    ad = _build([_pgx("CYP2C19", "clopidogrel", "Intermediate Metabolizer")])
    gh = [r for r in ad["decisions"] if r["decision"] == "antidepressant_long_horizon"]
    assert tier_of(gh, "QALYs gained per guided patient (Canadian model)") == {MT.TIER_PUBLISHED}


# ── amitriptyline: its own guideline decides its row ────────────────────────
def test_an_intermediate_metabolizers_amitriptyline_row_is_a_cpic_zero():
    lab = "CYP2C19 — top-drug actionable (amitriptyline)"
    im = _build([_pgx("CYP2C19", "clopidogrel", "Intermediate Metabolizer (IM)"),
                 _pgx("CYP2C19", "amitriptyline", "Intermediate Metabolizer (IM)", label=lab)])
    (e,) = [x for x in im["excluded"] if x["label"] == lab]
    assert e["method"] == "ZERO_DECISION_DELTA" and "PMID 27997040" in e["reason"]
    from econ import per_finding_reconcile as PF
    v = PF.verdict_for({"finding": lab, "gene": "CYP2C19", "drug": "amitriptyline"}, im)
    assert "valued at zero" in v and "antidepressant" not in v.lower()
    pm = _build([_pgx("CYP2C19", "clopidogrel", "Poor Metabolizer (PM)"),
                 _pgx("CYP2C19", "amitriptyline", "Poor Metabolizer (PM)", label=lab)])
    (e,) = [x for x in pm["excluded"] if x["label"] == lab]
    assert e["method"] != "ZERO_DECISION_DELTA"      # a poor metabolizer is actionable


# ── Bennette siblings: lower penetrance lowers a negative value further ────
def test_a_negative_values_context_does_not_say_its_sign_may_reverse():
    by = {c.key: c for c in MT.CARRIER_VALUES}
    for k in ("carrier_arvc_b45", "carrier_lqt_b45"):
        assert "sign may reverse" not in by[k].conditional_context
        assert "lowers this negative value further" in by[k].conditional_context
    assert "sign may reverse" in by["carrier_hcm_b45"].conditional_context


# ── banded inputs show the band that applies at the assumed age 45 ─────────
def test_a_banded_input_shows_the_band_used_at_45():
    ins = {i.name: i.value for i in MT._LIFETIME["clopidogrel"][1]}
    assert ins["first heart attack per 100,000 a year, 25-54 / 55-74 / 75+"] == 56.9
    assert ins["P(stent | first heart attack) by age, 2018"] == 0.837


def test_the_findings_first_limitation_states_the_price_year():
    from report import findings_first as ff
    assert not any("not inflation-normalized" in x for x in ff._LIMITATIONS)
    assert any(f"restated to {ep.price_year()} US dollars" in x for x in ff._LIMITATIONS)   # the engine's price year, 2026 (was 2019)


def test_the_lynch_population_and_comparator_read_as_the_sources_say():
    from econ.modeled_identity import MODEL_CONTEXT
    assert "relatives were identified" not in str(MODEL_CONTEXT["carrier_lynch_b45"])
    assert "unrelated indication" in str(MODEL_CONTEXT["carrier_lynch_b45"])
    assert "relatives were identified" not in str(MODEL_CONTEXT["carrier_hboc_b45"])
    assert "family history-based testing alone" in str(MODEL_CONTEXT["carrier_lynch"])
