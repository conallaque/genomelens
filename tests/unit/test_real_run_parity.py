# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Parity gaps found by running the pipeline on the synthetic chip fixture.

  - the findings-first sheets now state, on every page, that their figures
    are unresolved model outputs and what the qualified headline is; their
    verdict sentence carries that state
  - the econ sheet's declined-findings ledger printed a curated cost of
    acting beside the parametric row's own cost, and "$0" for rows with none
  - the market prices the report banner prints are carried on the payload
  - the cost of acting is a component of the row's canonical offset
  - the detail-sheet purity check catches a figure the payload does not hold
Synthetic inputs only.
"""
from __future__ import annotations

import re

import econ.health_economics as he
from report.pages.economics import personal_sheet as ps


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_every_findings_first_page_states_its_state():
    from report import findings_first as ff
    from tools.econ_reference_scenario import build
    p = build()["payload"]
    html = ff.render_findings_first(p)
    pages = html.count('<div class="foot">')
    assert pages > 0
    assert _text(html).count(ff._state_line(p)) == pages
    head = ff._qualified_headline(p)
    assert (("NOT AVAILABLE" in ff._state_line(p)) if head is None else
            (ff.fmt.money(head) + " (evidence-qualified") in ff._state_line(p))
    # Every row the scenario would pool is refused, so there is no pooled
    # result -- and the verdict says that rather than reading one off the
    # test cost.
    assert not p.reference_case.available
    assert ff._verdict(p).startswith("No pooled result:")


def _populated(p):
    from report.payload import ReferenceCase
    p.reference_case = ReferenceCase(available=True, incremental_cost=-100.0,
                                     incremental_qalys=0.01, nmb=1100.0,
                                     wtp=100_000.0)
    return p


def test_an_unqualified_pooled_result_carries_its_state_in_the_verdict():
    from report import findings_first as ff
    from tools.econ_reference_scenario import build
    p = _populated(build()["payload"])
    assert ff._verdict(p).startswith("Unresolved model output:")


def test_a_qualified_headline_changes_the_state_and_the_verdict():
    """The state line follows the qualified headline; the pooled verdict
    follows the pooled result's OWN state (2026-09-27): a qualified
    decision-model headline does not qualify the pooled model."""
    from econ.qualified_surface import POOLED_NMB_ID
    from report import findings_first as ff
    from tools.econ_reference_scenario import build
    p = _populated(build()["payload"])
    assert ff._verdict(p).startswith("Unresolved")
    p.qualified_economics = dict(p.qualified_economics,
                                 reconciliation={"headline_value": 800.0})
    assert "$800" in ff._state_line(p)
    assert ff._verdict(p).startswith("Unresolved")
    p.qualified_economics = dict(p.qualified_economics, results=[
        dict(r, qualification="evidence_qualified", value=1100.0)
        if r.get("benefit_id") == POOLED_NMB_ID and r.get("quantity") == "NMB"
        else r for r in p.qualified_economics["results"]])
    assert not ff._verdict(p).startswith(("Unresolved", "No pooled"))


def test_the_ledger_prints_one_cost_of_acting_and_never_zero():
    pe = he.analyze_personal_economics(he.analyze_health_economics(
        {"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}}, None))
    (row,) = [n for n in pe["not_monetized"] if n["gene"] == "CYP2C19"]
    assert row["valued_upstream"] is True
    t = _text(ps._render_not_monetized_html(pe["not_monetized"]))
    assert "shown with this pathway" in t and "Indicative cost" not in t
    zero = _text(ps._render_not_monetized_html([
        {"finding": "x", "decision": "y", "indicative_cost": 0, "reason": "z"}]))
    assert "$0" not in zero and "not established" in zero


def test_the_payload_carries_the_market_prices():
    from report.payload import build_report_payload
    p = build_report_payload({}, {"price": {"a_la_carte_total": 1600,
                                            "consolidated": 300.0}}, {}, {})
    assert p.testing_decision.market_price_a_la_carte == 1600
    assert p.testing_decision.market_price_consolidated == 300.0


def test_the_cost_of_acting_is_a_component_of_the_offset():
    from econ.qualified_surface import collect
    r = he.analyze_health_economics(
        {"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}}, None)
    (x,) = [x for x in collect(economics_result=r).results
            if x.quantity == "EXPECTED_COST_OFFSET"]
    cost = r["findings_with_economics"][0]["intervention_cost"]
    assert ("INTERVENTION_COST", float(cost)) in x.components


def test_the_purity_check_catches_a_figure_the_payload_lacks():
    from tools.econ_parity import STATE_STATEMENT, purity
    html = ('<div>Figure $250 and $12,345</div>'
            f'<div class="foot">{STATE_STATEMENT} x</div>')
    got = purity({"a": {"b": [250.4]}}, html)
    assert [f["value"] for f in got["not_in_payload"]] == [12345.0]
    assert got["pages"] == got["pages_stating_state"] == 1


def test_the_pooling_step_is_a_payload_value_not_a_subtraction():
    """The synthetic WGS run showed the bridge's condition-pooling step as a
    figure the payload did not hold: the sheet subtracted two of its values."""
    import re as _re

    from report import findings_first as ff
    from report.payload import build_report_payload
    voi = {"pooled_economics": {"available": True, 
        "risk_scale_composition": {"naive_cost_averted": 59632.0,
                                   "pooled_cost_averted": 28185.0},
        "adherence": {"efficacy_cost_averted": 45218.0,
                      "effectiveness_cost_averted": 28185.0,
                      "value_lost_to_non_adherence": 17033.0}}}
    p = build_report_payload({}, voi, {}, {})
    assert p.corrections.condition_pooling_removed == 14414.0
    html = "".join(fn(p) for fn in (ff.render_page_five, ff.render_page_six,
                                    ff.render_page_four))
    if "condition pooling" in html:
        assert "14,414" in _re.sub(r"<[^>]+>", " ", html)


def test_the_cascade_multiplier_carries_its_state():
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from report import renderers as R_
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        html = R_.build_html_report(
            tier1_results=[], apoe_genotype=None, ai_results={},
            exec_summary=None, dna_filepath="/synthetic/t.vcf.gz", no_ai=True,
            model="none", economics_result={},
            voi_result={"available": True, "cascade_value": {
                "n_cascade_findings": 1, "cascade_multiplier": 1.33,
                "plain": "cascade", "basis": "proband_nmb_scaled"}})
    finally:
        set_active_mode(prev)
    t = _text(html)
    i = t.find("cascade")
    assert i >= 0 and "DIFFERENT BENEFICIARY" in t[i:i + 80]
    assert "individual value)" not in t
