# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Owner, 2026-10-21: beside every finding that cannot be computed soundly, say so, and show what GenomeLens computes on its
assumptions, labeled as not from published data; laid out as an assessment report lays it out."""
from __future__ import annotations

import re

import pytest

from econ import projected_value as pv


def _row(**kw):
    base = {"finding": "COMT Val158Met", "gene": "COMT", "category": "Neurochemistry", "outcome_value": 0,
            "curated_outcome_value": 15000, "curated_qaly_gain": 0.3, "prevalence": 0.25, "intervention_cost": 200,
            "not_valued_reason": "Valued at zero: a guideline: care does not change", "src": "curated"}
    base.update(kw)
    return base


MT = {"decisions": [{"decision": "naltrexone", "label": "OPRM1-guided naltrexone", "genes": ["OPRM1"], "nmb": 0.0,
                     "status": "MEASURED NULL"},
                    {"decision": "prs_t2d_prs", "label": "T2D PRS lifestyle", "genes": [], "nmb": 2101.0,
                     "status": "EXPECTED ONCE VALIDATED"}],
      "testing_strategy": [{"decision": "warfarin", "label": "Genotype-guided warfarin dosing", "genes": ["VKORC1"],
                            "nmb_per_patient_tested": 70.0}],
      "evidence_supported_value": 10.0, "research_value": 2101.0}


@pytest.mark.parametrize("row, state", [
    (_row(), pv.COMPUTED_ZERO),
    (_row(gene="OPRM1", finding="OPRM1 A118G", not_valued_reason="source mismatch"), pv.COMPUTED_ZERO),
    (_row(gene="", category="Polygenic Risk", finding="Elevated type-2-diabetes polygenic risk", not_valued_reason="policy"),
     pv.VALUED_BY_DECISION),
    (_row(not_valued_reason="duplicate of a finding already counted"), pv.COUNTED_ELSEWHERE),
    (_row(gene="CYP2D6", not_valued_reason="not assessable from this input: copy number not assessed"), pv.CALL_NOT_ESTABLISHED),
    (_row(gene="VKORC1", curated_outcome_value=None, not_valued_reason="shown only as a testing-strategy value"),
     pv.POPULATION_AVERAGE),
    (_row(gene="XYZ", not_valued_reason="no sourced chain"), pv.ASSUMPTION_BASED),
    (_row(gene="IRF6", curated_outcome_value=None, curated_qaly_gain=None, not_valued_reason="no disease model"), pv.NO_MODEL_YET),
    (_row(gene="CFTR", clinical_state="recessive_carrier", not_valued_reason="x"), pv.REPRODUCTIVE),
])
def test_every_finding_gets_one_structural_state(row, state):
    e = pv.entry_for(row, MT)
    assert e["state"] == state and e["state"] in pv.STATES
    if state in pv.POINTER_STATES:
        assert e["projected_value"] is None and e["pointer"]               # a second figure would be wrong, not uncertain
    if state == pv.COMPUTED_ZERO:
        assert e["sound_value"] == 0.0 and "published evidence" in e["sound_text"]
    if state in (pv.ASSUMPTION_BASED, pv.CALL_NOT_ESTABLISHED, pv.POPULATION_AVERAGE):
        assert e["projected_value"] is not None and e["assumptions"] and e["label"] == pv.PROJECTED_LABEL
    if state == pv.POPULATION_AVERAGE:
        assert e["projected_value"] == pytest.approx(70.0 * 0.015)


def test_the_projection_is_the_personal_sheets_own_arithmetic():
    from econ.health_economics import curated_projection, personal_terms
    r = _row(gene="XYZ")
    assert curated_projection(r)["net"] == personal_terms(r["category"], 15000 * 0.25, 0.3 * 0.25, 200)["net"]


def test_the_projected_total_counts_each_finding_once_and_never_a_measured_null():
    rows = [_row(), _row(gene="XYZ", finding="X finding", not_valued_reason="no sourced chain"),
            _row(gene="XYZ", finding="X finding", not_valued_reason="no sourced chain"),           # the same finding twice
            _row(gene="CYP2D6", finding="CYP2D6 IM", not_valued_reason="not assessable from this input")]
    out = pv.projected_values({"findings_with_economics": rows}, MT)
    assert out["n_entries"] == 3
    # summed: assumption-based and conditional projections only; a population average or an unestablished call is shown, not summed
    proj = [e for e in out["entries"] if e["state"] in (pv.ASSUMPTION_BASED, pv.CONDITIONAL) and e["projected_value"] is not None]
    assert any(e["state"] == pv.CALL_NOT_ESTABLISHED and e["projected_value"] is not None for e in out["entries"])   # shown ...
    t = out["total"]
    assert t["projected_findings"] == pytest.approx(sum(e["projected_value"] for e in proj))
    assert t["value"] == pytest.approx(10.0 + 2101.0 + t["projected_findings"]) and t["not_the_headline"]


def test_every_unmonetized_payload_finding_gets_an_entry():
    from tools.econ_reference_scenario import build
    p = build()["payload"]
    names = {(f.display_name or f.finding_id).strip().lower() for f in p.findings if not f.is_monetized}
    got = {e["finding"].strip().lower() for e in p.projected_values["entries"]}
    assert names <= got


def test_the_appraisal_tables_print_both_sides_the_grades_and_the_log():
    from report.economic_opportunity import render_hypothetical_value
    from tools.econ_reference_scenario import build
    p = build()["payload"]
    html = render_hypothetical_value(p, standalone=True)
    for h in ("Base case (published evidence)", "Scenario (GenomeLens assumptions)", "Table 3. Assumptions log",
              "Likely effect on the value"):
        assert h in html
    txt = re.sub(r"<[^>]+>", " ", html)
    for e in p.projected_values["entries"]:
        assert e["finding"] in txt
    ids = set(re.findall(r'<td class="pvt-id">(A\d+)</td>', html))
    used = set(re.findall(r"\bA\d+\b", " ".join(re.findall(r'<td class="pvt-id">([^<]*)</td>', html))))
    assert used <= ids                                                     # every cited assumption is in the log


def test_a_conditional_value_is_shown_conditional_and_weighted_by_its_sourced_chance():
    mt = {"decisions": [], "conditional": [{"decision": "cyp2c19_p2y12_deescalation", "label": "P2Y12 de-escalation",
                                            "genes": ["CYP2C19"], "context": "a stent is placed", "value_if_context": 1043.43}]}
    e = pv.entry_for(_row(gene="CYP2C19", finding="CYP2C19 IM", not_valued_reason="p_rx unsourced"), mt)
    assert e["state"] == pv.CONDITIONAL and e["conditional_value"] == 1043.43
    assert e["projected_value"] == pytest.approx(1043.43 * 0.02, abs=0.01)  # the sourced ten-year clopidogrel chance


def test_a_decision_without_a_number_does_not_hide_the_projection():
    mt = {"decisions": [{"decision": "x", "label": "X", "genes": ["XYZ"], "nmb": None, "status": "NOT CALCULATED"}]}
    e = pv.entry_for(_row(gene="XYZ", not_valued_reason="no sourced chain"), mt)
    assert e["state"] == pv.ASSUMPTION_BASED and e["projected_value"] is not None


def test_a_gene_less_wellness_finding_takes_its_measured_null_and_adds_nothing():
    from tools.econ_reference_scenario import build
    pvs = build()["payload"].projected_values
    vd = next(e for e in pvs["entries"] if "vitamin d" in e["finding"].lower())
    assert vd["state"] == pv.COMPUTED_ZERO and vd["sound_value"] == 0.0
    assert pvs["total"]["projected_findings"] == pytest.approx(
        sum(e["projected_value"] for e in pvs["entries"] if e["projected_value"] is not None and e["state"] != pv.COMPUTED_ZERO))


def test_every_unmonetized_item_on_page_4_and_in_the_excluded_list_carries_a_chip():
    from tools.econ_reference_scenario import artifacts, build
    sheet = artifacts(build())["economic_analysis.html"]
    i = sheet.index("What GenomeLens did not monetize")
    j = sheet.index('id="hypothetical-value"', i)
    lis = re.findall(r"<li[^>]*>(.*?)</li>", sheet[i:j], re.S)
    assert lis and all("HYPOTHETICAL: " in li for li in lis)


def test_an_incomplete_assessment_is_never_printed_as_a_zero_total():
    """Final audit M3: the engine's INCOMPLETE_ASSESSMENT state decides what a zero evidence total means."""
    from report.economic_opportunity import INCOMPLETE_NOTE, render_hypothetical_value
    from report.findings_first import render_findings_first
    from report.payload import EconomicsReportPayload
    p = EconomicsReportPayload()
    p.projected_values = {"entries": [], "assessment_state": "INCOMPLETE_ASSESSMENT",
                          "total": {"value": 0.0, "evidence_supported": 0.0, "research_rows": 0.0, "projected_findings": 0.0,
                                    "n_projected_findings": 0, "basis": "x", "not_the_headline": True}}
    for html in (render_hypothetical_value(p, standalone=True), render_findings_first(p)):
        import html as _html
        txt = _html.unescape(re.sub(r"<[^>]+>", " ", html))
        assert "Not established" in txt and "Incomplete assessment: not zero" in txt and INCOMPLETE_NOTE[:60] in txt
    p.projected_values["assessment_state"] = "NO_QUALIFYING_ACTIONABLE_FINDING"
    assert "Zero" in re.sub(r"<[^>]+>", " ", render_hypothetical_value(p, standalone=True))


# ── a held model beside its reason (project, 2026-10-31: "the results show both the estimated/calculated results and the not clinically
# supported message appear side by side") ──
HELD = {"decision": "carrier_ped_ped086", "label": "Congenital hyperinsulinism: variant identified in a child (a versus b)", "genes": ["ABCC8"],
        "held_reason": "the full-cost sign turns inside the ranges of three assumption-tier inputs; kept as research, not priced",
        "value_to_person": 2850.0, "nmb_full_cost": 2166.52, "payer_cost": 683.48, "valued_at": "a result at birth", "summed": False,
        "sources": ["econ/pediatric_models.py"], "inputs": []}
#: an unanchored ClinVar finding: no curated figure of its own (a curated projection keeps its own state and its place in the sum)
_ABCC8 = {"finding": "ABCC8 pathogenic (ClinVar)", "gene": "ABCC8", "category": "Monogenic", "outcome_value": 0, "src": "ClinVar",
          "not_valued_reason": "actionable finding with no economic anchor yet"}


def test_a_held_model_replaces_no_model_yet_and_is_never_summed():
    """A finding GenomeLens holds a model of shows the model's value beside the reason it is held, not "no model yet"."""
    assert pv.entry_for(_ABCC8, MT)["state"] == pv.NO_MODEL_YET
    e = pv.entry_for(_ABCC8, {**MT, "held_values": [HELD]})
    assert e["state"] == pv.HELD and e["projected_value"] == 2850.0 and e["sound_text"].startswith("Not clinically supported: ")
    on = pv.projected_values({"findings_with_economics": [_ABCC8]}, {**MT, "held_values": [HELD]})
    assert on["total"] == pv.projected_values({"findings_with_economics": [_ABCC8]}, MT)["total"]
    assert [x["state"] for x in on["entries"]] == [pv.HELD]                     # the finding's one row, not a second


def test_a_held_model_with_no_finding_row_gets_one_of_its_own():
    h = {**HELD, "decision": "carrier_ped_ped050", "label": "Hereditary fructose intolerance: variant identified in a child (a versus b)",
         "genes": ["ALDOB"], "value_to_person": 25369.91}
    on = pv.projected_values({"findings_with_economics": []}, {**MT, "held_values": [h]})
    (e,) = on["entries"]
    assert e["state"] == pv.HELD and e["finding"] == "Hereditary fructose intolerance (ALDOB)" and e["projected_value"] == 25369.91
    assert on["total"] == pv.projected_values({"findings_with_economics": []}, MT)["total"]


def test_the_appraisal_table_prints_a_held_model_beside_its_reason():
    from report.economic_opportunity import appraisal_parts, projected_chip
    out = pv.projected_values({"findings_with_economics": [_ABCC8]}, {**MT, "held_values": [HELD]})
    row = next(r for r in appraisal_parts([], None, out)["findings_rows"] if "ABCC8" in r)
    assert "Not clinically supported" in row and "$2,850" in row and "(not summed)" in row and "assumption-tier inputs" in row
    assert "never summed" in projected_chip(out["entries"][0])

