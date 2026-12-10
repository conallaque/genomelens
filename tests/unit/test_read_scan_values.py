# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What GenomeLens calculates for each read-scan finding, beside the reason no published anchor supports it (decision D-041, 2026-11-08).

Owner, 2026-11-08: "i want the calculated results to show up". Guarded here: every finding gets an entry in the projected-value vocabulary; a valued
decision's figure is the engine's own arithmetic on sourced inputs (no generic default); the clone of clonal hematopoiesis is valued by the CAD statin
decision and never twice; untreatable conditions are a sound zero to the person with the child's value apart; and nothing reaches the evidence-supported total.
The findings below are SYNTHETIC (no person's genome): the public genomes the scans were validated on carry none.
"""
from __future__ import annotations

import pytest

from econ.pathways import read_scan_value as rsv
from econ.totals import projected_value as pv
from econ.totals.modeled_total import CAD_IN_BAND, restated_dcost
from report.pages.read_scans import VALUE_HEADING, render_read_scans_section

CHIP = {"available": True, "findings": [{"gene": "DNMT3A", "change": "R882H", "consequence": "missense", "alt_reads": 8, "depth": 34, "vaf": 0.24}],
        "framing": "", "statement": "", "caveats": []}
IN_BAND = {"age": 55, "sex": "male", "current_drugs": [],
           "labs": {"total_cholesterol": 210, "hdl": 45, "systolic_bp": 135, "race": "white", "smoker": False, "bp_treated": False, "hba1c": 5.4}}


def _rf(chip=None, mito=None, repeats=None) -> dict:
    return {"available": True, "repeats": repeats or {"available": False, "reason": "x", "rows": []},
            "mito": mito or {"available": False, "reason": "x"}, "chip": chip or {"available": False, "reason": "x"}}


def _by(entries, words):
    return next(e for e in entries if words in e["finding"])


def test_no_alignment_no_entries():
    assert rsv.value_read_findings(None)["entries"] == [] and rsv.value_read_findings({"available": False})["entries"] == []


def test_a_clone_is_valued_by_the_cad_statin_decisions_own_figure_in_the_measured_band():
    es = rsv.value_read_findings(_rf(chip=CHIP), {"decisions": []}, IN_BAND)["entries"]
    cv = _by(es, "coronary")
    from econ.parameters.params import value
    assert cv["state"] == pv.ASSUMPTION_BASED
    assert cv["projected_value"] == round(CAD_IN_BAND.dqaly * value("wtp_per_qaly") - restated_dcost(CAD_IN_BAND), 2) > 0      # the 2019-dollar saving restated once (E-102)
    assert any("risk enhancer" in a for a in cv["assumptions"]) and "PMID 28636844" in cv["source"]
    heme = _by(es, "blood cancer")
    assert heme["state"] == pv.COMPUTED_ZERO and heme["sound_value"] == 0.0 and heme["projected_value"] is None


def test_the_clone_never_values_the_statin_decision_twice():
    es = rsv.value_read_findings(_rf(chip=CHIP), {"decisions": [{"decision": "prs_cad_statin", "nmb": 2286.41}]}, IN_BAND)["entries"]
    cv = _by(es, "coronary")
    assert cv["state"] == pv.COUNTED_ELSEWHERE and cv["projected_value"] is None


@pytest.mark.parametrize("person,state", [({"age": 30}, pv.COMPUTED_ZERO), ({"age": None}, pv.CONDITIONAL),
                                          ({**IN_BAND, "current_drugs": ["atorvastatin"]}, pv.COMPUTED_ZERO)])
def test_the_clone_follows_the_cad_gate(person, state):
    cv = _by(rsv.value_read_findings(_rf(chip=CHIP), {"decisions": []}, person)["entries"], "coronary")
    assert cv["state"] == state
    if state == pv.CONDITIONAL:             # the value if the band holds, never an expected value without a sourced chance
        assert cv["conditional_value"] > 0 and cv["projected_value"] is None


def test_entries_join_the_projected_values_and_never_the_evidence_supported_total():
    es = rsv.value_read_findings(_rf(chip=CHIP), {"decisions": []}, IN_BAND)["entries"]
    mt = {"evidence_supported_value": 1000.0, "research_value": 50.0}
    without = pv.projected_values({"findings_with_economics": []}, mt)
    withr = pv.projected_values({"findings_with_economics": []}, mt, extra_entries=es)
    cv = _by(es, "coronary")["projected_value"]
    assert withr["total"]["evidence_supported"] == without["total"]["evidence_supported"] == 1000.0
    assert withr["total"]["value"] == round(without["total"]["value"] + cv, 2)          # an assumption-based row is summed once, as every other
    assert {e["finding"] for e in es} <= {e["finding"] for e in withr["entries"]}


def test_an_entry_with_an_unknown_state_is_refused():
    with pytest.raises(ValueError, match="not one of STATES"):
        pv.projected_values({"findings_with_economics": []}, {}, extra_entries=[{"finding": "x", "state": "made_up"}])


def test_a_decision_missing_an_input_raises_rather_than_borrowing_a_default():
    with pytest.raises(ValueError, match="no sourced qaly"):
        rsv.nmb_terms({"key": "x", "label": "x", "inputs": {"p_event": {"value": 0.1}, "rrr": {"value": 1.0}, "cost": {"value": 1, "price_year": 2024},
                                                             "intervention": {"value": 0}}})


def test_the_engines_arithmetic_on_sourced_inputs():
    from econ.parameters.currency import usd
    from econ.parameters.params import value
    from econ.voi.value_of_information import MARGINAL_COST_FRACTION
    dec = {"key": "t", "label": "t", "inputs": {"p_event": {"value": 0.5}, "rrr": {"value": 0.4}, "qaly": {"value": 2.0},
                                                "cost": {"value": 10000, "price_year": 2020}, "intervention": {"value": 100, "price_year": 2024}}}
    t = rsv.nmb_terms(dec)
    want = 0.5 * 0.4 * (2.0 * value("wtp_per_qaly") + usd(10000, 2020) * MARGINAL_COST_FRACTION) - usd(100, 2024)
    assert t["net"] == pytest.approx(want, abs=0.02)


def test_the_page_shows_each_value_beside_its_reason_and_nothing_without_values():
    es = rsv.value_read_findings(_rf(chip=CHIP), {"decisions": []}, IN_BAND)
    html = render_read_scans_section(_rf(chip=CHIP), es)
    from econ.parameters.params import value
    shown = round(CAD_IN_BAND.dqaly * value("wtp_per_qaly") - restated_dcost(CAD_IN_BAND), 2)         # 2,338.92; it read 2,286.41 before E-102 restated the saving
    assert VALUE_HEADING in html and f"${shown:,.2f}" in html and "Base case (published evidence)" in html
    assert "zero" in html and "$0" not in html                         # a zero is written in words
    assert VALUE_HEADING not in render_read_scans_section(_rf(chip=CHIP))


# ── repeat expansions and mitochondrial DNA (synthetic rows) ──────────────────────────────────────────────────────────────────────
def _row(g, cat, flag="attention", inh="AD", alleles=(17, 45), text=""):
    return {"gene": g, "category": cat, "flag": flag, "inheritance": inh, "alleles": list(alleles), "diseases": [f"{g} condition"], "text": text}


REPEATS = [_row("HTT", "pathogenic"), _row("DMPK", "pathogenic", alleles=(5, 300)), _row("FMR1", "premutation", inh="XL", alleles=(30, 72)),
           _row("FXN", "pathogenic", inh="AR", alleles=(600, 800), text="Both alleles expanded is consistent with the condition."),
           _row("ATXN3", "pathogenic", flag="low_confidence"), _row("HTT", "intermediate"), _row("GLS", "pathogenic", inh="AR"),
           _row("ATXN2", "normal", flag="low_confidence"), _row("C9orf72", "pathogenic"), _row("AR", "pathogenic", inh="XL")]
MITO = {"available": True, "aminoglycoside": {"carrier": True, "variants": [{"variant": "m.1555A>G", "level": 0.99}]},
        "findings": [{"variant": "m.1555A>G", "gene": "MT-RNR1", "disease": "deafness"}, {"variant": "m.11778G>A", "gene": "MT-ND4", "disease": "LHON"},
                     {"variant": "m.3243A>G", "gene": "MT-TL1", "disease": "MELAS"}, {"variant": "m.9999A>G", "gene": "MT-ND5", "disease": "x"}],
        "caveats": []}
ADULT = {"age": 30, "sex": "female", "labs": {"smoker": True}}


def _all(person=ADULT, mt=None):
    rf = _rf(chip=CHIP, mito=MITO, repeats={"available": True, "sex": "female", "rows": REPEATS, "notes": []})
    return rsv.value_read_findings(rf, mt or {"decisions": []}, person)["entries"]


def test_every_flagged_finding_has_at_least_one_entry_and_a_thin_normal_call_has_none():
    es = _all()
    names = " | ".join(e["finding"] for e in es)
    for r in REPEATS:
        if r["category"] != "normal":
            assert f"{r['gene']} repeat ({r['category'].replace('_', ' ')})" in names, r
    assert "ATXN2" not in names                                     # a low-confidence call of a normal-range size is not a finding
    for f in MITO["findings"]:
        assert f["variant"] in names, f
    assert all(e["state"] in pv.STATES for e in es)


def test_untreatable_conditions_are_a_sound_zero_with_the_childs_value_apart():
    es = _all()
    me, child = _by(es, "HTT repeat (pathogenic): HTT condition: to you"), _by(es, "HTT repeat (pathogenic): HTT condition: a prospective child")
    assert me["state"] == pv.COMPUTED_ZERO and me["sound_value"] == 0.0 and "PMID 20301482" in me["source"]
    assert child["state"] == pv.REPRODUCTIVE and child["projected_value"] > 0
    assert any("prospective child" in a for a in child["assumptions"])


def test_the_ataxias_borrow_huntington_disease_and_say_so():
    sca = _by(_all(), "ATXN3 repeat (pathogenic): ATXN3 condition: a prospective child")
    assert any("transferred from Huntington disease" in a for a in sca["assumptions"])
    assert any("genotype call is right" in a for a in sca["assumptions"])          # a low-confidence call says so


def test_dm1_is_valued_for_the_person_and_fmr1_by_repeat_size():
    es = _all()
    assert _by(es, "DMPK repeat (pathogenic): DMPK condition: to you")["state"] == pv.ASSUMPTION_BASED
    small = rsv.value_read_findings(_rf(repeats={"available": True, "sex": "female", "rows": [_row("FMR1", "premutation", inh="XL", alleles=(30, 56))]}),
                                    {}, ADULT)["entries"]
    big = _by(es, "FMR1 repeat (premutation): FMR1 condition: a prospective child")
    lo = _by(small, "a prospective child")["projected_value"]
    assert big["projected_value"] > 0 > lo        # at 56 repeats the chance is so small that the testing costs more than the risk it averts


def test_friedreich_treatment_counts_as_zero_with_its_figure_beside_it():
    """Owner, 2026-11-08: "Count it as zero". Not treating is the cost-effective choice at today's price, so the finding is a computed zero; the
    treatment's own figure stays on the row and is never summed."""
    fa = _by(_all(), "FXN repeat (pathogenic)")
    assert fa["state"] == pv.COMPUTED_ZERO and fa["sound_value"] == 0.0 and fa["projected_value"] is None
    treat = fa["projected_terms"]["inputs"]["net monetary benefit of treating at today's price (USD)"]
    assert treat < -2_000_000 and f"{treat:,.2f}" in fa["pointer"] and "draft" in fa["pointer"]
    total = pv.projected_values({"findings_with_economics": []}, {}, extra_entries=[fa])["total"]
    assert total["projected_findings"] == 0 and total["value"] == 0
    rep = {"available": True, "sex": "female", "rows": [REPEATS[3]], "notes": [], "n_loci": 1, "n_attention": 1, "n_confident_normal": 0}
    html = render_read_scans_section(_rf(repeats=rep), rsv.value_read_findings(_rf(repeats=rep), {}, ADULT))
    assert f"{treat:,.2f}" in html and "zero" in html


def test_a_value_at_an_assumed_age_is_shown_and_never_summed():
    es = _all({"age": None, "labs": {"smoker": True}})
    for e in es:
        if e.get("decision") in ("dm1_cardiac", "mtrnr1_aminoglycoside", "lhon_not_smoking"):
            assert e["projected_value"] is None and any("age not observed" in a for a in e["assumptions"]), e["finding"]
    assert _by(es, "DMPK repeat (pathogenic): DMPK condition: to you")["conditional_value"] > 0


def test_mtrnr1_is_conditional_on_a_prescription_and_never_counted_twice():
    es = _all()
    m = _by(es, "MT-RNR1 m.1555A>G")
    assert m["state"] == pv.CONDITIONAL and m["conditional_value"] > m["projected_value"] > 0
    assert _by(es, "m.1555A>G (MT-RNR1)")["state"] == pv.COUNTED_ELSEWHERE
    assert _by(es, "m.3243A>G")["state"] == pv.COMPUTED_ZERO and _by(es, "m.9999A>G")["state"] == pv.NO_MODEL_YET


def test_lhon_follows_smoking_and_counts_only_the_risk_left_after_fifty():
    young = _by(_all(), "m.11778G>A")
    assert young["state"] == pv.ASSUMPTION_BASED and young["projected_value"] > 0
    old = _by(_all({"age": 60, "sex": "female", "labs": {"smoker": True}}), "m.11778G>A")
    assert 0 < old["projected_value"] < young["projected_value"] and any("begins after 50" in a for a in old["assumptions"])
    assert _by(_all({"age": 30, "labs": {"smoker": False}}), "m.11778G>A")["state"] == pv.COMPUTED_ZERO
    assert _by(_all({"age": 30, "labs": {}}), "m.11778G>A")["state"] == pv.CONDITIONAL


def test_every_assumption_states_its_likely_effect():
    es = _all() + _all({"age": None}) + rsv.value_read_findings(_rf(chip=CHIP), {"decisions": []}, {"age": None})["entries"]
    for e in es:
        for a in e.get("assumptions") or ():
            assert pv.assumption_effect(a) != "Not stated", a


def test_no_quotation_is_shipped_in_the_values_data():
    """GeneReviews permits noncommercial reuse only (decision D-040): the shipped file carries figures in this program's words; quotes live in docs."""
    import json
    raw = rsv.DATA.read_text(encoding="utf-8")
    assert '"quote"' not in raw and "doing so before age 50 years" not in raw
    assert json.loads(raw)["_meta"]["quotes"]
