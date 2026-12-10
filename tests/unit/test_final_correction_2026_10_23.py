# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The final correction round (2026-10-23), beyond the Lynch comparison: what an independent review of every registered decision value found and
what was corrected. Each test names the defect it pins. Synthetic inputs and public fixtures only."""
from __future__ import annotations

import gzip
import html
import json
import re
from pathlib import Path

import pytest

from econ import modeled_total as MT
from report import economic_views as V

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"


def _text(h: str) -> str:
    h = re.sub(r"<style.*?</style>", " ", h, flags=re.S)
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", h))).strip()


def _build(rows, sex, age, **kw):
    return MT.build(disease_rows=list(rows), fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=100_000.0, test_cost=599.0,
                    alt_wtp=None, sex=sex, age=age, **kw)


# ── HFE: a re-run of a published model is not a printed result ──────────────────────────────────────────────────────────────────
def _hfe_row():
    return {"kind": "coi", "gene": "HFE", "label": "HFE C282Y homozygous", "condition": "Hereditary Hemochromatosis (HH, type 1)",
            "clinical_state": "recessive_affected", "coi_key": "Pathogenic", "econ_inert": True,
            "econ_status": "econ_needs_state_specific_pathway"}


def test_the_hfe_adult_value_is_this_engines_run_of_a_published_model_and_says_so():
    # A19 (2026-11-24; review B3): two models of the one decision, the calibrated row that leads (`carrier_hh_male`) and de Graaff's published
    # parameters beside it (`carrier_hh_male_degraaff`). Each is this engine's run of a published model at every age.
    for key in ("carrier_hh_male", "carrier_hh_male_degraaff"):
        cv = next(c for c in MT.CARRIER_VALUES if c.key == key)
        assert cv.engine_built and MT.model_basis(cv) == MT.BASIS_HYPOTHETICAL      # the source prints no per-homozygote value at any age
    for age, cls in ((30, "RECOMPUTED"), (45, "RECOMPUTED")):
        (d,) = [x for x in _build([_hfe_row()], "male", age)["decisions"] if x["decision"] == "carrier_hh_male"]
        assert d["model_basis"] == "HYPOTHETICAL" and d["age_basis"]["class"] == cls
        # R4 M1 (2026-10-24): the row is the engine's run at every age, the source's own age included; no age is "reported" by the source
        assert "reported for age" not in d["age_basis"]["note"]
        # the row on the source's own parameters is the one that carries the source's age (30): the source prints no per-carrier result
        # at any age, and at a later age its own result is for another age
        out, _excluded, _routed, _ = MT.carrier_rows([_hfe_row()], wtp=100_000.0, sex="male", age=age)
        (p,) = [x for x in out if x["decision"] == "carrier_hh_male_degraaff"]
        assert p["model_basis"] == "HYPOTHETICAL" and p["age_basis"]["class"] == cls and "reported for age" not in p["age_basis"]["note"]
        if age == 30:
            assert "the source prints no per-carrier result at any age" in p["age_basis"]["note"]
        # a screening program's result restated per homozygote identified: not "screening before testing", which says the value
        # includes the decision to buy the test, and not summed with US post-sequencing rows (the additivity guard keeps its stage rule)
        assert "screening program" in d["model_context"]["stage"] and "before testing" not in d["model_context"]["stage"]
    assert "the source's own result is for another age" in p["age_basis"]["note"] and "reported for age" not in p["age_basis"]["note"]


def test_the_hfe_value_between_two_rows_is_interpolated_between_this_engines_runs_not_the_sources_values():
    (d,) = [x for x in _build([_hfe_row()], "male", 47)["decisions"] if x["decision"] == "carrier_hh_male"]
    assert d["age_basis"]["class"] == "INTERPOLATED"
    assert "this engine's runs of the source's model" in d["age_basis"]["note"] and "the source's values at" not in d["age_basis"]["note"]
    cost = next(i for i in d["inputs"] if i["name"].startswith("cost term per carrier"))
    assert cost["tier"] == "derived"          # a zero the engine sets by its own rule is not a printed figure


def test_the_hfe_comparator_that_diagnoses_no_one_after_30_is_stated():
    (d,) = [x for x in _build([_hfe_row()], "male", 45)["decisions"] if x["decision"] == "carrier_hh_male"]
    names = {i["name"]: i for i in d["inputs"]}
    c = next(i for n, i in names.items() if n.startswith("comparator:"))
    assert c["tier"] == "assumption" and "12.1%" in c["ref"] and "56.4% by 80" in c["ref"] and "PMID 38479735" in c["ref"]
    assert d["status"] not in MT.EVIDENCE_SUPPORTED


# ── FH: a decision already taken is not priced ───────────────────────────────────────────────────────────────────────────────────
_LDLR = {"kind": "coi", "gene": "LDLR", "label": "LDLR pathogenic", "coi_key": "CAD", "condition": "CAD", "econ_inert": False,
         "clinical_state": ""}


def _fh(**kw):
    out = _build([_LDLR], "female", 30, **kw)
    return ([d for d in out["decisions"] if d["decision"] == "carrier_fh"],
            [e for e in out["excluded"] if "LDLR" in str(e.get("genes"))])


def test_a_familial_hypercholesterolemia_value_is_not_priced_for_a_person_already_on_a_statin():
    base, _ = _fh()
    assert len(base) == 1 and base[0]["nmb"] > 0
    got, ex = _fh(current_drugs=["atorvastatin"])
    assert not got and ex and ex[0]["code"] == "EXCL_ALREADY_TREATED" and "The finding stands" in ex[0]["reason"]


def test_a_familial_hypercholesterolemia_value_is_not_priced_when_the_measured_ldl_decides_treatment():
    got, ex = _fh(labs={"ldl": 250})
    assert not got and ex[0]["code"] == "EXCL_DECIDED_BY_LAB" and "190" in ex[0]["reason"] and "whatever the genotype" in ex[0]["reason"]
    got, _ = _fh(labs={"ldl": 120})
    assert len(got) == 1                      # a measured value below the threshold changes nothing
    got, _ = _fh(labs={"hba1c": 5.2})
    assert len(got) == 1                      # no LDL stated: missing is not a refusal


# ── polygenic values: never "valued for age 85" ──────────────────────────────────────────────────────────────────────────────────
_AF = {"kind": "prs", "category": "polygenic", "finding": "Atrial fibrillation polygenic risk", "condition": "atrial fibrillation",
       "prs_percentile": 97.0}


@pytest.mark.parametrize("age,priced", [(25, False), (30, True), (45, True), (60, True), (65, True), (66, False), (85, False)])
def test_a_polygenic_value_is_priced_only_within_ten_years_of_the_ages_its_evidence_addresses(age, priced):
    out, matched = MT.polygenic_rows([_AF], sex="male", age=age, cad_priced=False)
    assert bool(out) is priced and matched                     # the finding stays visible either way
    if priced:
        assert "reference value for age" in out[0]["note"] and f"stated age of {age:g}" in out[0]["note"]
        assert f"valued for age {age:g}" not in out[0]["note"]


def test_a_top_decile_score_outside_the_ages_its_value_addresses_leaves_an_exclusion_record():
    """R4 M2 (2026-10-24): an AF score at the 97th percentile at age 70 left no trace in the modeled total."""
    skipped: list = []
    out, matched = MT.polygenic_rows([_AF], sex="male", age=70, cad_priced=False, skipped=skipped)
    assert not out and matched and len(skipped) == 1
    assert skipped[0]["label"] == _AF["finding"] and "more than 10 years from both" in skipped[0]["reason"]
    skipped.clear()
    MT.polygenic_rows([_AF], sex="male", age=55, cad_priced=False, skipped=skipped)
    assert not skipped                                      # priced: nothing to record
    got = MT.build(disease_rows=[], fwe_rows=[_AF], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=100_000.0, test_cost=599.0,
                   alt_wtp=None, sex="male", age=70)
    assert any("more than 10 years from both" in str(e.get("reason")) for e in got["excluded"])
    assert not any(d["decision"].startswith("prs_") for d in got["decisions"])


def test_an_unobserved_age_still_gets_the_lower_of_the_two_reference_values():
    out, _ = MT.polygenic_rows([_AF], sex="male", age=None, cad_priced=False)
    assert out and "lower of ages 40 and 55" in out[0]["note"]


# ── the comparison label never stands without its comparator's assumption ────────────────────────────────────────────────────────
def test_the_lynch_comparator_is_stated_as_an_assumption_beside_the_primary_label():
    from test_release_pass3_2026_09_28 import _pages
    m, ff = _pages("hu4AE0F2")
    # Decision D-045 (2026-11-19): hu4AE0F2's MSH2 lead moved from the engine's model, whose comparator (no surveillance) is an
    # assumption, to Guzauskas 2022's age-30 row, whose comparator is the source's own. comparator_assumption: "An unidentified carrier
    # would receive average-risk screening ..." -> "", and page one names the source's comparator, with no assumed one beside it
    assert V.comparator_assumption(m, m["headline"]) == ""
    p1 = ff[:ff.find("Page 2")]
    assert "against family history-based testing alone" in p1 and "an assumed comparator" not in p1
    # the rule itself, on a lead that still rests on the assumed comparator: the engine's model stays primary for an MSH6 carrier
    # (no published model of identification exists for MSH6), so its comparator's assumption is printed beside the primary label
    from econ import qualified_surface as QS
    from report.economic_opportunity import opportunity_items, render_economic_opportunity
    mt = _build([{"kind": "coi", "gene": "MSH6", "label": "MSH6 pathogenic", "coi_key": "Colorectal", "condition": "Colorectal",
                  "econ_inert": False, "clinical_state": ""}], "male", 45)
    pl = {"modeled_total": mt, "qualified_economics": QS.collect(voi_result={"modeled_total": mt}).as_dict()}
    m6 = opportunity_items(pl)
    assert ((m6["headline"].get("row") or {}).get("context") or {}).get("decision") == "carrier_lynch_msh6_male"
    assert "unidentified carrier would receive average-risk screening" in V.comparator_assumption(m6, m6["headline"])
    t6 = _text(render_economic_opportunity(pl, "MSH6 synthetic", public=True))
    assert "Page 2" in t6
    assert "an assumed comparator: an unidentified carrier would receive average-risk screening" in t6[:t6.find("Page 2")]


def test_a_decision_with_no_comparator_assumption_prints_none():
    from test_release_pass3_2026_09_28 import _pages
    m, _ = _pages("NA12878")
    assert V.comparator_assumption(m, m["headline"]) == ""


# ── the cover names a pooled horizon only when a pooled model ran ────────────────────────────────────────────────────────────────
def test_the_cover_names_no_ten_year_pooled_horizon_when_no_pooled_model_ran():
    from report.findings_first import _frame, render_findings_first
    for name, horizon in (("HG003", "each decision model states its own"), ("hu4AE0F2", "lifetime for the carrier models"),
                          ("huC8266A", "lifetime for the carrier models; each other decision model states its own"),
                          ("huFE0257", "none: no pooled model ran")):
        p = _fixture_payload(name)
        assert not p.reference_case.available and _frame(p)["horizon"] == horizon, name
        t = _text(render_findings_first(p))
        assert "10 years (pooled model)" not in t and "pooled model); lifetime" not in t, name
    assert "none: no pooled model ran" in _text(render_findings_first(_fixture_payload("huFE0257")))


def test_a_sentence_never_promises_a_percentile_on_a_page_that_does_not_show_it():
    from report.findings_first import render_findings_first
    from report.public_export import payload_from_json
    with gzip.open(FX / "NA12878.json.gz") as f:
        p = payload_from_json(json.load(f))
    for public in (False, True):
        t = _text(render_findings_first(p, public=public))
        assert "is shown by category on page 2" not in t


# ── reader pages carry no engine vocabulary (final correction, brief section 3, defects 1, 5, 6 and 12) ──────────────────────
def _fixture_payload(name):
    from report.public_export import payload_from_json
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def test_the_reader_boundary_removes_a_module_path_from_visible_text_only():
    from report.reader_text import reader_text
    h = ('<p title="see (econ/a_b.py)">derived on labeled assumptions (econ/exposure_semantics.PROPOSED_TEN_YEAR_P_RX) and re-run at 3% '
         '(econ/hfe_degraaff2017.py); keep (PMID 123).</p><!-- (econ/x.py) -->')
    out = reader_text(h)
    assert "derived on labeled assumptions and re-run at 3%; keep (PMID 123)." in out
    assert 'title="see (econ/a_b.py)"' in out and "<!-- (econ/x.py) -->" in out        # a tag, an attribute and a comment are not text


@pytest.mark.parametrize("public", (False, True))
def test_a_findings_first_page_names_no_engine_module(public):
    from report.findings_first import render_findings_first
    from report.reader_text import reader_text
    t = _text(reader_text(render_findings_first(_fixture_payload("hu4AE0F2"), public=public)))
    assert not re.search(r"\b(?:econ|core|risk|report|tools)/[A-Za-z0-9_./]+", t), re.findall(r"\b(?:econ|core)/\S+", t)[:3]


@pytest.mark.parametrize("public", (False, True))
def test_the_category_section_is_pointed_to_by_name_not_by_a_page_that_the_layout_moves(public):
    from report.findings_first import render_findings_first
    t = _text(render_findings_first(_fixture_payload("hu4AE0F2"), public=public))
    assert "on page 2" not in t.replace("six-page report, page 2", "")
    assert "by category in the section 'Findings valued by their decision models'" in t or "by category, in the section 'Findings valued by their decision models'" in t


def test_page_one_does_not_say_every_finding_has_no_dollar_figure_when_a_decision_model_values_one():
    from types import SimpleNamespace
    from report.findings_first import render_page_one
    p = _fixture_payload("hu4AE0F2")
    p.findings = [SimpleNamespace(short_name=f"finding {i}", canonical_expected_nmb=None) for i in range(3)]
    t = _text(render_page_one(p))
    assert "reported without a dollar figure rather than" not in t
    assert "3 of the 3 findings shown carry no standardized estimate, and none is assigned one the model cannot support" in t
    assert "a finding with such a value has its figure there, not here" in t


def test_the_pooled_horizon_is_described_only_when_a_pooled_model_ran():
    from report import renderers as R
    none = _fixture_payload("hu4AE0F2")
    assert not none.reference_case.available
    assert R._pooled_horizon_note(none) == "no pooled disease model ran for this genome"
    ran = _fixture_payload("NA12878")
    if ran.reference_case.available:
        assert R._pooled_horizon_note(ran).startswith("the pooled disease model over ")
    assert "over ten years" not in R.economic_category_parts(none)["intro"]


def test_the_hypothetical_column_sum_is_described_without_a_total_and_without_the_word_nothing_from_zero_findings():
    from report import economic_opportunity as EO
    tail = "; figures marked 'not summed', reproductive values and payer values are excluded"
    # R4 H1 (2026-10-24): the sum has three terms and the description names every one, the evidence-supported term included
    assert EO._composition({"evidence_supported": 0, "research_rows": 41608, "projected_findings": 0, "n_projected_findings": 0}) == (
        "no evidence-supported value; $41,608 from decision models that are not evidence-qualified; no projected finding is summed (a placeholder on its own row is not added)" + tail)
    assert EO._composition({"evidence_supported": 40160, "research_rows": 0, "projected_findings": 0, "n_projected_findings": 0}).startswith(
        "$40,160 evidence-supported; no value from decision models that are not evidence-qualified; no projected finding is summed")
    s = EO._composition({"evidence_supported": 0, "research_rows": 0, "projected_findings": 9642, "n_projected_findings": 1})
    assert s.startswith("no evidence-supported value; no value from decision models that are not evidence-qualified; $9,642 from 1 projected finding(s)")
    assert "nothing from 0" not in EO._composition({"research_rows": 0, "projected_findings": 0, "n_projected_findings": 0})


def test_a_figure_that_is_not_a_term_of_the_sum_is_marked_and_a_computed_zero_prints_its_contradicted_figure_labeled():
    """R4 H1 and H2 (2026-10-24): 'Sum of this column' stood beside a population average and a placeholder that are not added to it; the
    projected chip printed the curated figure a computed zero contradicts, beside 'so none is projected'.

    PROJECT DECISION 2026-12-02 ("Show it, labeled") reverses the 2026-10-24 half of this: the contradicted figure now prints beside the zero, labeled
    "contradicted by a measured null; never summed", and is still no term of the sum (the total row and the not-summed marks are unchanged)."""
    from report import economic_opportunity as EO
    entries = [
        {"finding": "A", "gene": "G1", "state": "population_average", "projected_value": 120.0, "why": "pop", "assumptions": []},
        {"finding": "B", "gene": "G2", "state": "assumption_based", "projected_value": 3000.0, "why": "assumed", "assumptions": []},
        {"finding": "C", "gene": "G3", "state": "computed_zero", "projected_value": 3187.0, "sound_value": 0.0,
         "sound_text": "Computed: zero from the published evidence (no change in care)", "why": "none", "assumptions": []},
        {"finding": "D", "gene": "G4", "state": "valued_by_decision", "decision_value": 777.0, "pointer": "valued by a decision", "assumptions": []}]
    pv = {"entries": entries, "assessment_state": "", "total": {"value": 3000.0, "evidence_supported": 0, "research_rows": 0,
                                                                  "projected_findings": 3000.0, "n_projected_findings": 1}}
    rows = EO.appraisal_parts([], None, pv)["findings_rows"]
    by = {n: r for n in "ABCD" for r in rows if f"<strong>{n}</strong>" in r}
    assert "(not summed)" in by["A"] and "(not summed)" in by["D"] and "(not summed)" not in by["B"]
    assert "$3,187" in by["C"] and "Contradicted by a measured null; never summed" in by["C"] and "Not projected" not in by["C"]
    assert "(not summed)" not in by["C"].replace("Contradicted by a measured null; never summed", "")      # the row's own label carries it
    chip = EO.projected_chip(entries[2])
    assert "$3,187" in chip and "contradicted by a measured null; never summed" in chip
    assert "Sum of the rows not marked &#x27;not summed&#x27;" in rows[0] or "Sum of the rows not marked 'not summed'" in rows[0]


def test_a_pharmacogenomic_qualification_status_is_never_printed_as_its_constant():
    from report import renderers as R
    h = R._pgx_qualification_html({"findings_with_economics": [{"cea_review_status": s} for s in
                                   ("DEFENSIBLE_PRODUCTION_VALUE", "DEFENSIBLE_PROVENANCE_NOT_CANONICALLY_WIRED", "RESEARCH_GAP",
                                    "ACTUALLY_UNSUPPORTED", "SOME_NEW_STATUS")]})
    t = _text(h)
    assert not re.search(r"\b[A-Z]{3,}(?:_[A-Z]+)+\b", t), t
    assert "canonical" not in t and "some new status" in t


def test_a_row_with_no_projected_figure_cites_no_assumption_and_adds_none_to_the_log():
    from report import economic_opportunity as EO
    pv = {"assessment_state": "COMPLETE", "total": {"value": 0, "evidence_supported": 0, "research_rows": 0, "projected_findings": 0,
                                                     "n_projected_findings": 0},
          "entries": [{"finding": "DRD2 variant", "state": "computed_zero", "sound_value": 0.0, "projected_value": 3187.0,
                       "why": "Reported without a dollar figure. The genotype does not change care (a guideline)", "pointer": "",
                       "assumptions": ["contradicted by the published evidence: the guideline says the genotype does not change care",
                                       "the curated outcome value and QALY gain, which carry no derivation for this genotype"]}]}
    a = EO.appraisal_parts([], None, pv)
    row = next(r for r in a["findings_rows"] if "DRD2 variant" in r)
    assert "$3,187" in row and "Contradicted by a measured null; never summed" in row and "A1" not in row    # shown, labeled (project, 2026-12-02); cites no assumption
    assert "No base-case figure. The genotype does not change care" in row and "Reported without a dollar figure" not in row
    assert not any("contradicted" in r or "curated outcome value" in r for r in a["log_rows"]), a["log_rows"]


def test_a_decision_status_is_printed_in_the_reports_own_words_never_as_its_constant():
    from report import renderers as R
    assert R._plain_status("DERIVED — VERIFIED INPUTS") == "derived from sourced inputs"
    assert R._plain_status("EXPECTED / MODELED") == "modeled with stated assumptions"
    assert R._plain_status("MEASURED NULL") == "a measured null"
    assert R._plain_status("A NEW STATUS") == "a new status" and R._plain_status(None) == ""


# ── the "highest defensible scenario" admits only defensible alternatives (audit F5) ──────────────────────────────────────────
def test_a_scenario_the_engine_calls_biased_never_enters_the_defensible_uplift():
    mt = {"selection": [{"decision_key": "d", "considered": [
        {"role": MT.ROLE_SELECTED, "nmb": 100.0, "status": "EXPECTED / MODELED", "label": "primary"},
        {"role": MT.ROLE_SCENARIO, "value": 900.0, "status": "SCENARIO", "label": "biased", "reason": "x",
         "not_defensible": "five biases toward a larger effect"},
        {"role": MT.ROLE_ALT_MODEL, "nmb": 130.0, "status": "EXPECTED / MODELED", "label": "another model"}]}]}
    sh = MT.highest_defensible_scenario(mt)
    assert [c["label"] for c in sh["components"]] == ["another model"] and sh["uplift"] == 30.0
    mt["selection"][0]["considered"][1].pop("not_defensible")
    assert MT.highest_defensible_scenario(mt)["components"][0]["label"] == "biased"      # without the flag the larger value would lead


def test_the_lynch_and_alport_scenarios_say_why_they_are_not_defensible_alternatives():
    for key in ("carrier_lynch_mlh1_male", "carrier_xl_alport_early_raas"):
        cv = next(c for c in MT.CARRIER_VALUES if c.key == key)
        assert cv.scenario_rows and cv.scenario_not_defensible, key


# ── the second reading (three independent reviewers, 2026-10-23 evening) ─────────────────────────────────────────────────────────
def _nat2_pv():
    return {"assessment_state": "INCOMPLETE_ASSESSMENT", "total": {"value": 0, "evidence_supported": 0, "research_rows": 0, "projected_findings": 0,
                                                                    "n_projected_findings": 0},
            "entries": [{"finding": "NAT2 slow acetylator", "state": "call_not_established", "sound_value": None, "projected_value": 9642.0,
                         "why": "not assessable from this input: NAT2 is inferred here from three markers",
                         "source": "SOURCE-GENRE MISMATCH. Garcia-Closas et al. (2005) Lancet 366:649-59, PMID:16112301, is a case-control association "
                                   "study. It evaluates no intervention and reports no cost or QALY, so it cannot carry an outcome value or a QALY gain.",
                         "assumptions": ["projected only if the genotype call is right; this input cannot establish it"]}]}


def test_a_public_report_shows_no_figure_for_a_row_whose_genotype_call_is_not_established():
    from report import economic_opportunity as EO
    from report.public_export import PUBLIC
    tok = PUBLIC.set(True)
    try:
        row = next(r for r in EO.appraisal_parts([], None, _nat2_pv())["findings_rows"] if "NAT2" in r)
    finally:
        PUBLIC.reset(tok)
    assert "9,642" not in row and "Placeholder estimate" not in row and "Not estimable" in row
    assert "Conditional on a genotype call this input cannot establish; no figure is shown" in row
    # a source the engine flags as the wrong kind of evidence is not printed as the figure's source
    assert "Sources reviewed, none of which carries a figure" in row and "PMID:16112301" in row and ">Source:" not in row


def test_the_private_edition_still_shows_the_labeled_placeholder_for_the_same_row():
    from report import economic_opportunity as EO
    row = next(r for r in EO.appraisal_parts([], None, _nat2_pv())["findings_rows"] if "NAT2" in r)
    assert "$9,642" in row and "Placeholder estimate, conditional on an unconfirmed call" in row


def test_a_zero_is_not_said_to_be_a_measured_no_effect_when_it_rests_on_a_guideline_or_a_benign_variant():
    from econ.projected_value import INPUT_QUALITY
    assert INPUT_QUALITY["computed_zero"][1] == "The evidence supports no incremental benefit, so none is projected"


def test_the_tacrolimus_null_carries_its_intervals_and_the_cpic_rationale_and_the_report_prints_them():
    from report import renderers as R
    note = MT.DECISIONS["tacrolimus"].note
    assert "acute rejection RR 1.00, 95% CI 0.64 to 1.55" in note and "RR 1.40, 95% CI 1.14 to 1.72" in note
    assert "CPIC (strong) advises a 1.5 to 2 times starting dose for expressers" in note
    t = R._null_evidence({"context": {"decision": "tacrolimus"}}, {"decisions": [{"decision": "tacrolimus", "note": note}]})
    assert "37.4% vs 35.6%" in t and "0.64 to 1.55" in t and "CPIC (strong)" in t
    assert not t.startswith("randomized") and "exposure not sourced" not in t


def test_the_tacrolimus_population_is_the_trials_not_every_transplant_recipient():
    from econ import modeled_identity as MI
    assert MI.MODEL_CONTEXT["tacrolimus"]["population"].startswith("kidney transplant recipients")


def test_the_secondary_lynch_comparison_says_the_sources_discounting_is_unresolved():
    c = MT.lynch_published_strategy_comparison("MSH2")
    for short in (False, True):
        t = V.secondary_comparison_text(c, short=short)
        assert "discounting" in t and "as printed" in t, t
    from econ import lynch_surveillance as LS
    qs = [r[3] for r in LS.KASTRINOS_TABLE2]
    cap = sum(1.03 ** -t for t in range(50))
    assert min(qs) > cap                       # every printed QALY exceeds the most 3% discounting can give over 50 annual cycles


def test_the_lynch_cost_per_person_screened_is_derived_from_two_printed_figures_not_published():
    cv = next(c for c in MT.CARRIER_VALUES if c.key == "carrier_lynch")
    _val, inputs = MT._carrier_value(cv, cv.rows[0], 100_000.0)
    cost = next(i for i in inputs if str(i.name).startswith("cost per person screened"))
    assert cost.tier == "derived" and "246" in cost.ref and "1.2 million" in cost.ref
    other = next(c for c in MT.CARRIER_VALUES if c.key != "carrier_lynch" and not c.per_identified and c.rows and c.test_cost)
    _v2, in2 = MT._carrier_value(other, other.rows[0], 100_000.0)
    assert next(i for i in in2 if str(i.name).startswith("cost per person screened")).tier == "published"


def test_the_screening_estimand_names_the_study_it_quotes():
    from econ import modeled_identity as MI
    assert "not cost-effective in Guzauskas 2022" in MI.LYNCH_SCREENING_ESTIMAND and "in the source" not in MI.LYNCH_SCREENING_ESTIMAND


def test_the_uncertainty_wording_says_the_ranges_are_rescaled_and_names_no_file():
    from econ import modeled_uncertainty as MU
    import inspect
    assert "research/uncertainty_by_row" not in inspect.getsource(MU._tornado)
    from report import findings_first as FF
    assert "rescaled to a per-carrier value" in inspect.getsource(FF._render_page_six)


def test_an_identity_status_is_printed_in_words_never_as_its_constant():
    from report.reader_text import reader_text
    for raw, words in (("identity is identity_conflict: the biological event this would value is not established", "identity is in conflict between sources:"),
                       ("Identity is IDENTITY_PARTIAL: the biological event", "identity is only partly established:"),
                       ("identity is unstated: the biological event", "identity is not stated:")):
        out = reader_text(raw)
        assert words.lower() in out.lower() and "identity_" not in out.lower(), out
    assert reader_text("the NMB identity is printed only where its terms reproduce") == "the NMB identity is printed only where its terms reproduce"


def test_the_screening_note_on_the_methodology_sheet_stays_within_two_and_a_half_lines():
    from econ import lynch_surveillance as LS
    assert len(LS.KASTRINOS_DISCOUNT_NOTE) < 260                 # the age-30 methodology sheet overflowed by 19 px with the earlier 340-character note


def test_a_sequence_evidence_state_is_printed_in_words_never_as_its_constant():
    from report.reader_text import reader_text
    for raw in ("sequence evidence state 'low_quality' does not establish the genotype",
                "sequence evidence state &#x27;low_quality&#x27; does not establish the genotype"):
        out = reader_text(raw)
        assert out == "sequence evidence (low quality) does not establish the genotype", out


def test_a_cut_reason_never_leaves_a_parenthesis_open():
    from report import economic_opportunity as EO
    t = ("The trial-based economic evidence for genotype-guided thiopurine dosing (TOPIC, PMID 26072396; its cost-effectiveness analysis, "
         "PMID 30698675) genotyped TPMT only, so its per-carrier value is not transferred to a NUDT15 carrier. The only US economic evaluation follows.")
    out = EO._short(t, 170)
    assert out.count("(") == out.count(")"), out
    assert EO._short("A reason that is long enough to cut; with a second clause that is long enough to cut at the first separator here", 60) == \
        "A reason that is long enough to cut"
    assert EO._short("A reason with an open (parenthesis that never closes and goes on and on and on and on", 40).count("(") == 0


def test_the_cpic_clause_follows_the_measured_nulls_conclusion_instead_of_leading_to_it():
    from report import renderers as R
    note = MT.DECISIONS["tacrolimus"].note
    t = R._null_health({"context": {"decision": "tacrolimus"}}, {"decisions": [{"decision": "tacrolimus", "note": note}]})
    assert t.index("so no health gain and no cost of acting is credited") < t.index("CPIC (strong) advises")
    assert "RR 1.40, 95% CI 1.14 to 1.72), so no health gain" in t


def test_an_annual_interval_is_not_printed_as_one_years():
    from report.reader_text import reader_text
    assert reader_text("colonoscopy every 1 years from age 25 and every 11 years") == "colonoscopy every year from age 25 and every 11 years"


def test_a_perspective_label_is_the_perspective_and_not_the_model_description():
    from report import economic_opportunity as EO
    assert EO.persp_label("US, health-care sector perspective (Medicare-based costs); engine lifetime model from published inputs") == "US, health-care sector"
    assert EO.persp_label("US, payer perspective") == "US, payer" and EO.persp_label("") == "not stated" and EO.persp_label(None) == "not stated"
    assert EO.persp_label("UK, NHS perspective (costs converted to USD)") == "UK, NHS (costs converted to USD)"



def test_a_stated_comparator_input_prints_no_number():
    assert V.input_value({"name": "comparator: no surveillance", "value": 0.0, "tier": "assumption"}) == "&mdash;"
    assert V.input_value({"name": "hazard ratio", "value": 0.0, "tier": "published"}) != "&mdash;"


def test_a_medicine_name_is_matched_as_a_whole_word_not_a_stem():
    """R4 H3 (2026-10-24): the stem 'statin' matched nystatin, Sandostatin, cilastatin and pentostatin, so a woman with an LDLR variant
    taking an antifungal lost the familial-hypercholesterolemia value and the CAD gate called her 'already taking a statin'."""
    from econ import modeled_total as T
    for named in ("atorvastatin 20 mg", "Lipitor", "statins", "a statin", "simvastatin/ezetimibe", "Rosuvastatin"):
        assert T._drug_in(named, T._STATINS), named
    for other in ("nystatin", "Sandostatin LAR", "imipenem/cilastatin", "pentostatin", "nystatin oral suspension"):
        assert not T._drug_in(other, T._STATINS), other
    assert T.cad_statin_gate(labs={}, age=55, sex="male", current=["nystatin"])["why"] != "already taking a statin"
    assert T.cad_statin_gate(labs={}, age=55, sex="male", current=["Atorvastatin 40 mg"])["why"] == "already taking a statin"


def test_an_ldlr_carrier_on_an_antifungal_keeps_the_fh_value_and_one_on_a_statin_loses_it():
    """End to end (R4 H3, 2026-10-24): the exclusion reads the stated medicines as whole words."""
    from econ import modeled_total as T
    ldlr = {"kind": "coi", "gene": "LDLR", "label": "LDLR pathogenic", "coi_key": "CAD", "condition": "CAD", "econ_inert": False,
            "clinical_state": ""}

    def keys(drugs):
        out = T.build(disease_rows=[ldlr], fwe_rows=[], pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                      alt_wtp=None, sex="female", age=35, current_drugs=list(drugs))
        return {d["decision"] for d in out["decisions"]}, out
    assert "carrier_fh" in keys(["nystatin"])[0]
    assert "carrier_fh" in keys(["Sandostatin LAR", "imipenem/cilastatin"])[0]
    k, out = keys(["atorvastatin 40 mg"])
    assert "carrier_fh" not in k
    assert any("Already taking a medicine of the class" in str(e.get("reason")) for e in out["excluded"])


def test_a_model_that_overstates_through_its_penetrance_is_never_the_defensible_scenario_at_an_observed_age():
    """R4 M3 (2026-10-24): at an observed age of 30 Bennette's $90,492 entered the highest defensible scenario (+$50,332) because the
    evidence-supported row outranked it on status and the validity demotion required a status tie."""
    from test_monetization_pathways_2026_09_26 import _mt
    mt = _mt([("MSH2", "Lynch_syndrome")], "male", 30)                       # observed: no stated-age attribute
    (rec,) = [r for r in mt["selection"] if any(c["decision"] == "carrier_lynch_b45" for c in r["considered"])]
    (cb,) = [c for c in rec["considered"] if c["decision"] == "carrier_lynch_b45"]
    assert cb["validity_demoted"] is True and "not corrected for ascertainment" in cb["reason"] and "less evidence-supported" in cb["reason"]
    assert not [c for c in (mt.get("scenario_high") or {}).get("components") or () if "Bennette" in str(c.get("label"))]


def test_reader_text_handles_a_clipped_evidence_state_a_sentence_initial_identity_and_a_research_path():
    """R4 L3 (2026-10-24)."""
    from report.reader_text import reader_text as rt
    assert rt("Identity is IDENTITY_CONFLICT: the event is not established.").startswith("Identity is in conflict between sources")
    assert rt("the call: identity is verified").endswith("identity is verified")
    assert rt("sequence evidence state 'low_quality' does not establish the genotype") == \
        "sequence evidence (low quality) does not establish the genotype"
    assert rt("sequence evidence state 'low_quality'") == "sequence evidence (low quality)"        # a clipped sentence
    assert "research/" not in rt("<td>an assumption (research/lifetime_exposure.md) kept</td>")
    assert "research/lifetime_exposure.md" in rt('<a href="research/lifetime_exposure.md">x</a>')           # an attribute is never touched


def test_the_hboc_cascade_context_is_classified_as_a_screening_stage():
    """R4 L1 (2026-10-24): the literal 'screening before testing' stopped matching the constant when the constant was reworded."""
    from econ import additivity as A, modeled_identity as MI
    assert A.stage_class_of(MI.MODEL_CONTEXT["hboc_relatives_cascade"]["stage"]) == A.STAGE_SCREENING


def test_a_quoted_foreign_dollar_amount_keeps_its_own_currency():
    """R5 L3 (2026-10-24): "CA$4,926" (Canadian dollars) was written "CA4,926 USD"."""
    from report.economic_views import cite_money
    assert cite_money("+0.381 QALY and CA$4,926 saved per patient") == "+0.381 QALY and 4,926 CAD saved per patient"
    assert cite_money("$33.9M, US$250, A$7 and -$1,200") == "33.9 million USD, 250 USD, 7 AUD and -1,200 USD"


def test_the_footer_does_not_present_a_zero_as_a_genome_total_when_the_assessment_is_incomplete():
    """R5 H6 / R6 M2 (2026-10-24): "The qualified personal medical value is $0" stood in the footer of a genome the same report calls incomplete."""
    import types
    from report import findings_first as FF
    def p(state):
        return types.SimpleNamespace(qualified_economics={"reconciliation": {"headline_value": 0}, "donor_value": {}},
                                     modeled_total={"assessment": {"state": state}, "scenario_at_stated_age": {}})
    inc = FF._state_line(p("INCOMPLETE: findings not valued"))
    assert "counted is $0" in inc and "measured nulls only" in inc and "findings not valued are not zero" in inc
    assert "The qualified personal medical value is $0" not in inc
    assert "The qualified personal medical value is $0 (evidence-qualified; measured nulls only" in FF._state_line(p("COMPLETE"))


def test_an_alternative_listed_beside_the_counted_value_says_why_it_was_not_counted():
    """R5 H3 (2026-10-24): the payer brief and the genomics summary listed Bennette's value with a class label and no reason."""
    from report import economic_opportunity as eo, economic_views as V
    alt = {"cls": eo.ALTERNATIVE, "why": "not counted: its penetrance comes from family-based estimates not corrected for ascertainment, so it "
                                         "likely overstates the value to a carrier found by a genome-first screen"}
    assert V.not_counted_why(alt) == "not counted: likely overstates the value (penetrance not corrected for ascertainment)"
    assert V.not_counted_why({"cls": eo.ALTERNATIVE, "why": "not counted: it fits this person less well (age at identification)"}) == \
        "not counted: it fits this person less well (age at identification)"
    assert V.not_counted_why({"cls": eo.PRIMARY, "why": "counted"}) == ""


def test_a_model_built_here_names_its_sources_by_author_and_year_not_by_bare_pmid():
    """Second reading (2026-10-24): the selected hypothetical model was named "PMID 35809086; PMID 33839100", which read as those papers' own result."""
    from report import economic_views as V
    assert V.named_sources("PMID 35809086, PMID 33839100") == "Kang 2022 (PMID 35809086), Kastrinos 2021 (PMID 33839100)"
    assert V.named_sources("PMID 111111") == "PMID 111111"                      # a source this module does not know stays as printed


def test_a_source_quoted_statistic_in_a_measured_null_row_is_marked_as_an_input_not_left_unanchored():
    """Final run gates (2026-10-24): the tacrolimus null's trial percentages and confidence levels printed in the long-form economics sheets without an
    anchor, so the ratio-parity gate called them unanchored on every genome that carries the finding. A statistic a source printed is an input."""
    from report import renderers as R
    p = _fixture_payload("hu9B70F8")
    html_ = R.render_economic_categories(p)
    i = html_.find("37.4%")
    assert i > 0, "the fixture's tacrolimus null should print the trial result"
    before = html_[:i]
    assert before.rfind('data-econ-input="input"') > before.rfind("</span>", 0, before.rfind("measured null:")) - 400, "the statistic sits in an input span"
    assert before.rfind('<span data-econ-input="input">') > before.rfind("</tr>"), "and the span opens in the same row"


def test_the_no_model_reason_never_carries_an_engine_routing_phrase_or_a_state_constant():
    """Final run gates (2026-10-24): 'Routed in the modeled total (ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR): ...' reached the hypothetical table."""
    from report import economic_opportunity as EO
    why = ("Routed in the modeled total (ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR): finding kept, malignant-hyperthermia value not quantified: "
           "evidence insufficient after a search")
    pv = {"entries": [{"finding": "RYR1 finding", "gene": "RYR1", "state": "no_model_yet", "projected_value": None, "why": why,
                       "pointer": "no GenomeLens model of this finding yet", "assumptions": []}],
          "assessment_state": "", "total": {"value": 0.0, "evidence_supported": 0, "research_rows": 0, "projected_findings": 0, "n_projected_findings": 0}}
    rows = " ".join(EO.appraisal_parts([], None, pv)["findings_rows"])
    assert "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" not in rows and "Routed in the modeled total" not in rows
    assert "finding kept, malignant-hyperthermia value not quantified" in rows.lower()


def test_a_measured_null_supported_calculation_keeps_its_state_badge():
    """Final run gates (2026-10-24): the parity gate requires the state badge beside every anchored figure, a measured-null $0 included."""
    import inspect
    from report import economic_report as ER, economic_opportunity as EO
    src = inspect.getsource(ER._strict_line) + inspect.getsource(EO.strict_value_html)
    assert "economic_category_badge(ent)" in src and "if not v else ''" in src
    assert "if v else '')" not in src      # the badge is never conditional on a non-zero value
