# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Case result: the ICER beside the NMB, the payer-timing table with its
convention stated, the proteinuria label, the "not computed" labels and the
five-category parameter table.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Hand-written records; no genome is
involved. Ages are a generic grid.

WHAT THESE TESTS ARE FOR. The module adds no economic logic, so the tests do
not re-derive the model; they pin the three things a reporting layer can get
wrong while every unit test of the model still passes: (1) that its figures ARE
the engine's (compared against a direct engine call, not against themselves),
(2) that nothing it prints can be read as something the model does not say (a
ratio in a quadrant where it means nothing, a discounted sum read as cash, a
zero read as an estimate), and (3) that the partner-facing labels cannot drift
from the model's parameter set unnoticed.
"""
from __future__ import annotations

import json
import pathlib
import re

import pytest

from econ import alport_pathway as ap
from econ import case_result as cr
from econ import modeled_total as MT
from econ import params as ep
from econ import value_of_information as voi
from report.case_result_html import render_case_html
from risk import clinical_variants as cv
from tools import build_case_result as tool

ROOT = pathlib.Path(__file__).resolve().parents[2]
EXAMPLES = ROOT / "examples" / "case_result" / "synthetic_records.json"
WTP = ep.value("wtp_per_qaly")        # the one threshold, in the price year (2026) dollars (D-038)


def rec(**kw) -> cr.CaseRecord:
    base = dict(label="SYN-1", gene="COL4A5", sex="male", age=8,
                zygosity="hemizygous", classification="Pathogenic",
                hgvs="synthetic variant", source="synthetic fixture")
    base.update(kw)
    return cr.CaseRecord.from_dict(base)


def _direct_engine(sex, age, zyg="hemizygous", stars=2, test_cost=599.0):
    """The engine called as test_alport_pathway calls it, independently of
    econ.case_result, so agreement is evidence and not a tautology."""
    f = {"chrom": "X", "pos": 100, "ref": "C", "alt": "T", "gene": "COL4A5",
         "condition": "Alport syndrome", "sig": "Pathogenic",
         "significance": "Pathogenic", "stars": stars, "vc": "snv", "is_vus": 0,
         "zygosity": zyg, "allele_fraction": None, "depth": None}
    r = cv._classify([f], 1, sex)
    r["available"] = True
    out = MT.build(disease_rows=[], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=test_cost,
                   alt_wtp=None, sex=sex, age=age,
                   carrier_candidates=voi._xlinked_candidates(r),
                   current_drugs=[])
    return next(d for d in out["decisions"]
                if d["decision"] == "carrier_xl_alport_early_raas")


# ── the figures are the engine's ────────────────────────────────────────────

@pytest.mark.parametrize("age", [0, 3, 8, 14, 7.5])
def test_the_headline_is_the_engines_own_row(age):
    r = cr.run_case(rec(age=age))
    d = _direct_engine("male", age)
    h = r["headline"]
    assert r["status"] == "computed"
    assert h["nmb"] == pytest.approx(d["nmb"], abs=1e-9)
    assert h["incremental_qaly"] == pytest.approx(d["health"]["dqaly"], abs=1e-9)
    assert h["incremental_cost_2019"] == pytest.approx(d["health"]["dcost_2019"], abs=1e-9)
    assert h["evidence_status"] == d["status"]


def test_the_threshold_is_the_pipelines_threshold():
    assert voi.WTP["base"] == cr.DEFAULT_WTP


def test_the_test_cost_is_not_charged_and_the_result_says_so():
    # a different test price changes nothing: the finding already exists
    a, b = _direct_engine("male", 8, test_cost=0.0), _direct_engine("male", 8, test_cost=2599.0)
    assert a["nmb"] == b["nmb"]
    items = {x["item"]: x for x in cr.run_case(rec())["not_computed"]}
    assert items["Cost of finding the variant"]["status"] == "NOT IN THE FIGURES"


def test_engine_inputs_a_partner_record_does_not_carry_do_not_change_the_row(monkeypatch):
    base = cr.run_case(rec())["headline"]
    for stars in (1, 2, 3, 4):
        h = cr.run_case(rec(review_stars=stars))["headline"]
        assert (h["nmb"], h["incremental_qaly"], h["incremental_cost_2019"]) == \
               (base["nmb"], base["incremental_qaly"], base["incremental_cost_2019"])
    for k, v in (("pos", 9_999_999), ("ref", "G"), ("alt", "A")):
        monkeypatch.setitem(cr._PLACEHOLDER, k, v)
    h = cr.run_case(rec())["headline"]
    assert h["nmb"] == base["nmb"]


def test_a_likely_pathogenic_call_is_valued_like_a_pathogenic_one():
    a = cr.run_case(rec(classification="Likely pathogenic"))
    assert a["status"] == "computed"
    assert a["headline"]["nmb"] == cr.run_case(rec())["headline"]["nmb"]


def test_the_result_is_deterministic():
    a, b = cr.run_case(rec()), cr.run_case(rec())
    assert a["hashes"] == b["hashes"]
    assert json.dumps({k: v for k, v in a.items() if k != "engine"}, sort_keys=True) == \
           json.dumps({k: v for k, v in b.items() if k != "engine"}, sort_keys=True)


def test_a_different_input_gives_a_different_hash():
    assert cr.run_case(rec(age=8))["hashes"]["inputs_sha256"] != \
           cr.run_case(rec(age=9))["hashes"]["inputs_sha256"]
    assert cr.run_case(rec(age=8))["hashes"]["result_sha256"] != \
           cr.run_case(rec(age=9))["hashes"]["result_sha256"]


# ── the ICER ────────────────────────────────────────────────────────────────

def test_the_icer_is_incremental_cost_over_incremental_qalys_and_agrees_with_the_nmb():
    h = cr.run_case(rec())["headline"]
    ic = h["icer"]
    assert ic["quadrant"] == "COST_PER_QALY_GAINED"
    assert ic["icer"] == pytest.approx(h["incremental_cost_2019"] / h["incremental_qaly"])
    # a positive NMB with more QALYs at more cost means the ratio is under the threshold
    assert (h["nmb"] > 0) == (ic["icer"] < h["wtp"])
    assert h["nmb"] == pytest.approx(h["wtp"] * h["incremental_qaly"] - h["incremental_cost_2019"], abs=0.1)


@pytest.mark.parametrize("dc,dq,quad,ratio", [
    (100.0, 0.1, "COST_PER_QALY_GAINED", 1000.0),
    (-100.0, 0.1, "DOMINANT", None),
    (0.0, 0.1, "DOMINANT", None),
    (100.0, -0.1, "DOMINATED", None),
    (-100.0, -0.1, "SAVING_PER_QALY_LOST", 1000.0),
    (100.0, 0.0, "NO_QALY_DIFFERENCE", None),
    (-100.0, 1e-12, "NO_QALY_DIFFERENCE", None),
])
def test_a_ratio_is_printed_only_where_it_means_something(dc, dq, quad, ratio):
    b = cr.icer_block(dc, dq, WTP * dq - dc, WTP)
    assert b["quadrant"] == quad
    if ratio is None:
        assert b["icer"] is None
    else:
        assert b["icer"] == pytest.approx(ratio)
    assert b["meaning"]


def test_the_icer_states_what_it_leaves_out():
    ic = cr.run_case(rec())["headline"]["icer"]
    note = ic["scope_note"].lower()
    assert "per identified carrier" in note
    assert "test" in note and "relatives" in note
    assert "research-tier" in ic["same_evidence_as_nmb"]


# ── the payer-timing table ──────────────────────────────────────────────────

@pytest.mark.parametrize("age", [0, 3, 5, 8, 10, 14, 7.5, 12.25])
def test_the_lifetime_row_equals_the_engines_incremental_cost(age):
    r = cr.run_case(rec(age=age))
    assert all(c["ok"] for c in r["checks"]), r["checks"]
    assert r["payer_timing"]["rows"][-1]["discounted_2019"] == pytest.approx(
        r["headline"]["incremental_cost_2019"], abs=0.02)


def test_the_v1_1_demonstration_table_is_reproduced():
    """The payer-timing table a partner already holds (a boy identified at age 5)
    came from a script that is not in version control. These are its figures,
    reproduced here by versioned code."""
    rows = {x["label"]: x for x in cr.run_case(rec(age=5))["payer_timing"]["rows"]}
    got = [round(rows[k]["discounted_2019"]) for k in
           ("1 year", "5 years", "10 years", "20 years", "30 years", "lifetime (to age 100)")]
    # was [408, 148, -793, -3950, -6320, 3638] in 2019 dollars (v1.1); every figure is x1.1889 (the cost terms restated 2019 -> 2026
    # by CPI-U medical care; the QALY term is not in a payer table) -- the same table, in the engine's one price year
    assert got == [486, 176, -943, -4696, -7514, 4325]


def test_the_two_conventions_differ_and_each_is_stated():
    pt = cr.run_case(rec(age=5))["payer_timing"]
    last = pt["rows"][-1]
    assert last["undiscounted_2019"] > 5 * last["discounted_2019"] > 0
    assert "3% a year" in pt["convention"]["discounted"]
    assert f"constant {ep.price_year()} dollars" in pt["convention"]["undiscounted"]
    assert "no inflation" in pt["convention"]["undiscounted"]
    assert str(ep.price_year()) in pt["unit"] and "not current-year" in pt["unit"]
    assert "not savings" in pt["not_a_saving"]
    assert "Medicare" in pt["costs_basis"] and "Medicaid" in pt["costs_basis"]


def test_the_first_horizon_is_the_counseling_visit_plus_one_year_of_flows():
    counsel = MT._BENNETTE_COUNSEL * MT.price_factor(2013)
    r = cr.run_case(rec(age=8))["payer_timing"]["rows"][0]
    assert r["label"] == "1 year"
    # the one-time visit, restated by the engine's factor, plus the year's own flows
    assert r["undiscounted_2019"] - counsel == pytest.approx(
        ap.cumulative_cost_difference(8, 1, discounted=False) * MT.price_factor(2022))
    assert abs(r["undiscounted_2019"] - counsel) < 100       # the visit dominates year one


def test_childhood_shares_a_row_when_it_equals_a_standard_horizon():
    def labels(age):
        return [x["label"] for x in cr.run_case(rec(age=age))["payer_timing"]["rows"]]
    assert "10 years (to age 18)" in labels(8)
    assert not any(lab.startswith("to age 18") for lab in labels(8))
    assert "5 years (to age 18)" in labels(13)
    assert "to age 18 (end of childhood)" in labels(5)      # 13 years: no standard match
    assert "to age 18 (end of childhood)" in labels(7.5)


def test_horizons_run_in_order_and_end_at_the_model_horizon():
    rows = cr.run_case(rec(age=5))["payer_timing"]["rows"]
    ends = [x["end_age"] for x in rows]
    assert ends == sorted(ends) and ends[-1] == 100.0


def test_the_sign_pattern_sentence_is_derived_from_the_numbers():
    rows = [{"label": lab, "v": v} for lab, v in (
        ("1 year", 5.0), ("3 years", 3.0), ("5 years", -2.0), ("10 years", -9.0),
        ("lifetime (to age 100)", 4.0))]
    assert cr._pattern(rows, "v") == (
        "More spending than usual care from 1 year through 3 years; less spending "
        "from 5 years through 10 years; more spending over the lifetime.")
    assert cr._pattern([{"label": "1 year", "v": 0.1}], "v").startswith(
        "About the same spending than usual care at 1 year")


# ── the horizon function added to the model ─────────────────────────────────

@pytest.mark.parametrize("age", [0, 5, 8, 14, 7.5, 12.25, 14.5, 15, 20])
def test_the_lifetime_horizon_equals_the_models_own_cost_term(age):
    assert ap.cumulative_cost_difference(age, None) == pytest.approx(
        ap.value_per_identified(age)[1], abs=1e-9)


def test_the_horizon_function_is_zero_at_and_after_the_usual_care_start_age():
    ts = ap.PARAMS["age_usual_care_start"].value
    assert ap.cumulative_cost_difference(ts, 5) == 0.0
    assert ap.cumulative_cost_difference(ts + 3, None, discounted=False) == 0.0


def test_a_horizon_is_whole_years_or_the_whole_model():
    for bad in (-1, 2.5):
        with pytest.raises(ValueError):
            ap.cumulative_cost_difference(5, bad)
    assert ap.cumulative_cost_difference(5, 0) == 0.0


def test_discounting_off_changes_only_the_discounting():
    d = ap.cumulative_cost_difference(5, 10)
    u = ap.cumulative_cost_difference(5, 10, discounted=False)
    assert d != u
    z = ap.cumulative_cost_difference(5, 10, over={"discount_rate": 0.0})
    assert z == pytest.approx(u)


# ── the proteinuria label ───────────────────────────────────────────────────

def test_a_status_that_the_model_does_not_branch_on_leaves_the_figures_alone():
    base = cr.run_case(rec())
    for s in ("not_provided", "absent", "microalbuminuria"):
        r = cr.run_case(rec(proteinuria_status=s))
        assert r["status"] == "computed"
        assert r["headline"]["nmb"] == base["headline"]["nmb"]
        assert r["proteinuria"]["effect"] == "none"
    assert "not supplied" in cr.run_case(rec())["proteinuria"]["text"]
    assert "zero by construction" in cr.run_case(rec())["proteinuria"]["text"]
    assert "does not branch" in cr.run_case(rec(proteinuria_status="absent"))["proteinuria"]["text"]


@pytest.mark.parametrize("age,younger", [(8, True), (14.9, True), (15, False), (18, False), (30, False)])
def test_the_proteinuria_text_never_calls_a_patient_younger_than_an_age_the_patient_has_reached(age, younger):
    """Final correction, 2026-10-23: the age-15 and age-18 synthetic reports said the patient was 'younger than the age at which it
    assumes usual care starts RAAS blockade (15)'. The assumed timing of usual care is an assumption about usual care, not an
    observation about the patient; it names the patient as pre-proteinuric only below it."""
    t = cr.run_case(rec(age=age))["proteinuria"]["text"]
    assert "assumes usual care starts RAAS blockade" in t and "not an observation about this patient" in t
    assert ("pre-proteinuric" in t) is younger
    if not younger:
        assert "younger" not in t and "at or past" in t and "does not infer" in t


def test_a_reported_proteinuria_is_zero_by_construction_and_says_so(monkeypatch):
    def boom(*a, **k):
        raise AssertionError("the engine must not be consulted for a by-construction zero")
    monkeypatch.setattr(cr, "_engine_run", boom)
    r = cr.run_case(rec(proteinuria_status="proteinuria"))
    h = r["headline"]
    assert r["status"] == "not_computed" and r["code"] == "PROTEINURIA_REPORTED"
    assert h["nmb"] == 0.0 and h["by_construction"] is True
    assert h["icer"] is None and h["incremental_qaly"] is None and h["incremental_cost_2019"] is None
    assert r["payer_timing"] is None
    assert "not by estimate" in r["proteinuria"]["text"]
    assert "not a modeled stage" in r["proteinuria"]["text"]


# ── what is not computed ────────────────────────────────────────────────────

def test_cascade_is_labelled_not_computed_and_no_relatives_figure_is_added():
    r = cr.run_case(rec())
    c = {x["item"]: x for x in r["not_computed"]}["Value to relatives (cascade)"]
    assert c["status"] == "NOT COMPUTED" and "heterozygous woman" in c["text"]
    # the individual figures are the engine's alone: the headline carries no relatives' term
    assert set(r["headline"]) == {
        "incremental_qaly", "incremental_cost_2019", "nmb", "wtp", "icer", "delay_years",
        "evidence_status", "evidence_tier", "evidence_supported_value",
        # the reason the evidence-supported sum was refused, None when it was
        # not (`econ.additivity`); a reason, never a figure
        "evidence_supported_value_not_summed",
        "age_at_identification"}
    assert r["headline"]["nmb"] == pytest.approx(_direct_engine("male", 8)["nmb"])


def test_variant_specific_progression_is_stated_as_pooled():
    items = {x["item"]: x for x in cr.run_case(rec())["not_computed"]}
    assert items["Variant-specific progression"]["status"] == "NOT COMPUTED"
    assert "pools variant severity" in items["Variant-specific progression"]["text"]


@pytest.mark.parametrize("kw,code,needle", [
    (dict(age=16), "EXCL_AGE_MODEL_RANGE", "usual care would start"),
    (dict(current_medications=("ramipril",)), "EXCL_ALREADY_TREATED", "Already taking"),
    (dict(sex="female", zygosity="heterozygous"), "ENGINE_EXCLUSION", "milder natural history"),
    (dict(classification="Uncertain significance"), "NO_CANDIDATE", "pathogenic"),
])
def test_a_refusal_relays_the_engines_own_reason(kw, code, needle):
    r = cr.run_case(rec(**kw))
    assert r["status"] == "not_computed" and r["code"] == code
    assert needle in r["reason"]
    assert r["headline"] is None and r["payer_timing"] is None


# ── the five-category parameter table ───────────────────────────────────────

def test_every_model_parameter_is_categorised_and_nothing_else_is():
    assert set(cr.parameter_categories()) == set(ap.PARAMS)


def _rows(r=None):
    return (r or cr.run_case(rec()))["parameters"]


def test_every_row_is_one_of_the_five_categories_or_missing():
    allowed = {c.value for c in cr.Category}
    assert {x["category"] for x in _rows()} <= allowed
    assert {c.value for c in cr.Category} == {
        "PROVIDED", "PUBLISHED", "PROXY", "DERIVED", "MODEL ASSUMPTION",
        "MISSING · NOT IMPUTED"}


def test_published_rows_cite_a_source_and_assumptions_do_not():
    for x in _rows():
        if x["category"] == "PUBLISHED":
            assert x["source"].strip() and x["source"] != "assumed", x
        if x["category"] == "MODEL ASSUMPTION":
            assert not re.search(r"PMID|doi|\d{4};\d", x["source"]), x   # as params.Param.validate requires


def test_a_proxy_row_says_why_it_is_a_proxy():
    prox = [x for x in _rows() if x["category"] == "PROXY"]
    assert prox
    assert all(x["note"].strip() for x in prox), [x["label"] for x in prox if not x["note"].strip()]


def test_patient_facts_come_only_from_the_record_and_missing_is_not_imputed():
    rows = {x["label"]: x for x in _rows()}
    for k in ("Hematuria", "eGFR and serum creatinine", "Blood pressure", "Hearing", "Eyes"):
        assert rows[k]["category"] == "MISSING · NOT IMPUTED" and rows[k]["value"] == "not provided"
    assert rows["Proteinuria status"]["category"] == "MISSING · NOT IMPUTED"
    r2 = cr.run_case(rec(clinical_data={"hematuria": "synthetic: present"},
                         proteinuria_status="absent"))
    rows2 = {x["label"]: x for x in r2["parameters"]}
    assert rows2["Hematuria"]["category"] == "PROVIDED"
    assert rows2["Hematuria"]["role"] == "Recorded, not a model input"
    assert rows2["Proteinuria status"]["category"] == "PROVIDED"
    assert rows2["Age at screening"]["source"] == "synthetic fixture"
    assert rows2["Blood pressure"]["source"] == "no value in the supplied record"


def test_the_price_restatement_row_uses_the_engines_factors():
    row = next(x for x in _rows() if x["label"] == "Price restatement factors")
    assert f"{MT.price_factor(2022):.4f}" in row["value"]
    assert f"{MT.price_factor(2013):.4f}" in row["value"]
    assert row["category"] == "DERIVED"


def _imports_case_result(module) -> bool:
    import ast
    import inspect
    for n in ast.walk(ast.parse(inspect.getsource(module))):
        if isinstance(n, ast.Import) and any("case_result" in a.name for a in n.names):
            return True
        if isinstance(n, ast.ImportFrom) and ("case_result" in (n.module or "")
                                              or any(a.name == "case_result" for a in n.names)):
            return True
    return False


def test_the_presentation_categories_are_not_a_model_tier():
    """`basis_of` and `status_of` treat any tier other than "assumption" as
    sourced, so a category fed to them would render as VERIFIED. Nothing in the
    model may import this module, and the model's own tiers stay as they were."""
    from econ import engine as eng
    assert ep.TIERS == ("published", "derived", "assumption")
    for mod in (MT, ap, ep, eng, voi):
        assert not _imports_case_result(mod), mod.__name__
    assert not ({c.value for c in cr.Category} & set(ep.TIERS))


# ── records ─────────────────────────────────────────────────────────────────

@pytest.mark.parametrize("kw", [
    dict(gene="BRCA1"), dict(sex="x"), dict(zygosity="?"), dict(age=-1),
    dict(age=float("nan")), dict(age="eight"), dict(classification=" "),
    dict(label=" "), dict(proteinuria_status="maybe"), dict(review_stars=7),
    dict(clinical_data={"color": "blue"}), dict(current_medications="ramipril"),
])
def test_a_bad_record_is_refused_not_repaired(kw):
    with pytest.raises(cr.RecordError):
        rec(**kw)


def test_a_misspelt_field_is_refused_rather_than_read_as_not_provided():
    with pytest.raises(cr.RecordError, match="unknown field"):
        cr.CaseRecord.from_dict(dict(label="a", gene="COL4A5", sex="male", age=8,
                                     zygosity="hemizygous", classification="Pathogenic",
                                     proteinurea_status="proteinuria"))


# ── the document ────────────────────────────────────────────────────────────

def _html(**kw):
    return render_case_html(cr.run_case(rec(**kw.pop("rec", {}))), **kw)


def test_html_escapes_every_record_supplied_string():
    html = _html(rec=dict(label="<script>x</script>", hgvs="<img src=x onerror=1>",
                          clinical_note="<b>note</b>", source="<i>src</i>"),
                 provider="<u>P</u>", prepared="<s>d</s>", notice="<h1>n</h1>")
    for raw in ("<script>x", "<img src=x", "<b>note", "<i>src", "<u>P", "<s>d", "<h1>n"):
        assert raw not in html
    assert "&lt;script&gt;" in html


def test_html_has_every_section_and_no_external_resource():
    html = _html()
    for sid in ("result", "proteinuria", "timing", "parameters", "notcomputed", "repro"):
        assert f'id="{sid}"' in html
    assert not re.search(r"https?://|src=|@import|<link|<script", html)


def test_html_states_the_conventions_the_icer_and_that_it_is_not_a_saving():
    html = _html()
    for needle in ("Not a realized saving", "ICER", f"constant {ep.price_year()} dollars",
                   "Discounted (3% present value)", "Undiscounted (constant dollars)",
                   "Per identified carrier", "MISSING · NOT IMPUTED"):
        assert needle in html, needle
    assert "--" not in re.sub(r"<style>.*?</style>", "", html, flags=re.S).replace("<!--", "")


def test_the_provider_name_is_an_argument_and_never_in_the_code():
    assert "ACME-PROVIDED FACT" in _html(provider="Acme")
    assert "PARTNER-PROVIDED FACT" in _html()
    for f in ("econ/research/case_result.py", "report/case_result_html.py",
              "tools/release/build_case_result.py", "examples/case_result/synthetic_records.json"):
        assert not re.search(r"\bfore\b", (ROOT / f).read_text(encoding="utf-8"), re.I), f


def test_the_footer_is_printed_verbatim_in_a_table_footer_a_browser_repeats_on_every_page():
    para1, para2 = "OWNER FOOTER ONE <b>keep</b> & verbatim.", "OWNER FOOTER TWO."
    html = _html(footer=para1 + "\n\n" + para2)
    assert '<div class="pagefoot">' in html
    assert "OWNER FOOTER ONE &lt;b&gt;keep&lt;/b&gt; &amp; verbatim." in html
    assert "<p>OWNER FOOTER TWO.</p>" in html
    assert "<b>keep</b>" not in html
    # the footer sits in the <tfoot> of a table wrapping the whole body; a table footer is
    # repeated at the bottom of every printed page and its space is reserved
    body = html[html.index("<body>"):]
    assert body.startswith('<body><table class="sheet"><tbody><tr><td><main>')
    assert body.index("</main></td></tr></tbody><tfoot>") < body.index('<div class="pagefoot">')
    assert body.rstrip().endswith("</tfoot></table></body></html>")
    assert "display:table-footer-group" in html
    # a fixed-position box was rejected: it clipped table rows or landed at the top of pages 2 on
    assert "position:fixed" not in html


def test_without_a_footer_no_footer_or_wrapper_is_printed():
    html = _html()
    assert '<div class="pagefoot">' not in html and '<table class="sheet">' not in html
    assert html[html.index("<body>"):].startswith("<body><main>")


def test_print_forces_light_colours_so_a_pdf_is_never_dark_themed():
    html = _html()
    css = html[html.index("@media print{"):html.index("</style>")]
    assert "--bg:#fff" in css and "body{background:#fff" in css


def test_a_zero_by_construction_document_shows_no_ratio_and_no_timing():
    html = _html(rec=dict(proteinuria_status="proteinuria"))
    assert "zero by construction" in html
    assert "ICER: incremental cost per QALY gained" not in html
    assert "Not computed: there is no incremental value" in html


def test_a_refusal_document_says_no_incremental_value_computed():
    html = _html(rec=dict(age=16))
    assert "No incremental value computed" in html and "EXCL_AGE_MODEL_RANGE" in html


# ── the tool ────────────────────────────────────────────────────────────────

def test_the_tool_writes_html_and_json_that_agree(tmp_path):
    out = tmp_path / "out"
    assert tool.main(["--records", str(EXAMPLES), "--out", str(out), "--quiet",
                      "--prepared", "2026-01-01", "--provider", "Acme"]) == 0
    files = sorted(p.name for p in out.iterdir())
    assert files == [f"case-result_SYNTHETIC-{c}.{e}" for c in "ABC" for e in ("html", "json")]
    j = json.loads((out / "case-result_SYNTHETIC-A.json").read_text())
    html = (out / "case-result_SYNTHETIC-A.html").read_text()
    assert j["hashes"]["result_sha256"] in html and "Prepared 2026-01-01" in html
    assert "ACME-PROVIDED FACT" in html


def test_the_example_records_cover_a_value_a_second_age_and_a_zero_by_construction():
    results = {r["record"]["label"]: r for r in
               (cr.run_case(cr.CaseRecord.from_dict(d)) for d in json.loads(EXAMPLES.read_text()))}
    assert results["SYNTHETIC-A"]["status"] == "computed"
    # the v1.1 age-5 figure, 40,244 in 2019 dollars, restated to 2026 dollars: x1.18891 (threshold and costs both) = 47,847
    assert results["SYNTHETIC-B"]["headline"]["nmb"] == pytest.approx(47_847, abs=1)
    assert results["SYNTHETIC-C"]["headline"]["by_construction"] is True


def test_the_tool_refuses_a_directory_inside_the_repository():
    probe = ROOT / "docs" / "__case_result_probe"
    assert tool.main(["--records", str(EXAMPLES), "--out", str(probe), "--quiet"]) == 2
    assert not probe.exists()


def test_the_tool_validates_every_record_before_writing_any_file(tmp_path):
    good = json.loads(EXAMPLES.read_text())[0]
    bad = dict(good, label="BAD", sex="x")
    recs = tmp_path / "r.json"
    recs.write_text(json.dumps([good, bad]))
    out = tmp_path / "out"
    assert tool.main(["--records", str(recs), "--out", str(out), "--quiet"]) == 2
    assert not out.exists() or not list(out.iterdir())


def test_two_records_with_one_label_do_not_overwrite_each_other(tmp_path):
    d = json.loads(EXAMPLES.read_text())[0]
    recs = tmp_path / "r.json"
    recs.write_text(json.dumps([d, dict(d, age=6)]))
    out = tmp_path / "out"
    assert tool.main(["--records", str(recs), "--out", str(out), "--quiet"]) == 0
    assert len(list(out.glob("*.html"))) == 2


def test_the_pdf_flag_uses_the_repos_chrome_backend(tmp_path, monkeypatch):
    calls = []
    import core.pdf_export as pe
    monkeypatch.setattr(pe, "html_to_pdf_chrome",
                        lambda h, p, *a, **k: calls.append((pathlib.Path(h), pathlib.Path(p))) or "stub")
    out = tmp_path / "out"
    assert tool.main(["--records", str(EXAMPLES), "--out", str(out), "--quiet", "--pdf"]) == 0
    assert len(calls) == 3
    assert all(h.suffix == ".html" and p.suffix == ".pdf" and p.parent == out.resolve() for h, p in calls)


def test_a_footer_file_is_printed_verbatim_on_the_page_and_an_unreadable_one_is_refused(tmp_path):
    f = tmp_path / "footer.txt"
    f.write_text("OWNER FOOTER A.\n\nOWNER FOOTER B.")
    out = tmp_path / "out"
    assert tool.main(["--records", str(EXAMPLES), "--out", str(out), "--quiet",
                      "--footer-file", str(f)]) == 0
    html = (out / "case-result_SYNTHETIC-A.html").read_text()
    assert "<p>OWNER FOOTER A.</p>" in html and "<p>OWNER FOOTER B.</p>" in html
    out2 = tmp_path / "out2"
    assert tool.main(["--records", str(EXAMPLES), "--out", str(out2), "--quiet",
                      "--footer-file", str(tmp_path / "missing.txt")]) == 2
    assert not out2.exists()


def test_a_notice_file_is_printed_verbatim_and_never_generated(tmp_path):
    n = tmp_path / "notice.txt"
    n.write_text("OWNER WORDING ONE.\n\nOWNER WORDING TWO.")
    out = tmp_path / "out"
    assert tool.main(["--records", str(EXAMPLES), "--out", str(out), "--quiet",
                      "--notice-file", str(n)]) == 0
    html = (out / "case-result_SYNTHETIC-A.html").read_text()
    assert "OWNER WORDING ONE." in html and "OWNER WORDING TWO." in html
    assert "Evaluation copy" not in html
