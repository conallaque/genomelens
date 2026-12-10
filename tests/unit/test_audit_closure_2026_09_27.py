# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Audit closure, 2026-09-27: the per-finding and ledger defects the
independent audit confirmed and that no earlier test pinned (3c, 4b, 4c and
the item-7 contradictions). Each test fails on the code the audit traced.
Synthetic inputs only."""
import re

import pytest
import sys as _sys, pathlib as _pl
_sys.path.insert(0, str(_pl.Path(__file__).parent))

from econ import modeled_total as MT
from econ import params as ep
from econ import qualified_surface as QS

# The threshold is read from the registry (one price year, 2026), never typed.
WTP = float(ep.value("wtp_per_qaly"))


def _build(disease_rows=(), fwe_rows=(), sex="male", age=45):
    return MT.build(disease_rows=list(disease_rows), fwe_rows=list(fwe_rows),
                    pgx_table={}, evidence_haircut=lambda c: 1.0, wtp=WTP,
                    test_cost=599.0, alt_wtp=None, sex=sex, age=age)


def _text(h):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h))


def _render(mt):
    from report.renderers import render_economic_categories
    q = QS.collect(voi_result={"modeled_total": mt})
    return _text(render_economic_categories({"modeled_total": mt,
                                             "qualified_economics": q.as_dict()}))


def _brca2_man():
    return _build([{"kind": "coi", "gene": "BRCA2", "label": "BRCA2 pathogenic",
                    "coi_key": "BreastOvarian", "condition": "BreastOvarian",
                    "econ_inert": False, "clinical_state": ""}])


# ── 7: BRCA2 in a man ────────────────────────────────────────────────────
def test_the_male_breast_row_is_stated_once():
    """Two curated models (HBOC, breast screening) share the finding; each
    emitted the same exclusion, so every page listed it twice."""
    ex = [(e["label"], e["reason"]) for e in _brca2_man()["excluded"]]
    assert len(ex) == len(set(ex))
    assert sum(1 for _, r in ex if r == MT.EXCL_MALE_BRCA) == 1


def test_the_male_breast_row_does_not_deny_the_relatives_row_beside_it():
    """'the relatives' value ... is not quantified' was printed beside the
    relatives' cascade row valued at $3,434."""
    mt = _brca2_man()
    (casc,) = [o for o in mt["other_beneficiaries"]
               if o.get("decision") == "hboc_relatives_cascade"]
    assert casc["value"] > 0
    assert "not quantified" not in MT.EXCL_MALE_BRCA
    assert "not quantified" not in _render(mt).split("cascade testing of female")[0][-400:]


# ── 7: Lynch relatives' cascade carries its components ───────────────────
def test_the_lynch_cascade_shows_the_qaly_and_cost_behind_its_value():
    mt = _build([{"kind": "coi", "gene": "MSH2", "label": "MSH2 pathogenic",
                  "coi_key": "Colorectal", "condition": "Colorectal",
                  "econ_inert": False, "clinical_state": ""}], sex="female")
    (c,) = [o for o in mt["other_beneficiaries"] if o["key"] == "carrier_lynch_cascade"]
    h = c.get("health") or {}
    # Guzauskas 2022: 33 QALYs and ~$1.2M per 100,000 screened, LS 0.3%
    assert h.get("dqaly") == pytest.approx(0.00033 / 0.003)
    assert c["value"] == pytest.approx(h["dqaly"] * WTP - h["dcost_2019"], abs=0.5)
    t = _render(mt)
    seg = t[t.find("cascade testing of relatives :"):][:400]
    assert "ΔQALY not reported separately" not in seg and "ΔQALY +0.11" in seg


# ── 4b: a carrier finding valued only in a family context ────────────────
def test_a_carrier_valued_only_in_a_family_context_is_conditional():
    """KCNQ1 found incidentally: Bennette's value holds for a family-indicated
    carrier. It was stated as 'priced by the clinical decision it changes'."""
    mt = _build([{"kind": "coi", "gene": "KCNQ1", "label": "KCNQ1 pathogenic — Long QT syndrome 1",
                  "coi_key": "LongQT", "condition": "Long QT syndrome 1",
                  "econ_inert": False, "clinical_state": ""}])
    assert not any("KCNQ1" in (d.get("genes") or ()) for d in mt["decisions"])
    rows = [e for e in mt["excluded"] if "KCNQ1" in e["label"]]
    assert rows and all(e.get("method") != "COUNTED_ELSEWHERE" for e in rows)
    from econ import per_finding_reconcile as R
    er = {"findings_with_economics": [{"finding": "KCNQ1 pathogenic — Long QT syndrome 1",
                                       "gene": "KCNQ1"}]}
    R.reconcile(er, mt)
    why = er["findings_with_economics"][0].get("not_valued_reason") or ""
    assert "valued once" not in why and "clinical decision it changes" not in why


# ── 4c: a guideline no-change row reads the same on every surface ────────
def test_a_wellness_no_change_row_carries_its_verdict_to_the_finding():
    """Vitamin D below VITAL's enrollment age went to the no-change table in
    report.html while the per-finding pages said 'no sourced chain'."""
    lab = "Vitamin D (low 25-OH-D genetic tendency)"
    mt = _build([{"kind": "wellness", "label": lab,
                  "economic_pathway_id": "wellness_trait:nutrition:vitd"}], age=45)
    assert any(z["gene"].startswith("vitamin D") for z in mt["no_change_in_care"])
    from econ import per_finding_reconcile as R
    er = {"findings_with_economics": [{"finding": lab, "gene": ""}]}
    R.reconcile(er, mt)
    f = er["findings_with_economics"][0]
    why = f.get("not_valued_reason") or ""
    assert why.startswith(R.MARK) and "care does not change under a guideline" in why
    assert "Endocrine Society" in why or "VITAL" in why
    assert f.get("per_finding_state")


# ── 3c: the ledger identity of a top-drug row is its drug ────────────────
def test_a_top_drug_record_carries_its_drug():
    """Amitriptyline top-drug rows carried drug='' and so took the gene's
    first route (benefit:pgx:clopidogrel) in the ledger."""
    from econ.health_economics import _top_drugs_findings
    out = _top_drugs_findings({"available": True, "actionable": [{
        "generic": "Amitriptyline", "genes": ["CYP2C19"],
        "gene_phenotypes": [{"gene": "CYP2C19", "code": "RM",
                             "phenotype": "Rapid Metabolizer"}]}]})
    assert out and all(r.get("drug") == "amitriptyline" for r in out)


# ── 7: a range the draws do not move is one figure ───────────────────────
def test_a_range_the_draws_do_not_move_is_stated_once(monkeypatch):
    """LDLR at 126437d: '5th to 95th percentile of the draws $14,100 to
    $14,100'. A supported row with no registered range is stated once. The
    fixture is the FH row with its test cost uncharged (so it stays a
    supported, unranged row); the value itself is not what is tested."""
    import dataclasses, sys, pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from test_monetization_pathways_2026_09_26 import _mt
    cvs = tuple(dataclasses.replace(c, test_cost=0.0) if c.key == "carrier_fh" else c
                for c in MT.CARRIER_VALUES)
    monkeypatch.setattr(MT, "CARRIER_VALUES", cvs)
    # at 35, a printed age (closure pass 2026-09-28: no FH value at 45), with
    # the FH range unregistered so the row is the unranged row under test
    from econ import modeled_uncertainty as _MU
    monkeypatch.setattr(_MU, "RANGES", {k: v for k, v in _MU.RANGES.items()
                                        if "fh" not in k and "hypercholest" not in k.lower()})
    mt = _mt([("LDLR", "Hypercholesterolemia,_familial,_1")], "female", 35,
             age_attribute={"provenance": "stated_assumption", "note": "assumed"})
    u = mt["scenario_at_stated_age"]["uncertainty"]
    assert u["p05"] == u["p95"]
    assert any("hypercholesterolemia" in x.lower()
               for x in mt["uncertainty"]["unranged_rows"])          # the payload's record
    t = _render(mt)
    assert "no uncertainty range is registered for its rows at this age" in t
    hit = re.search(r"(\$[\d,]+(?:\.\d+)?) (?:to|and) \1(?![\d,])", t)
    assert hit is None, hit.group(0)


def test_a_registered_range_that_rounds_to_one_figure_is_not_called_unranged():
    """hu85ADFB abacavir: a registered range whose draws round to $0.01 at both
    ends was described as 'no uncertainty range is registered'."""
    from report.renderers import _draw_band
    fmt = lambda v: f"${v:,.0f}"
    t = _draw_band(None, None, 0.4, 0.45, fmt, ["HLA-B*57:01-guided abacavir"], [])
    assert "no uncertainty range" not in t and "$0.40" in t and "$0.45" in t
    t2 = _draw_band(None, None, 5.0, 5.0, fmt, ["FH statin"], ["FH statin"])
    assert "no uncertainty range is registered" in t2


# ── 6b: a producer's refusal is a ledger row ─────────────────────────────
def test_a_guideline_refusal_is_a_modeled_total_ledger_row():
    """F5/F2 heterozygotes (a guideline recommends against intervening) were
    refused before the modeled total and stated on the per-finding surface
    only; the ledger had no row for them."""
    import contextlib, io, sys, pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from test_carrier_production_wiring import _df, _pathogenic
    from risk.carrier import analyze_carriers
    import econ.health_economics as he
    import econ.value_of_information as voi
    res = analyze_carriers(_df(rs6025=_pathogenic("rs6025", 1)))
    person = {"sex": "female", "age": 45}
    with contextlib.redirect_stdout(io.StringIO()):
        econ = he.analyze_health_economics({}, None, carrier_result=res, person=person)
        r = voi.analyze_value_of_information(econ, None, None, input_type="wgs",
                                             n_mc=40, seed=1, person=person)
    mt = r["modeled_total"]
    (e,) = [x for x in mt["excluded"] if "Factor V" in x["label"]]
    assert e["method"] == "ZERO_DECISION_DELTA" and "against" in e["reason"]
    assert "econ_" not in e["reason"]          # no internal status token in prose
    assert e["genes"] == ["F5"]
    assert any(m["label"] == e["label"] and m["state"] == "ZERO_DECISION_DELTA"
               for m in mt["monetization"]["rows"])
    assert mt["monetization"]["n_unclassified"] == 0
    assert r["fully_computed"]


# ── B1: Bennette's population is family-indicated testing ────────────────
def _lynch_at_stated_45():
    import sys, pathlib
    sys.path.insert(0, str(pathlib.Path(__file__).parent))
    from test_monetization_pathways_2026_09_26 import _mt
    return _mt([("MSH2", "Lynch_syndrome")], "male", 45,
               age_attribute={"provenance": "stated_assumption", "note": "assumed"})


def test_the_bennette_lynch_model_ranks_below_by_its_penetrance_caveat():
    """Round-2 review (2026-09-28; CORRECTIONS_LOG C14): the earlier reading
    of Bennette 2015 was wrong. Its 'generally healthy' people were sequenced
    for an indication UNRELATED to the incidental finding (Methods: 'screening
    for IFs is considered opportunistic'), the genome-first case; so the row is
    not conditional on a family-indicated context. What limits it is the
    source's own caveat, penetrance 'derived primarily from selected high-risk
    populations' (Discussion). By the written rule that caveat ranks it below
    the genotype-first model (whose incidence is ascertainment-corrected), so
    it is an alternative model: shown, never added, with that reason."""
    mt = _lynch_at_stated_45()
    assert not any(x["decision"] == "carrier_lynch_b45" for x in mt["decisions"])
    assert not any(x["decision"] == "carrier_lynch_b45" for x in mt["conditional"])
    (a,) = [x for x in mt["alternatives"] if x["decision"] == "carrier_lynch_b45"]
    assert a["nmb"] == pytest.approx(107587.48)                    # kept, visible; 90,492.25 at WTP $100,000 (x F = 1.18891, every term in the price year)
    (rec,) = [r for r in mt["selection"] if any(c["decision"] == "carrier_lynch_b45"
                                                for c in r["considered"])]
    (cb,) = [c for c in rec["considered"] if c["decision"] == "carrier_lynch_b45"]
    assert cb["role"] == MT.ROLE_ALT_MODEL and cb["in_total"] is False
    assert "not corrected for ascertainment" in cb["reason"] and "the rule" not in cb["reason"]
    # F6 (2026-10-23) made the engine's age-conditional model (MSH2, a man, 45) the primary model of the strategy. Decision D-045
    # (2026-11-19) retiered the marginal-cost fraction that model rests on to `assumption`, so its status is DEFAULT / ASSUMPTION and the
    # status-first ranking puts Guzauskas's age-30 row first: primary carrier_lynch_msh2_male -> carrier_lynch (its source age carried
    # to 45, research tier); the engine model is now an alternative, shown and never added
    (guz,) = [x for x in mt["decisions"] if x["decision"] == "carrier_lynch"]
    assert guz["nmb"] == pytest.approx(47746.89, abs=0.5)    # 40,160.1 at WTP $100,000 (x F = 1.18891: the 2019-USD cost is restated with it)
    assert "age at identification" in {i["name"] for i in guz["inputs"]}
    assert guz["age_basis"]["class"] == "TRANSFERRED" and guz["model_basis"] == "PUBLISHED"
    assert guz["status"] not in MT.EVIDENCE_SUPPORTED
    (g,) = [x for x in mt["alternatives"] if x["decision"] == "carrier_lynch_msh2_male"]
    # 41,608.14 in 2019 dollars; 2026 dollars (D-038): the QALY term x 1.18891, the 2019 scope price restated, the averted treatment cost
    # (no stated year) as typed: 48,331.74; D-039: that cost too, from its source's 2019 price year (coi_colorectal x1.18891)
    assert g["nmb"] == pytest.approx(49468.49, abs=0.5)
    # D-045: status EXPECTED / MODELED -> DEFAULT / ASSUMPTION. An alternatives entry carries no age_basis; its value is still the
    # recomputation at the person's age (asserted as age_basis "RECOMPUTED" while it was the decision row)
    assert g["status"] == MT.STATUS_DEFAULT and g["model_basis"] == "HYPOTHETICAL" and g["age_at_identification"] == 45.0
    (cg,) = [c for c in rec["considered"]
             if c["decision"] == "carrier_lynch_msh2_male" and c["role"] == MT.ROLE_ALT_MODEL]
    assert cg["role"] == MT.ROLE_ALT_MODEL and cg["in_total"] is False
    # A11 (2026-11-23): the model's own high-effect scenario is listed beside it, a second entry of the same decision, flagged not
    # defensible and never counted (tests/unit/test_selection_alt_model_scenarios_a11.py)
    (sc,) = [c for c in rec["considered"]
             if c["decision"] == "carrier_lynch_msh2_male" and c["role"] == MT.ROLE_SCENARIO]
    assert sc["scenario_of"] == MT.ROLE_ALT_MODEL and sc["not_defensible"] and sc["in_total"] is False
    # the four penetrance categories stay distinct, per row, from each source
    by_key = {c.key: c for c in MT.CARRIER_VALUES}
    assert by_key["carrier_lynch_b45"].penetrance_basis == "family-based, not corrected"
    assert "Mvundura 2010" in by_key["carrier_lynch_b45"].penetrance_ref
    assert by_key["carrier_hcm_b45"].penetrance_basis == "family-based, not corrected"
    assert by_key["carrier_lqt_b45"].penetrance_basis == "family-based, not corrected"
    assert by_key["carrier_arvc_b45"].penetrance_basis == ""          # not stated
    assert by_key["carrier_lynch"].penetrance_basis == "family-based, ascertainment-corrected"
    assert MT._PENETRANCE_RANK[""] != MT._PENETRANCE_RANK["family-based, not corrected"]
    # the rule, not the age fit: without the tier the closer source age wins
    # the rule reads each model's CITED penetrance source, not a caveat string
    b45 = {"status": MT.STATUS_MODELLED, "decision": "b", "_age_gap": 0.0,
           "penetrance_basis": "family-based, not corrected",
           "inputs": [{"name": "penetrance from selected high-risk populations",
                       "tier": "assumption"}]}
    guz = {"status": MT.STATUS_MODELLED, "decision": "g", "_age_gap": 15.0,
           "penetrance_basis": "family-based, ascertainment-corrected",
           "inputs": [{"name": "age at identification", "tier": "assumption"}]}
    # the same caveat text without the field decides nothing
    assert min((dict(b45, penetrance_basis="family-based, ascertainment-corrected"), guz),
               key=MT._model_rank)["decision"] == "b"
    assert min((b45, guz), key=MT._model_rank) is guz
    assert "penetrance" in MT._lost_on(b45, guz) and "the rule" not in MT._lost_on(b45, guz)
    t = _render(mt)
    assert "tested because relatives were identified" not in t
    assert "family history-based testing alone" in t


def test_no_supported_row_is_not_a_measured_zero():
    """With no supported row the scenario printed '$0 ... every decision
    supported at the assumed age is a measured null' for a genome with no
    measured null."""
    mt = _lynch_at_stated_45()
    sc = mt["scenario_at_stated_age"]
    assert sc["rows"] == [] and sc["value"] is None and sc["none_supported_reason"]
    t = _render(mt)
    assert "None supported" in t and "measured zero" not in t.replace("not a measured zero", "")
    assert not re.search(r"assumed age 45 \$0(?![\d,.])", t)


# ── a sourced guideline zero is not overwritten by the reconciliation ────
def test_a_static_guideline_zero_keeps_its_reason():
    """CHRNA5: 'Valued at zero: the genotype does not change care. USPSTF
    ...' was replaced by 'not valued in this report', losing a sourced zero."""
    from econ import per_finding_reconcile as R
    er = {"findings_with_economics": [{
        "finding": "CHRNA5 — Nicotine-dependence susceptibility variant", "gene": "CHRNA5"}]}
    R.reconcile(er, {"available": True, "decisions": [], "conditional": [],
                     "excluded": [], "no_change_in_care": []})
    f = er["findings_with_economics"][0]
    assert "valued at zero: the genotype does not change care" in f["not_valued_reason"]
    assert "USPSTF" in f["not_valued_reason"]
    assert f["per_finding_state"] == "ZERO_DECISION_DELTA"


# ── a genome with nothing priced keeps the framing; zeros are listed ─────
def _trem2_only_at_stated_45():
    """A genome whose only finding is a sourced no-change (ACMG/NSGC 2011),
    run at a stated age: no decision, no ledger result from the models."""
    trem2 = {"kind": "coi", "label": "LOAD susceptibility", "gene": "TREM2",
             "coi_key": "Pathogenic", "condition": "Late-Onset Alzheimer's Disease (susceptibility)",
             "econ_inert": True, "econ_status": "econ_no_actionable_pathway",
             "clinical_state": "susceptibility_allele", "p_event": 0.2, "rrr": 0.3,
             "qaly": 0.0, "qaly_explicit": True, "intervention": 500.0, "haircut": 0.0,
             "confidence": "moderate", "source_category": "Genotype",
             "penetrance_basis": "model_default_uncited_assumption",
             "rrr_basis": "model_default_no_measured_effect"}
    mt = MT.build(disease_rows=[trem2], fwe_rows=[], pgx_table={},
                  evidence_haircut=lambda c: 1.0, wtp=WTP, test_cost=599.0,
                  alt_wtp=None, sex="female", age=45,
                  age_attribute={"provenance": "stated_assumption", "note": "assumed"})
    assert not mt["decisions"] and mt["no_change_in_care"]
    return mt


def test_a_genome_with_nothing_priced_keeps_the_assumed_age_framing():
    """HG00452, HG01047, HG02642, NA12877: no decision row, so the category
    block returned nothing and three of four pages lost 'age 45 is stated,
    not observed' and section E."""
    mt = _trem2_only_at_stated_45()
    t = _render(mt)
    assert "What the findings are worth, by category" in t
    assert "Age 45 is stated for this run, not observed" in t
    assert "None supported" in t and "E. Actionable pathways not yet quantified" in t


def test_a_genuine_zero_is_listed_with_its_reason_not_as_a_gap():
    mt = _trem2_only_at_stated_45()
    t = _render(mt)
    i = t.find("F. Valued at zero")
    assert i >= 0, "genuine zeros have no category"
    f = t[i:]
    assert "TREM2" in f and "PMID 21577118" in t
    e = t[t.find("E. Actionable pathways"):i]
    assert "TREM2" not in e          # a zero is not an unquantified gap
    assert "Valued at zero: Valued at zero" not in t


# ── a non-zero amount is never printed as a zero ─────────────────────────
@pytest.mark.parametrize("v,shown", [(0.09, "$0.09"), (-0.4926, "-$0.49"), (0.0023, "$0.0023"),
                                     (-0.0826, "-$0.08"), (0.0, "$0"), (1234.4, "$1,234")])
def test_a_nonzero_amount_is_never_printed_as_zero(v, shown):
    """Irinotecan's expected $0.09 read "$0" in the report's modeled-total row,
    its ledger table and the findings-first cell; a -$0.49 warfarin cost term
    read "$0". Whole dollars stay whole; a non-zero amount keeps its digits."""
    from report.format import money
    from report.econ_report import _money as econ_money
    from report.formatting import _money as fmt_money
    assert money(v) == shown
    for f in (econ_money, fmt_money):
        out = f(v)
        assert v == 0 or out not in ("$0", "$0.00", "-$0", "$-0.00"), out


# ── a reason is prose: no unanchored ratio in it ─────────────────────────
def test_no_research_reason_carries_an_unanchored_ratio():
    """hu3F7E26 failed ratio parity on the TSC2 reason ('33% of 61 carriers
    ... 54%'): a percentage in prose is an unanchored ratio. The same rule
    had already reworded the Long QT reason."""
    for gene, why in MT.QUEUE_RESEARCH.items():
        assert not re.search(r"\d+(\.\d+)?\s?%", str(why)), (gene, why)
    for key, why in MT.GENOTYPE_FIRST_GAP.items():
        assert not re.search(r"\d+(\.\d+)?\s?%", str(why)), (key, why)


def test_a_gene_named_only_in_the_label_gets_its_guideline_verdict():
    """HG00452: 'BDNF Val66Met' read "No change in care" and 'Stress
    Resilience (BDNF)' read "Not yet economically modeled" on the same page:
    the second row names its gene only in the label."""
    from econ import per_finding_reconcile as R
    er = {"findings_with_economics": [
        {"finding": "BDNF Val66Met — antidepressant response prediction", "gene": "BDNF"},
        {"finding": "Stress Resilience (BDNF) — BDNF Met carrier", "gene": ""},
        {"finding": "Endurance (ACTN3) — power output", "gene": ""},
        {"finding": "Alcohol response (GABRA2) — susceptibility", "gene": ""}]}
    R.reconcile(er, {"available": True, "decisions": [], "conditional": [], "excluded": [],
                     "no_change_in_care": [{"gene": "BDNF", "reason": "ISPG 2019"}]})
    a, b, c, d = er["findings_with_economics"]
    assert a["per_finding_state"] == b["per_finding_state"] == "ZERO_DECISION_DELTA"
    assert c["per_finding_state"] == "ZERO_DECISION_DELTA"   # ACTN3: its own guideline
    assert "not_valued_reason" not in d     # a label gene with no guideline: untouched


def test_a_no_change_claim_names_the_genes_of_its_table_row():
    """HG01095, NA12878: 'HLA-DQ2/DQ8 positive — celiac awareness' said
    "valued at no change in care (guideline), in the table below" and the
    auditor could not find the row: the label names a serotype, not a gene,
    and the claim carried no genes."""
    row = {"kind": "coi", "label": "HLA-DQ2/DQ8 positive — celiac awareness",
           "gene": "HLA-DQA1/HLA-DQB1", "coi_key": "Celiac", "condition": "Celiac",
           "econ_inert": True, "econ_status": "", "clinical_state": ""}
    mt = _build([row])
    table = {str(z["gene"]).upper() for z in mt["no_change_in_care"]}
    claims = [e for e in mt["excluded"] if e["reason"] == MT.EXCL_NO_CHANGE_ROW]
    assert claims, mt["excluded"]
    for e in claims:
        assert e["genes"] and set(e["genes"]) <= table, (e, table)


@pytest.mark.parametrize("method", ["NOT_ASSESSABLE", "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR",
                                    "EVIDENCE_INSUFFICIENT", "ZERO_DECISION_DELTA",
                                    "MODIFIER_ONLY", "PRICED_CONTEXT_CONDITIONAL"])
def test_a_verdict_reads_in_plain_words_and_keeps_its_state(method):
    """The public reports printed 'the modeled total's verdict is zero
    decision delta': an internal state name as prose."""
    from econ import per_finding_reconcile as R
    reason = ("Valued at zero: the genotype does not change care. ISPG 2019"
              if method == "ZERO_DECISION_DELTA" else "the stated reason")
    mt = {"available": True, "decisions": [], "conditional": [], "no_change_in_care": [],
          "excluded": [{"label": "X finding", "method": method, "reason": reason, "genes": ["XG1"]}]}
    v = R.verdict_for({"finding": "X finding", "gene": "XG1"}, mt)
    low = v.lower()
    assert method.replace("_", " ").lower() not in low or method == "NOT_ASSESSABLE"
    assert "modeled total" not in low and "_" not in v
    assert "valued at zero: valued at zero" not in low
    assert R.state_of(v) == method


def test_a_declared_public_genome_is_not_called_a_personal_file(monkeypatch):
    """Every public genome's findings-first cover said "This report was
    produced from a personal genomic file" under the label "Public benchmark
    genome" once the runner declared its provenance."""
    from core import input_provenance as ip
    from report import findings_first as ff
    ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK, attested_by="a public release",
                                 source_note="PGP-HMS sample huX."))
    try:
        note = ff._input_note()
        assert "personal genomic file" not in note and "public benchmark" in note
        ip.record(ip.InputProvenance())
        assert "handled as personal" in ff._input_note()     # unknown stays personal
    finally:
        ip.reset()


@pytest.mark.parametrize("v,places,shown", [(0.09, 0, "$0.09"), (0.0023, 2, "$0.0023"),
                                            (-0.49, 0, "-$0.49"), (0.0, 0, None), (5.0, 0, None),
                                            (0.5, 0, "$0.50"), (0.004, 2, "$0.0040")])
def test_every_renderer_formatter_keeps_a_nonzero_amount(v, places, shown):
    """report.html's ledger table and modeled-total rows printed irinotecan's
    $0.09 as "$0" and a $0.0023 cost term as "$0.00": the renderer's own
    local formatters, beside the shared one already fixed."""
    from report.renderers import _never_false_zero
    assert _never_false_zero(v, places) == shown


def test_a_per_event_value_never_enters_the_scenario_uplift():
    """All 18 rapid metabolizers printed a '$1,063' highest-defensible uplift:
    the value per primary PCI set against an expected $0 (review 2026-09-28)."""
    from test_deescalation_conditional_2026_09_27 import _build as _deesc
    out = _deesc("Rapid Metabolizer (RM)", "CYP2C19 Rapid Metabolizer (RM) (clopidogrel)")
    sh = out.get("scenario_high") or {}
    assert not any("deescalation" in str(c.get("decision")) or "primary PCI" in str(c.get("label"))
                   for c in sh.get("components") or ())


# ── the independent review, 2026-09-28 ───────────────────────────────────
def test_the_ryr1_value_per_anesthetic_carries_its_sign_assumption(monkeypatch):
    # the producer route names no variant; this pins the value path of an
    # EMHG-listed variant (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "ryr1_emhg_outcome", lambda rows: None)
    """'$55 · EVIDENCE-QUALIFIED' once an anesthetic arises (hu04B1AE): the
    status was computed before the carrier-prevalence assumption the sign
    rests on was added."""
    from test_monetization_pathways_2026_09_26 import _mt
    mt = _mt([("RYR1", "Malignant_hyperthermia_susceptibility")], "male", 45)
    (d,) = [x for x in mt["decisions"] if x["decision"] == "ryr1_anesthesia"]
    assert d["if_exposed_status"] not in MT.EVIDENCE_SUPPORTED


def test_the_antidepressant_expected_value_needs_its_genes_drugs(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    """The exposure is citalopram starts (CPIC: CYP2C19); a CYP2D6-only
    finding gets the value once an antidepressant arises, never an expected
    value borrowed from another gene's drug."""
    from test_modeled_total import _build, _pgx_row
    out = _build([], [_pgx_row("CYP2D6", "codeine", phenotype="Poor Metabolizer (PM)")])
    (d,) = [x for x in out["decisions"] if x["decision"].startswith("antidepressant")]
    assert d["nmb"] is None and d["today_missing"] and d["value_if_exposed"] > 0
    out2 = _build([], [_pgx_row("CYP2C19", "sertraline")])
    (d2,) = [x for x in out2["decisions"] if x["decision"].startswith("antidepressant")]
    assert d2["nmb"] > 0


def test_a_relatives_cascade_carries_its_rows_age_caveat():
    """The Lynch cascade card said 'supported: every model input sourced at the
    assumed age' while the carrier row from the same age-30 source row said
    'age at identification'."""
    mt = _build([{"kind": "coi", "gene": "MSH2", "label": "MSH2 pathogenic",
                  "coi_key": "Colorectal", "condition": "Colorectal",
                  "econ_inert": False, "clinical_state": ""}], sex="female")
    (c,) = [o for o in mt["other_beneficiaries"] if o["key"] == "carrier_lynch_cascade"]
    assert "age at identification" in {i["name"] for i in c["inputs"]}
    assert c["status"] not in MT.EVIDENCE_SUPPORTED


def test_one_source_one_cascade_value_for_women_and_men():
    """Guzauskas 2020: 25 and 27 QALYs per 100,000 without cascade at 30 and 45
    (as quoted for the men's rows); the women's rows rounded them to 30."""
    from econ import brca_men as BM
    (w,) = [c for c in MT.CARRIER_VALUES if c.key == "carrier_hboc"]
    men = {a: q for a, _c, q in BM.CASCADE_ROWS}
    for age, q, _cost in w.cascade:
        assert q == pytest.approx(men[age])


def test_the_deescalation_value_states_its_terms():
    """The card said 'ΔQALY not reported separately; the row declares no
    inputs' beside 0.00898 QALY and -$164.52."""
    from test_deescalation_conditional_2026_09_27 import _build as _deesc
    out = _deesc("Rapid Metabolizer (RM)", "CYP2C19 Rapid Metabolizer (RM) (clopidogrel)")
    (c,) = [x for x in out["conditional"] if x["decision"] == "cyp2c19_p2y12_deescalation"]
    assert c["health"]["dqaly"] == pytest.approx(0.00898) and c["inputs"]
    # restated to the price year (release review, 2026-09-28): $1,062.52 before
    assert c["value_if_context"] == pytest.approx(1232.16, abs=0.01)   # 1,043.43 in 2019 dollars; the 2026 NADAC price is not restated (D-038)


def test_the_public_framing_is_used_only_for_a_declared_public_genome():
    from core import input_provenance as ip
    try:
        ip.record(ip.InputProvenance(kind=ip.PUBLIC_BENCHMARK))
        assert MT._findings_phrase() == ("genomic findings identified from publicly "
                                         "available research datasets")
        ip.record(ip.InputProvenance())
        assert "public" not in MT._findings_phrase()
    finally:
        ip.reset()


def test_a_finding_routed_to_an_unquantified_decision_does_not_claim_a_price():
    """SLCO1B1 rows said 'priced by the clinical decision it changes' after
    that decision became actionable-unquantified (the auditor's claims
    checker: 6 rows in 6 genomes)."""
    from test_modeled_total import _build, _pgx_row
    out = _build([], [_pgx_row("SLCO1B1", "simvastatin",
                               label="SLCO1B1 Intermediate Function (IM-like) (simvastatin)")])
    rows = [e for e in out["excluded"] if "SLCO1B1" in (e.get("genes") or ())]
    assert rows and not any(e["reason"] == MT.EXCL_BY_DECISION for e in rows)
    assert len(rows) == 1              # one row per finding


def test_a_drug_duplicate_claim_names_the_model_that_counts(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    """Amitriptyline's duplicate claim named the antidepressant model that was
    not selected (the auditor's checker: 5 genomes)."""
    from test_modeled_total import _build, _pgx_row
    out = _build([], [_pgx_row("CYP2C19", "sertraline")])
    counted = {d["decision"] for d in out["decisions"]}
    for drug in ("citalopram", "sertraline", "amitriptyline"):
        assert MT.DRUG_DECISION[drug] in counted, drug


def test_the_curated_count_counts_only_rows_still_valued():
    """HG003: '2 are still valued from the curated per-finding tables' above a
    table where every row was 'not valued' after the reconciliation."""
    from econ import per_finding_reconcile as R
    er = {"n_curated_valued": 2, "findings_with_economics": [
        {"finding": "G6PD deficiency", "gene": "G6PD", "registry_basis": "curated"},
        {"finding": "Other curated", "gene": "ZZZ9", "registry_basis": "curated"}]}
    mt = {"available": True, "decisions": [], "conditional": [], "no_change_in_care": [],
          "excluded": [{"label": "G6PD Deficiency affected", "genes": ["G6PD"],
                        "method": "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR", "reason": "CPIC"}]}
    R.reconcile(er, mt)
    assert er["n_curated_valued"] == 1


# ── the re-verification, 2026-09-28 ───────────────────────────────────────
def test_a_non_preference_qaly_ranks_below_a_cost_utility_model_by_a_written_rule(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    """N1: the antidepressant model was selected by how its caveats were named;
    the rule is now explicit: validity before fit and before assumption counts."""
    from test_modeled_total import _build, _pgx_row
    out = _build([], [_pgx_row("CYP2C19", "sertraline")])
    rec = [r for r in out["selection"] if r["decision_key"] == "antidepressant_selection"][0]
    alt = [c for c in rec["considered"] if c["decision"] == "antidepressant_selection"][0]
    assert "not a preference-based QALY" in alt["reason"]
    sel = [c for c in rec["considered"] if c["role"] == MT.ROLE_SELECTED][0]
    assert sel["decision"] == "antidepressant_long_horizon"


def test_a_not_calculated_decision_does_not_honour_a_duplicate_claim(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    """N3 (HG003): a CYP2C19 rapid metabolizer's amitriptyline row stayed
    'counted elsewhere' because a NOT CALCULATED antidepressant row (routed by
    CYP2D6 only) counted as priced."""
    from test_modeled_total import _build, _pgx_row
    out = _build([], [_pgx_row("CYP2D6", "codeine", phenotype="Poor Metabolizer (PM)"),
                      _pgx_row("CYP2C19", "clopidogrel", phenotype="Rapid Metabolizer (RM)"),
                      {"kind": "pgx", "gene": "CYP2C19", "drug": "", "registry_basis": "hypothetical",
                       "finding": "CYP2C19 — top-drug actionable (amitriptyline)"}])
    (e,) = [x for x in out["excluded"] if "amitriptyline" in x["label"]]
    assert e["method"] == "ACTIONABLE_FINDING_NO_ECONOMIC_ANCHOR" and "PMID 27997040" in e["reason"]


def test_a_drug_row_never_takes_another_drugs_context_value():
    from econ import per_finding_reconcile as R
    mt = {"available": True, "decisions": [], "excluded": [], "no_change_in_care": [],
          "conditional": [{"decision": "cyp2c19_p2y12_deescalation", "label": "de-escalation",
                           "genes": ["CYP2C19"], "context": "primary PCI"}]}
    v = R.verdict_for({"finding": "CYP2C19 — top-drug actionable (amitriptyline)",
                       "gene": "CYP2C19"}, mt)
    assert not (v or "").count("valued only in a stated clinical context")


def test_one_number_one_tier_and_the_carrier_status_reads_its_caveats():
    from test_monetization_pathways_2026_09_26 import _mt
    # closure pass 2026-09-28: no figure-read age remains; at 45 the FH value
    # is not quantified (its QALY would be back-calculated from a held cost)
    mt = _mt([("LDLR", "Hypercholesterolemia,_familial,_1")], "female", 45)
    assert not [x for x in mt["decisions"] if x["decision"] == "carrier_fh"]
    assert any("Spencer 2022 prints QALYs and costs at screening ages 20 and 35"
               in str(e.get("reason")) for e in mt["excluded"])


def test_the_antidepressant_range_is_centred_on_its_estimand():
    from econ import modeled_uncertainty as MU
    assert MU.RANGES["antidepressant_long_horizon"]["qaly"][0] == pytest.approx(
        MT.DECISIONS["antidepressant_long_horizon"].dqaly)


def test_a_cpic_standard_dose_phenotype_is_a_sourced_zero():
    """CYP3A5 non-expressers were 'actionable, no economic anchor'; CPIC starts
    them at the standard recommended dose (vendored PA166124619)."""
    from test_modeled_total import _build
    out = _build([], [{"kind": "pgx", "gene": "CYP3A5", "drug": "", "registry_basis": "hypothetical",
                       "phenotype": "Non-expressor (PM)",
                       "finding": "CYP3A5 Non-expressor (PM) (tacrolimus)"}])
    rows = [x for x in out["excluded"] if "CYP3A5" in x["label"]]
    assert rows and all(x["method"] == "ZERO_DECISION_DELTA" for x in rows)


def test_section_e_does_not_list_a_value_section_c_quantifies():
    # an HCM carrier: Bennette's value is conditional on a family-history
    # context, so it is in section C (the Lynch fixture no longer has a
    # conditional Bennette row: review round 2, 2026-09-28)
    mt = MT.build(disease_rows=[{"kind": "coi", "gene": "MYBPC3",
                                 "label": "MYBPC3 pathogenic (hypertrophic cardiomyopathy)",
                                 "coi_key": "Hypertrophic cardiomyopathy",
                                 "condition": "Hypertrophic cardiomyopathy",
                                 "econ_inert": False, "clinical_state": ""}],
                  fwe_rows=[], pgx_table={}, evidence_haircut=lambda *a, **k: 1.0,
                  wtp=WTP, test_cost=599.0, age=45, sex="male")
    assert any("Bennette" in c["label"] for c in mt["conditional"])
    t = _render(mt)
    e = t[t.find("E. Actionable pathways"):t.find("F. Valued at zero")]
    # section E may NAME the conditional decision in the reason it gives (final correction, 2026-10-23: each unquantified pathway now says why),
    # but it lists no figure for it: the conditional value stays in section C
    assert "$" not in e and "unquantified" in e
    assert e.index("MYBPC3") < e.index("Bennette")             # the finding leads its own line; the decision is named only inside its reason


def test_a_cost_term_states_its_own_price_year():
    """R21, then the release review (2026-09-28): the de-escalation drug price
    is in the same year as every other row and the page says so; the index is
    an input of its own. Since D-038 that year is 2026, the NADAC price's own
    year, so the factor is 1 (it was restated to 2019 with the 2024 index)."""
    from test_deescalation_conditional_2026_09_27 import _build as _deesc
    mt = _deesc("Rapid Metabolizer (RM)", "CYP2C19 Rapid Metabolizer (RM) (clopidogrel)")
    t = _render(mt)
    i = t.find("clopidogrel instead of")
    assert "(2026 USD" in t[i:i + 500] and "(2019 USD" not in t
    (c,) = [x for x in mt["conditional"] if x["decision"] == "cyp2c19_p2y12_deescalation"]
    assert c["cost_price_year"] == MT.PRICE_YEAR == 2026
    assert c["health"]["dcost_2019"] == pytest.approx(-4 * 41.13, abs=0.01)
    names = {i["name"] for i in c["inputs"]}
    assert any(n.startswith("medical-care price index 2026 to the model's price year") for n in names)
    assert {"source discount rate", "QALY per patient tested, not per non-carrier"} <= names


def test_a_registered_range_equal_to_the_cent_is_stated_once():
    """hu85ADFB abacavir: a registered range whose stored percentiles are both
    $0.01 printed as '$0.01 to $0.01'."""
    from report.renderers import _draw_band
    fmt = lambda v: f"${v:,.0f}"
    t = _draw_band(None, None, 0.01, 0.01, fmt, ["abacavir"], [])
    assert not re.search(r"(\\$[\\d,.]+) (?:to|and) \\1(?![\\d,])", t)
    assert "narrower than a cent" in t


def test_a_cent_sized_value_never_prints_its_range_as_x_to_x(monkeypatch):
    # generic machinery, exercised on a decision the applicability table now
    # moves to the testing-strategy ledger; the table is off here and pinned in
    # tests/unit/test_closure_2026_09_28.py (closure pass 2026-09-28)
    monkeypatch.setattr(MT, "PERSON_APPLICABILITY", {})
    """hu85ADFB: 'abacavir: $0.01 ... 5th to 95th percentile $0.01 to $0.01'."""
    from test_modeled_total import _pgx_row
    out = _build(fwe_rows=[_pgx_row("HLA-B*57:01", "abacavir", phenotype="Positive")])
    assert out["uncertainty"]["rows"]["abacavir"]["p05"] == out["uncertainty"]["rows"]["abacavir"]["p95"]
    t = _render(out)
    assert not re.search(r"(\\$[\\d,.]+) (?:to|and) \\1(?![\\d,])", t)
    assert "narrower than a cent here" in t
