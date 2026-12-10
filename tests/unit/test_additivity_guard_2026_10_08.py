# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The additivity guard on the modeled total (2026-10-08, `econ.additivity`).

WHAT IS PINNED, AND WHY IT IS NOT ONE TEST. A guard that refuses sums can fail
in two opposite ways, and each is its own defect:

  * it lets two rows that credit one consequence be added (double counting), or
    adds rows whose declared bases contradict (a screening value beside
    post-sequencing values, one discount rate beside another);
  * it refuses a sum that is legitimate (disjoint windows of one outcome,
    different horizons for different outcomes, a cost-saving row beside a QALY
    row, an axis a source simply does not state), erasing a total a reader is
    entitled to.

So the positive cases come first and are held to the CENT: an additive set's
total is the same expression the model has always used. The negative cases then
show a refusal is specific (it names the rows and the reason), that it returns
None and never $0 through every consumer, and that the numbers on the rows
themselves do not move.

Synthetic inputs only; no genome is involved.
"""
from __future__ import annotations

import ast
import pathlib
import re

import pytest

from econ import additivity as A
from econ import modeled_identity as MI
from econ import modeled_total as MT
from econ import params as ep
from econ.value_of_information import _evidence_haircut

# The threshold is read from the registry (one price year, 2026), never typed.
WTP = float(ep.value("wtp_per_qaly"))

ROOT = pathlib.Path(__file__).resolve().parents[2]

PGX_TABLE = {"CYP2C19": {"p_rx": 0.10, "p_adr": 0.20, "rrr": 0.34,
                         "adr_cost": 30_000, "qaly_gain": 0.35}}


# ── fixtures for `assess`: rows that carry their own identity and context ───

def ident(intervention="i1", outcome="o1", *, window="", role="PRIMARY",
          construct=A.CONSTRUCT):
    return {"pathway_id": f"t:{intervention}", "intervention_id": intervention,
            "clinical_outcome_id": outcome + (f"@{window}" if window else ""),
            "construct": construct, "role": role, "window": window,
            "source": "AUTHORITATIVE_MODEL_SPEC"}


def ctx(*, setting="US, payer perspective", discount=0.03, stage=MI.STAGE_ACTING,
        horizon="lifetime"):
    return {"setting": setting, "source_discount_rate": discount, "stage": stage,
            "source_horizon": horizon}


def row(label, nmb, identity=None, context=None, **kw):
    r = {"decision": label, "label": label, "nmb": float(nmb),
         "cost_price_year": 2019, "identity": identity,
         "model_context": context if context is not None else ctx()}
    r.update(kw)
    return r


def kinds(v):
    return sorted({c["kind"] for c in v["conflicts"]})


# ════════════════════════════════════════════════════════════════════════════
# 1. LEGITIMATE AGGREGATION IS ADDED, TO THE CENT
# ════════════════════════════════════════════════════════════════════════════

def test_disjoint_windows_of_one_outcome_are_one_value_not_a_double_count():
    """A lifetime drug decision is published as its first 10 years and the
    years after (`_lifetime_split`: v_life - v_10). The declared disjoint pair
    is two consequences, so the set is additive and the total is exact."""
    rows = [row("d_first", 10.25, ident(outcome="event", window="first_10y")),
            row("d_after", 32.5, ident(outcome="event", window="after_10y"))]
    v = A.assess(rows)
    assert v["additive"], v["conflicts"]
    assert A.total(rows, v) == sum(float(r["nmb"]) for r in rows) == 42.75
    assert v["disclosed"]["windows"] == ["after_10y", "first_10y"]


def test_different_outcomes_over_different_horizons_are_added_and_disclosed():
    """A 5-year value for one outcome and a lifetime value for another are
    different consequences. Horizons are DISCLOSED; they refuse only as an
    overlap in time on one outcome."""
    rows = [row("a", 100.0, ident("i1", "o1"), ctx(horizon="5 years", discount=None)),
            row("b", 250.0, ident("i2", "o2"), ctx(horizon="lifetime", discount=None)),
            row("c", -40.0, ident("i3", "o3"), ctx(horizon="20 years", discount=None))]
    v = A.assess(rows)
    assert v["additive"]
    assert A.total(rows, v) == 310.0
    assert v["disclosed"]["horizons"] == ["20 years", "5 years", "lifetime"]


def test_a_cost_saving_decision_and_a_qaly_decision_add():
    """Valid non-overlapping costs and QALYs: one decision is worth its money
    (a saving, no QALY), another its health (QALYs, no cost). Different
    interventions and outcomes, the same QALY-based net monetary benefit."""
    saving = row("cost_only", 80.0, ident("generic_switch", "drug_spend"),
                 health={"dqaly": 0.0, "dcost_2019": -80.0})
    health = row("qaly_only", 1200.0, ident("screening", "cancer_death"),
                 health={"dqaly": 0.012, "dcost_2019": 0.0})
    v = A.assess([saving, health])
    assert v["additive"], v["conflicts"]
    assert A.total([saving, health], v) == 1280.0


def test_an_axis_a_source_does_not_state_is_disclosed_and_never_a_conflict():
    """Three-valued: unstated is not 'compatible' (an invention) and not
    'incompatible' (an erasure). One row states 3%, the others state nothing."""
    rows = [row("a", 10.0, ident("i1", "o1"), ctx(discount=0.03, setting=None)),
            row("b", 20.0, ident("i2", "o2"), ctx(discount=None, setting=None, stage=None)),
            row("c", 30.0, ident("i3", "o3"), {"setting": None})]
    v = A.assess(rows)
    assert v["additive"]
    un = v["disclosed"]["unstated"]
    assert un["discount_rate"] == 2 and un["perspective"] == 3 and un["stage"] == 2


def test_a_source_that_did_not_count_cost_reductions_is_a_disclosure_not_a_perspective():
    """'cost reduction not counted' is a SCOPE LIMIT a source states about
    itself, not a different perspective: it must not refuse a sum beside a
    payer-perspective row (it appears beside one in every public run)."""
    partial = row("trial", 50.0, ident("i1", "o1"),
                  ctx(setting="Greece (trial); cost reduction not counted",
                      discount=None))
    payer = row("payer", 70.0, ident("i2", "o2"),
                ctx(setting="Germany, payer perspective", discount=None))
    v = A.assess([partial, payer])
    assert v["additive"], v["conflicts"]
    assert v["disclosed"]["cost_scope_partial_rows"] == ["trial"]
    assert A.perspective_of("Greece (trial); cost reduction not counted") is None
    assert A.cost_scope_of("Greece (trial); cost reduction not counted") == A.COST_SCOPE_PARTIAL


def test_the_pooled_engine_rows_add_to_decisions_at_the_engines_own_rate():
    engine = {"condition": "Alzheimer", "label": "pool", "nmb": 55.5}
    dec = row("carrier_x", 44.5, ident("i2", "o2"), ctx(discount=0.03))
    v = A.assess([engine, dec], engine_rate=0.03)
    assert v["additive"] and A.total([engine, dec], v) == 100.0
    assert v["disclosed"]["engine_rows"] == ["pool"]


def test_a_zero_row_cannot_double_count_and_is_never_in_question():
    zero = row("measured_null", 0.0, None)            # no identity, no value
    real = row("real", 12.0, ident("i1", "o1"))
    v = A.assess([zero, real])
    assert v["additive"] and v["disclosed"]["zero_rows_skipped"] == 1
    assert A.total([zero, real], v) == 12.0


def test_every_classified_setting_is_pinned():
    """The perspective table is a fixed keyword table; every setting the engine
    transcribes is classified by THIS test, so a new setting forces a decision
    instead of being classified silently (the module's own claim)."""
    got = {k: A.perspective_of(c.get("setting")) for k, c in MI.MODEL_CONTEXT.items()}
    hs = A.PERSPECTIVE_HEALTH_SYSTEM
    expect_health = {"carrier_lynch_b45", "carrier_hboc_b45", "carrier_mh_b45",
                     "carrier_hcm_b45", "carrier_arvc_b45", "carrier_lqt_b45",
                     "hboc_relatives_cascade", "irinotecan", "carrier_hh_male",
                     # the HFE homozygote's second model, de Graaff's published parameters beside the calibrated row that leads (A19,
                     # 2026-11-24): the same government perspective, so the same class
                     "carrier_hh_male_degraaff",
                     # the sources of these three state a US health-care sector perspective (final correction, 2026-10-23: the reports
                     # printed "perspective: US"); classifying them changes no sum, because no row declares another perspective
                     "carrier_lynch", "carrier_hboc", "carrier_fh"}
    # the engine-built Lynch contexts price Medicare-based costs from the health-care sector, and say so (final correction,
    # 2026-10-24: the reports had printed "perspective: US" with the perspective unstated); no row declares another perspective
    expect_health |= {f"carrier_lynch_{g}_{s}" for g in ("mlh1", "msh2", "msh6", "pms2") for s in ("male", "female")}
    assert {k for k, v in got.items() if v == hs} == expect_health
    # no engine row declares a societal perspective today: the class is a tripwire
    assert not [k for k, v in got.items() if v == A.PERSPECTIVE_SOCIETAL]
    # nothing is guessed: a setting with no keyword is unstated
    assert got["antidepressant_selection"] is None and got["carrier_lynch"] == hs
    # the contexts `context()` builds from a decision-name PREFIX are settings too:
    # BRCA2 pancreatic surveillance (US health-care sector, 3%) and BRCA2 prostate
    # screening (UK NHS, 3.5%: the row behind the one real current-build refusal)
    for name, rate in (("carrier_brca2_pancreas_surveillance", 0.03),
                       ("carrier_brca2_prostate_biennial", 0.035)):
        c = MI.context({"decision": name, "strategy": "s"})
        assert A.perspective_of(c["setting"]) == hs and c["source_discount_rate"] == rate, name
    assert A.perspective_of("a societal perspective incl. productivity") == A.PERSPECTIVE_SOCIETAL


# ════════════════════════════════════════════════════════════════════════════
# 2. DOUBLE COUNTING AND INCOMPATIBLE BASES ARE REFUSED, SPECIFICALLY
# ════════════════════════════════════════════════════════════════════════════

def test_two_rows_crediting_one_consequence_are_refused_and_named():
    """Overlapping benefits: the same (intervention, outcome) twice. The
    repository's own duplicate-credit authority decides, and the verdict names
    both rows."""
    rows = [row("model_a", 500.0, ident("statin", "cvd_event")),
            row("model_b", 300.0, ident("statin", "cvd_event"))]
    v = A.assess(rows)
    assert not v["additive"] and "duplicate_credit" in kinds(v)
    assert A.total(rows, v) is None                       # never 0.0
    assert {"model_a", "model_b"} <= set(v["conflicts"][0]["rows"])
    assert "Not summed" in A.refusal_text(v) and "duplicate credit" in A.refusal_text(v)


def test_a_windowless_row_beside_a_windowed_one_is_an_overlap():
    rows = [row("lifetime", 900.0, ident("i1", "event")),
            row("first10", 300.0, ident("i1", "event", window="first_10y"))]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["overlap"]
    assert "windowless row beside a windowed one" in v["conflicts"][0]["detail"]


def test_windows_that_are_not_a_declared_pair_are_an_overlap():
    rows = [row("w10", 300.0, ident("i1", "event", window="first_10y")),
            row("w5", 150.0, ident("i1", "event", window="first_5y"))]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["overlap"]
    assert "not a declared disjoint pair" in v["conflicts"][0]["detail"]


def test_the_declared_disjoint_pair_is_the_only_one():
    assert set(MI.DISJOINT_WINDOWS) == {frozenset({"first_10y", "after_10y"})}


def test_a_pooled_disease_owned_by_a_carrier_decision_in_the_same_sum_is_refused():
    pool = {"condition": "BreastOvarian", "label": "breast/ovarian pool", "nmb": 20.0}
    carrier = row("carrier_hboc", 700.0, ident("surgery", "hboc"))
    owners = {"BreastOvarian": "carrier_hboc"}
    v = A.assess([pool, carrier], disease_owners=owners, engine_rate=0.03)
    assert not v["additive"] and kinds(v) == ["overlap"]
    assert "priced twice" in v["conflicts"][0]["detail"]
    # the same pool with no owner in the set is a separate disease: additive
    assert A.assess([pool, carrier], disease_owners={}, engine_rate=0.03)["additive"]


@pytest.mark.parametrize("kw,kind", [
    (dict(role="BENCHMARK_ALTERNATE"), "role"),
    (dict(role="NON_AGGREGATABLE"), "role"),
    (dict(construct="NPV_BENEFIT_MINUS_SPEND"), "construct"),
])
def test_a_row_that_cannot_enter_a_subtotal_is_refused(kw, kind):
    rows = [row("ok", 10.0, ident("i1", "o1")), row("bad", 20.0, ident("i2", "o2", **kw))]
    v = A.assess(rows)
    assert not v["additive"] and kind in kinds(v)
    assert [b["row"] for b in v["barred_rows"]] == ["bad"]


def test_relatives_value_is_not_the_persons():
    rows = [row("person", 10.0, ident("i1", "o1")),
            row("relatives", 99.0, ident("cascade_testing_of_relatives", "o1@relatives"))]
    v = A.assess(rows)
    assert not v["additive"] and "population" in kinds(v)


def test_a_cost_of_unknown_price_year_is_in_no_constant_dollar_sum_but_has_its_own():
    rows = [row("nominal_a", 10.0, ident("i1", "o1"), cost_price_year="unknown"),
            row("nominal_b", 5.0, ident("i2", "o2"), cost_price_year="unknown")]
    assert "price_year" in kinds(A.assess(rows))
    own = A.assess(rows, nominal=True)         # the labeled nominal sum itself
    assert own["additive"] and A.total(rows, own) == 15.0


def test_declared_discount_rates_that_differ_are_refused_and_stated():
    rows = [row("us", 100.0, ident("i1", "o1"), ctx(discount=0.03)),
            row("uk", 50.0, ident("i2", "o2"), ctx(discount=0.035))]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["discount_rate"]
    assert v["basis"]["discount_rate"] == [0.03, 0.035]
    assert "not commensurable" in v["conflicts"][0]["detail"]


def test_a_row_that_contradicts_its_own_discount_rate_is_refused():
    r = row("self", 10.0, ident("i1", "o1"), ctx(discount=0.03),
            inputs=[{"name": A.SOURCE_DISCOUNT_INPUT, "value": 0.015}])
    v = A.assess([r])
    assert not v["additive"] and "discount_rate" in kinds(v)


def test_a_screening_value_beside_post_sequencing_values_is_never_silently_mixed():
    rows = [row("post", 100.0, ident("i1", "o1"), ctx(stage=MI.STAGE_ACTING, discount=None)),
            row("screen", 40.0, ident("i2", "o2"), ctx(stage=MI.STAGE_SCREENING, discount=None))]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["stage"]
    assert A.stage_class_of(MI.STAGE_RETURN) == A.stage_class_of(MI.STAGE_ACTING)


def test_a_societal_perspective_beside_a_payer_one_is_refused():
    rows = [row("payer", 100.0, ident("i1", "o1"), ctx(setting="US, payer perspective", discount=None)),
            row("societal", 40.0, ident("i2", "o2"), ctx(setting="US, societal perspective", discount=None))]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["perspective"]


def test_the_basis_policy_is_one_visible_switch_and_a_disclosure_is_reported():
    rows = [row("us", 100.0, ident("i1", "o1"), ctx(discount=0.03)),
            row("uk", 50.0, ident("i2", "o2"), ctx(discount=0.035))]
    v = A.assess(rows, basis_refuses=frozenset({"perspective", "stage"}))
    assert v["additive"]
    (d,) = v["disclosed"]["basis_differences"]
    assert d["kind"] == "discount_rate" and set(d["rows"]) == {"us", "uk"}
    assert set(A.BASIS_REFUSES) == {"discount_rate", "perspective", "stage"}


# ── rows with no authored identity: the evidence tier fails closed ─────────

def test_an_unverifiable_row_refuses_under_the_evidence_policy_and_is_disclosed_under_research():
    unknown = row("no_pair", 25.0, None)
    known = row("known", 75.0, ident("i1", "o1"))
    v = A.assess([unknown, known], unverifiable=A.UNVERIFIABLE_REFUSE)
    assert not v["additive"] and kinds(v) == ["unverifiable_identity"]
    assert [b["row"] for b in v["barred_rows"]] == ["no_pair"]
    v = A.assess([unknown, known], unverifiable=A.UNVERIFIABLE_DISCLOSE)
    assert v["additive"] and v["disclosed"]["unverifiable_rows"] == ["no_pair"]
    assert A.total([unknown, known], v) == 100.0
    assert A.UNVERIFIABLE_BY_TIER == {"evidence": "refuse", "research": "disclose"}


# ── what a refusal still shows, and that it can never raise ────────────────

def test_a_refusal_keeps_the_legitimate_subtotals_visible():
    rows = [row("a3", 100.0, ident("i1", "o1"), ctx(discount=0.03)),
            row("b3", 20.0, ident("i2", "o2"), ctx(discount=0.03)),
            row("c5", 7.0, ident("i3", "o3"), ctx(discount=0.05)),
            row("bad", 9.0, ident("i4", "o4", role="BENCHMARK_ALTERNATE"), ctx(discount=0.03))]
    v = A.assess(rows)
    assert not v["additive"]
    by = {g.get("discount_rate"): g for g in v["groups"]}
    assert by[0.03]["value"] == 120.0 and by[0.03]["rows"] == ["a3", "b3"]
    assert by[0.05]["value"] == 7.0
    assert [b["row"] for b in v["barred_rows"]] == ["bad"]        # in no subtotal
    # a subtotal that itself overlaps is not offered as a number
    dup = A.assess([row("x", 1.0, ident("i1", "o1"), ctx(discount=0.03)),
                    row("y", 2.0, ident("i1", "o1"), ctx(discount=0.03)),
                    row("z", 3.0, ident("i9", "o9"), ctx(discount=0.05))])
    assert [g["value"] for g in dup["groups"] if g.get("discount_rate") == 0.03] == [None]


def test_the_guard_never_raises_into_a_build():
    v = A.assess([{"nmb": 5.0, "decision": "x", "identity": "garbage"},
                  {"nmb": 2.0, "decision": "y",
                   "identity": {"intervention_id": "a", "clinical_outcome_id": "b"}}])
    assert not v["additive"] and kinds(v) == ["guard_error"]
    assert A.total([], v) is None
    assert not A.assess(None)["additive"]                       # not even iterable


# ════════════════════════════════════════════════════════════════════════════
# 3. THROUGH THE REAL BUILD: NUMBERS UNCHANGED WHEN ADDITIVE, NONE WHEN NOT
# ════════════════════════════════════════════════════════════════════════════

def _pgx(label, gene, drug, phenotype):
    return {"kind": "pgx", "finding": label, "gene": gene, "drug": drug,
            "phenotype": phenotype, "registry_basis": "curated",
            "cea_effect_status": "RANDOMISED_CONCURRENT",
            "cea_parameter_status": "COST_AND_UTILITY_SOURCED",
            "canonical_benefit_id": f"benefit:pgx:{drug}"}


PANEL = [_pgx("CYP2C19 *2/*2", "CYP2C19", "clopidogrel", "Poor Metabolizer (PM)"),
         _pgx("DPYD", "DPYD", "fluorouracil", "Intermediate Metabolizer (IM)")]


def _panel_build(**kw):
    base = dict(disease_rows=[], fwe_rows=list(PANEL), pgx_table=PGX_TABLE,
                evidence_haircut=_evidence_haircut, wtp=WTP, test_cost=599.0,
                sex="female", age=50)
    base.update(kw)
    return MT.build(**base)


@pytest.fixture(scope="module")
def additive_build():
    return _panel_build()


def _tier_rows(out, tiers):
    return [r for k in ("conditions", "drug_response", "decisions") for r in out[k]
            if r["status"] in tiers and r.get("nmb")]


def test_an_additive_build_publishes_the_plain_sums_to_the_cent(additive_build):
    out = additive_build
    ev = _tier_rows(out, MT.EVIDENCE_SUPPORTED)
    res = _tier_rows(out, MT.RESEARCH)
    assert len(ev) == 2 and len(res) >= 3, "anti-vacuity: both tiers populated"
    assert out["evidence_supported_value"] == round(sum(float(r["nmb"]) for r in ev), 2)
    assert out["research_value"] == round(sum(float(r["nmb"]) for r in res), 2)
    assert out["nmb"] == round(out["evidence_supported_value"] + out["research_value"], 2)
    assert out["value_net_of_test"] == round(
        sum(float(r["nmb"]) for r in ev) - out["test_cost"], 2)
    assert out["not_summed"] == {}
    ad = out["additivity"]
    assert ad["evidence_supported"]["additive"] and ad["research"]["additive"]
    assert ad["combined"]["additive"]
    # the disjoint windows are what made the research set legitimate, and it says so
    assert set(ad["research"]["disclosed"]["windows"]) == {"first_10y", "after_10y"}


def test_the_guard_reads_the_same_identities_the_build_attaches_afterwards(additive_build):
    """`annotate` attaches identity AFTER the sums; the guard derives it from the
    same producers before. Re-assessing the finished rows must agree."""
    out = additive_build
    for tier, name in ((MT.EVIDENCE_SUPPORTED, "evidence_supported"), (MT.RESEARCH, "research")):
        rows = _tier_rows(out, tier)
        again = A.assess(rows, engine_rate=out["discount_rate"],
                         unverifiable=A.UNVERIFIABLE_BY_TIER[
                             "evidence" if name == "evidence_supported" else "research"])
        assert again["additive"] == out["additivity"][name]["additive"]
        assert again["disclosed"]["windows"] == out["additivity"][name]["disclosed"]["windows"]


def test_a_declared_discount_conflict_refuses_the_totals_through_the_build(monkeypatch):
    ok = _panel_build()
    monkeypatch.setitem(MI.MODEL_CONTEXT, "clopidogrel", MI._ctx(
        "p", "i", "c", "US", None, 0.03, "USD", 2016, MI.STAGE_RETURN, "carrier"))
    monkeypatch.setitem(MI.MODEL_CONTEXT, "dpyd", MI._ctx(
        "p", "i", "c", "US", None, 0.05, "USD", 2020, MI.STAGE_RETURN, "carrier"))
    out = _panel_build()
    # no total: None, never 0.0, in every published place
    for k in ("evidence_supported_value", "research_value", "nmb", "value_net_of_test",
              "nmb_on_sourced_parameters_only", "nmb_resting_on_defaults"):
        assert out[k] is None, k
    assert set(out["not_summed"]) >= {"evidence_supported_value", "research_value", "nmb",
                                      "value_net_of_test"}
    assert all("Not summed (discount rate)" in v for v in out["not_summed"].values())
    cov = out["coverage"]
    assert cov["positive_value_considered"] is None and cov["positive_value_fully_sourced"] is None
    assert cov["positive_value_research"] is None and cov["share_fully_sourced"] is None
    assert cov["research_value_excluded"] is None
    # an interval on a figure that does not exist is not published either
    u = out["uncertainty"]
    assert u["evidence"] is None and u["research"] is None
    assert u["p_evidence_positive"] is None and u["not_summed"] == ["evidence", "research"]
    # the rows themselves are untouched: every row keeps its own value
    for k in ("decisions",):
        assert [(r["decision"], r["nmb"]) for r in out[k]] == \
               [(r["decision"], r["nmb"]) for r in ok[k]]
    # and the legitimate part stays visible: one subtotal per declared rate
    g = {x["discount_rate"]: x for x in out["additivity"]["evidence_supported"]["groups"]}
    assert set(g) == {0.03, 0.05}
    assert g[0.03]["value"] == pytest.approx(
        next(r["nmb"] for r in ok["decisions"] if r["decision"] == "clopidogrel"))


def test_overlapping_benefits_through_the_build_are_refused_with_both_rows_named(monkeypatch):
    """Two decisions made to credit one (intervention, outcome): the evidence
    total of the first 10 years is refused as a duplicate credit, not added."""
    monkeypatch.setitem(MI.DECISION_PAIR, "dpyd", MI.DECISION_PAIR["clopidogrel"])
    out = _panel_build()
    assert out["evidence_supported_value"] is None
    v = out["additivity"]["evidence_supported"]
    assert "duplicate_credit" in kinds(v)
    assert len(v["conflicts"][0]["rows"]) == 2
    assert "Not summed (duplicate credit)" in out["not_summed"]["evidence_supported_value"]


def test_valid_non_overlapping_rows_still_add_through_the_build_after_the_same_edit(monkeypatch):
    """The control for the test above: give the second decision its OWN
    outcome and the set is additive again, to the cent."""
    monkeypatch.setitem(MI.DECISION_PAIR, "dpyd", ("some_other_intervention", "some_other_outcome"))
    out = _panel_build()
    assert out["additivity"]["evidence_supported"]["additive"]
    assert out["evidence_supported_value"] == round(
        sum(float(r["nmb"]) for r in _tier_rows(out, MT.EVIDENCE_SUPPORTED)), 2)


def test_an_unverifiable_row_in_the_evidence_tier_refuses_but_research_is_preserved(monkeypatch):
    monkeypatch.delitem(MI.DECISION_PAIR, "dpyd")
    out = _panel_build()
    assert out["evidence_supported_value"] is None
    assert kinds(out["additivity"]["evidence_supported"]) == ["unverifiable_identity"]
    # the research tier keeps every row it had and names the ones it cannot check
    assert out["research_value"] is not None
    assert out["additivity"]["research"]["additive"]
    assert out["additivity"]["research"]["disclosed"]["unverifiable_rows"]
    assert out["nmb"] is None, "the internal reconciliation sum includes a refused tier"


def _polygenic_panel_build():
    rows = [{"kind": "prs", "prs_percentile": 95.0, "condition": c, "finding": f"Elevated {c} polygenic risk",
             "category": "Polygenic Risk"}
            for c in ("Type 2 Diabetes", "Breast Cancer", "Coronary Artery Disease")]
    return MT.build(disease_rows=[], fwe_rows=rows, pgx_table=PGX_TABLE,
                    evidence_haircut=_evidence_haircut, wtp=WTP,
                    test_cost=599.0, sex="female", age=55)


def test_a_polygenic_panels_research_total_is_preserved_and_names_its_unverifiable_row(monkeypatch):
    # the type 2 diabetes decision had no authored identity before F1 (2026-10-23); with its pair removed the old behavior is pinned
    monkeypatch.delitem(MI.DECISION_PAIR, "t2d")
    out = _polygenic_panel_build()
    assert out["research_value"] >= 2101.0 + 902.0 - 0.01
    unv = out["additivity"]["research"]["disclosed"]["unverifiable_rows"]
    assert len(unv) == 1 and "lifestyle intervention" in unv[0]


def test_an_authored_polygenic_identity_leaves_no_unverifiable_row():
    """F1 (project flag, 2026-10-22; built 2026-10-23): every priced polygenic decision carries an authored (intervention, outcome) pair,
    so the ledger records the role the modeled total already gives it and the research total is checked, not merely preserved."""
    out = _polygenic_panel_build()
    assert out["research_value"] >= 2101.0 + 902.0 - 0.01
    assert not out["additivity"]["research"]["disclosed"]["unverifiable_rows"]
    assert out["additivity"]["research"]["additive"]


def test_a_hemochromatosis_homozygotes_research_total_is_not_summed_by_the_stage_rule():
    """The consequence of the project's 2026-09-28 rule, pinned so it is not a
    surprise: the HFE value is a genome-first SCREENING value (5%, government
    perspective), the drug rows are post-sequencing values. They answer
    different questions and are never silently mixed, so the research total of
    a C282Y-homozygous man beside any post-sequencing research row is refused,
    each stage keeps its own subtotal, and the evidence-supported total (which
    never held the HFE row) is untouched."""
    hom = {"kind": "coi", "gene": "HFE", "label": "HFE C282Y homozygous",
           "condition": "Hereditary Hemochromatosis",
           "clinical_state": "recessive_affected", "coi_key": "Pathogenic",
           "econ_inert": True, "econ_status": "econ_needs_state_specific_pathway"}
    without = _panel_build(sex="male", age=30)
    out = _panel_build(disease_rows=[hom], sex="male", age=30)
    hfe = next(d for d in out["decisions"] if d["decision"] == "carrier_hh_male")
    assert hfe["status"] in MT.RESEARCH and hfe["nmb"] > 0
    # A19 (2026-11-24; review B3): the row that leads is valued at the engine's own 3% (the source's 5% is the labeled
    # published-source row beside it, and keeps its own context)
    assert (hfe["model_context"]["stage"], hfe["model_context"]["source_discount_rate"]) == (
        MI.STAGE_SCREENING, 0.03)
    assert (MI.MODEL_CONTEXT["carrier_hh_male_degraaff"]["stage"], MI.MODEL_CONTEXT["carrier_hh_male_degraaff"][
        "source_discount_rate"]) == (MI.STAGE_SCREENING, 0.05)
    assert out["evidence_supported_value"] == without["evidence_supported_value"] is not None
    assert out["research_value"] is None and out["nmb"] is None
    v = out["additivity"]["research"]
    assert kinds(v) == ["stage"]
    assert "genome-first screening" in out["not_summed"]["research_value"]
    by = {g["stage"]: g for g in v["groups"]}
    assert set(by) == {A.STAGE_SCREENING, A.STAGE_POST_SEQUENCING}
    assert by[A.STAGE_SCREENING]["value"] == hfe["nmb"]
    assert by[A.STAGE_POST_SEQUENCING]["value"] == without["research_value"]


def test_the_sex_branches_compare_a_refused_total_as_a_value_not_an_order(monkeypatch):
    """`max` of a number and None is not a statement; a refused branch must not
    crash the build or invent a range."""
    monkeypatch.setitem(MI.MODEL_CONTEXT, "clopidogrel", MI._ctx(
        "p", "i", "c", "US", None, 0.03, "USD", 2016, MI.STAGE_RETURN, "carrier"))
    monkeypatch.setitem(MI.MODEL_CONTEXT, "dpyd", MI._ctx(
        "p", "i", "c", "US", None, 0.05, "USD", 2020, MI.STAGE_RETURN, "carrier"))
    out = _panel_build(sex=None)               # unresolved sex: both branches built
    assert out["evidence_supported_value"] is None
    assert out["evidence_supported_range_if_sex_unresolved"] is None


def test_the_uplift_is_not_summed_over_rows_that_may_not_be_added():
    mt = {"conditional": [], "selection": [
        {"decision_key": "d1", "considered": [
            {"role": MT.ROLE_SELECTED, "nmb": 10.0, "status": MT.STATUS_MODELLED, "label": "d1"},
            {"role": MT.ROLE_ALT_MODEL, "nmb": 30.0, "label": "d1 alt", "reason": "r"}]}]}
    ok = MT.highest_defensible_scenario(mt)
    assert ok["uplift"] == 20.0 and ok["uplift_not_summed"] is None
    no = MT.highest_defensible_scenario(mt, additive=False, not_summed_reason="Not summed (test).")
    assert no["uplift"] is None and no["uplift_not_summed"] == "Not summed (test)."
    assert no["components"] == ok["components"], "each component is still listed on its own"


def test_no_unguarded_sum_over_modeled_rows_is_left_in_the_module():
    """Structural tripwire. Every `sum(...)` over a row's `nmb` in
    `econ/modeled_total.py` is either one decision's own windows or sits behind
    an `econ.additivity` verdict. A new one fails here until it is routed
    through the guard (or deliberately added to this list with its reason)."""
    src = (ROOT / "econ" / "totals" / "modeled_total.py").read_text()
    tree = ast.parse(src)
    found = []

    class V(ast.NodeVisitor):
        stack: list[str] = []

        def visit_FunctionDef(self, n):
            self.stack.append(n.name)
            self.generic_visit(n)
            self.stack.pop()

        visit_AsyncFunctionDef = visit_FunctionDef

        def visit_Call(self, n):
            if isinstance(n.func, ast.Name) and n.func.id == "sum":
                text = ast.get_source_segment(src, n) or ""
                gen = n.args[0] if n.args else None
                counts = isinstance(gen, ast.GeneratorExp) and isinstance(gen.elt, ast.Constant)
                # a row's value, or the pediatric registry's payer cost (reported apart,
                # never a value to add); `sum(1 for ...)` only counts rows
                if ("nmb" in text or "payer_cost" in text) and not counts:
                    found.append((self.stack[-1] if self.stack else "<module>",
                                  re.sub(r"\s+", " ", text)))
            self.generic_visit(n)
    V().visit(tree)
    allowed = {
        # one decision's disjoint windows, summed to its own lifetime value
        ("_lifetime_split", 'sum(float(r_["nmb"]) for r_ in parts)'),
        # positive parts of a tier, taken only when that tier's verdict is additive
        ("_pos", 'sum(max(0.0, float(r.get("nmb") or 0.0)) for r in rs)'),
        # the per-drug rows' sum, taken only when their verdict is additive
        ("_uncertainty_and_sources", 'sum(float(d["nmb"] or 0.0) for d in _per_drug)'),
    }
    assert set(found) == allowed, (
        "a sum over row values is not routed through econ.additivity: "
        f"{sorted(set(found) ^ allowed)}")


# ════════════════════════════════════════════════════════════════════════════
# 4. EVERY CONSUMER: NOT SUMMED, NEVER $0
# ════════════════════════════════════════════════════════════════════════════

@pytest.fixture(scope="module")
def refused_scenario():
    """The reference scenario with two declared discount rates, so both
    published totals are refused; the real pipeline and the real renderers."""
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from tools.econ_reference_scenario import POOLED_APOE, artifacts, build
    mp = pytest.MonkeyPatch()
    mp.setitem(MI.MODEL_CONTEXT, "clopidogrel", MI._ctx(
        "p", "i", "c", "US", None, 0.03, "USD", 2016, MI.STAGE_RETURN, "carrier"))
    mp.setitem(MI.MODEL_CONTEXT, "allopurinol", MI._ctx(
        "p", "i", "c", "US", None, 0.05, "USD", 2016, MI.STAGE_RETURN, "carrier"))
    # THE VEHICLE NEEDS TWO SUMMED DECISIONS. The allopurinol decision books nothing in the modeled total since 2026-11-25 (it is stratum-blind: the coordinator's ruling, the NUDT15
    # rule), so the scenario has one evidence-supported decision and no second discount rate to conflict with. This test is about the additivity guard, not about that ruling, so it lifts
    # the rule for the fixture: the guard is exercised exactly as before.
    from econ.totals import modeled_total as _mt
    mp.delitem(_mt.NOT_ESTABLISHED_FOR_GENE, ("allopurinol", "HLA-B*58:01"))
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        b = build(apoe_genotype=POOLED_APOE)
        arts = dict(artifacts(b))
    finally:
        set_active_mode(prev)
        mp.undo()
    return b, arts


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_rendered_report_says_not_summed_and_never_prints_a_zero(refused_scenario):
    b, arts = refused_scenario
    mt = b["payload"].modeled_total
    assert mt["evidence_supported_value"] is None and mt["research_value"] is None
    html = arts["report.html"]
    i = html.find("Evidence-supported value of the findings")
    assert i >= 0, "the tile is still there, as a refusal"
    tile = _text(html[i: i + 2600])
    assert "not summed" in tile and "Not summed (discount rate)" in tile
    assert "no sum of them is published" in tile
    assert not re.search(r"\$-?0(?![\d,.])", tile), tile
    j = html.find("Modeled value of all findings")
    sec = _text(html[j: j + 40000])
    assert "Evidence-supported value not summed" in sec
    assert "Research value not summed" in sec
    assert "no interval is reported for a total that is not summed" in sec
    assert "Positive value in evidence-supported rows: not summed" in sec
    assert "The evidence-supported rows are not summed." in sec
    assert not re.search(r"Positive value in evidence-supported rows: 0 US dollars", sec)


def test_a_refused_total_has_no_anchored_entity_and_the_parity_audit_still_passes(refused_scenario):
    from report import econ_anchor as ea
    from tools import econ_parity as P
    b, arts = refused_scenario
    keys = {e.key for e in ea.modeled_total_entities(b["payload"])}
    for gone in ("d:MODELED_ON_SOURCED", "d:MODELED_ON_DEFAULTS", "d:MODELED_NET_OF_TEST",
                 "d:MODELED_UNC_EV_LOW", "d:MODELED_UNC_EV_HIGH", "d:MODELED_UNC_RES_LOW",
                 "d:MODELED_UNC_RES_HIGH"):
        assert gone not in keys, gone
    gates = P.audit(b, arts)["gates"]
    assert {gates[k] for k in ("ENTITY_LEVEL_PARITY", "SIGN_SENSITIVE_PARITY",
                               "RATIO_PARITY")} == {"PASS"}


def test_modeled_coverage_accepts_a_refusal_only_when_it_is_explained():
    from econ.qualified_surface import modeled_coverage
    base = {"conditions": [], "drug_response": [], "decisions": [], "sequencing_sunk": True,
            "test_cost": 599.0, "evidence_supported_value": None, "research_value": None}
    explained = dict(base, not_summed={"evidence_supported_value": "x", "research_value": "y"})
    c = modeled_coverage(explained, ())
    assert c["evidence_rows_sum"] is None and c["research_rows_sum"] is None and c["reconciles"]
    # a figure that is missing with no stated reason is a defect, not a pass
    assert not modeled_coverage(dict(base, not_summed={}), ())["reconciles"]
    # and an additive payload still reconciles to the cent
    ok = dict(base, evidence_supported_value=0.0, research_value=0.0, not_summed={})
    assert modeled_coverage(ok, ())["reconciles"]


def test_the_case_result_never_prints_a_refused_evidence_total_as_zero(monkeypatch):
    from econ import case_result as cr
    from report.case_result_html import render_case_html
    real = cr._engine_run

    def refused(record, wtp):
        out, row_, reading = real(record, wtp)
        out = dict(out, evidence_supported_value=None,
                   not_summed={"evidence_supported_value": "Not summed (test refusal)."})
        return out, row_, reading
    monkeypatch.setattr(cr, "_engine_run", refused)
    rec = cr.CaseRecord(label="SYN-1", gene="COL4A5", sex="male", age=8,
                        zygosity="hemizygous", classification="Pathogenic")
    r = cr.run_case(rec)
    assert r["headline"]["evidence_supported_value"] is None
    assert r["headline"]["evidence_supported_value_not_summed"] == "Not summed (test refusal)."
    row_ = re.search(r"<tr><th>Evidence-supported value</th><td>(.*?)</td></tr>",
                     render_case_html(r))
    assert row_ and "Not summed." in row_.group(1) and "$0" not in row_.group(1)


# ════════════════════════════════════════════════════════════════════════════
# 5. THE SUNK-COST FRAMING
# ════════════════════════════════════════════════════════════════════════════

def test_the_net_figure_declares_that_it_counts_observed_findings(additive_build):
    """`value_net_of_test` is this genome's findings less the price paid
    (retrospective). The repository's own vocabulary names that basis; the
    figure must never read as the prospective expectation for someone deciding
    whether to be sequenced."""
    from report.payload import AnalysisBasis
    assert str(MT.NET_OF_TEST_BASIS) == AnalysisBasis.OBSERVED_FINDINGS.value
    assert additive_build["value_net_of_test_basis"] == "observed_findings"
    assert str(MT.NET_OF_TEST_BASIS) != AnalysisBasis.PROSPECTIVE_EXPECTED_YIELD.value
    # unchanged number: the ex-post net figure is the findings less the test
    ev = _tier_rows(additive_build, MT.EVIDENCE_SUPPORTED)
    assert additive_build["value_net_of_test"] == round(
        sum(float(r["nmb"]) for r in ev) - 599.0, 2)


def _renderer_files():
    from report import renderers
    return [p.relative_to(ROOT).as_posix() for p in renderers.source_files()]


_RENDERER_FILES = _renderer_files()
_BANNED = ("not yet sequenced", "has not bought", "for someone not yet", "who has not bought")


@pytest.mark.parametrize("path", ["econ/totals/modeled_total.py", *_RENDERER_FILES,
                                  "report/econ_anchor.py", "econ/research/case_result.py",
                                  "tests/unit/test_modeled_total.py"])
def test_no_surface_calls_the_net_figure_a_value_for_someone_not_yet_sequenced(path):
    text = (ROOT / path).read_text().lower()
    for phrase in _BANNED:
        assert phrase not in text, f"{path}: {phrase!r}"


def test_the_rendered_net_figure_is_framed_as_retrospective(additive_build):
    """Both published surfaces carry the corrected wording."""
    from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
    from tools.econ_reference_scenario import POOLED_APOE, artifacts, build
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        arts = dict(artifacts(build(apoe_genotype=POOLED_APOE)))
    finally:
        set_active_mode(prev)
    html = arts["report.html"]
    sec = _text(html[html.find("Modeled value of all findings"):][:6000])
    assert "The sequencing already happened" in sec and "is sunk and not charged" in sec
    assert "does not change whether acting on these findings is worth it" in sec
    assert "retrospective figure, not the expected value for someone deciding whether to be sequenced" in sec
    hero = _text(html[html.find("Evidence-supported value of the findings"):][:1400])
    assert "Retrospective, not the expected value of being sequenced" in hero
    assert "for someone not yet sequenced" not in html


# ════════════════════════════════════════════════════════════════════════════
# 6. THE ALPORT UNCERTAINTY BLOCK: ONLY WHAT THE MODEL SUPPORTS
# ════════════════════════════════════════════════════════════════════════════

def _alport(age=5, **kw):
    from econ import case_result as cr
    return cr.run_case(cr.CaseRecord(
        label="SYN-1", gene="COL4A5", sex="male", age=age, zygosity="hemizygous",
        classification="Pathogenic", hgvs="synthetic variant", **kw))


METHODS = (ROOT / "docs" / "pathways" / "ALPORT_METHODS.md").read_text()


def _methods_rows():
    """{case label: NMB} from the model-generated methods table, so the block
    is tied to a document the model itself renders, not to a number in a test."""
    out = {}
    for m in re.finditer(r"^\| (.+?) \| [-0-9.]+ \| [-0-9,]+ \| (-?[0-9,]+) \|$", METHODS, re.M):
        out[m.group(1)] = int(m.group(2).replace(",", ""))
    return out


@pytest.mark.parametrize("age", [1, 3, 5, 9, 11, 13, 14, 14.5, 7.25])
def test_the_base_reading_reproduces_the_headline_to_the_cent(age):
    u = _alport(age)["uncertainty"]
    assert u["available"]
    assert abs(u["reproduces_headline"]["difference"]) <= 0.01
    assert u["readings"]["base_progression"] == pytest.approx(
        _alport(age)["headline"]["nmb"], abs=0.01)


def test_the_readings_and_bounds_tie_to_the_models_own_methods_table():
    u = _alport(5)["uncertainty"]
    table = _methods_rows()
    assert len(table) >= 25, "anti-vacuity: the methods table was parsed"
    # 2026 dollars (D-038): every figure x 1.18891 (were 40,244; 11,548; 149,209, 112,075, -551, -17,899, -39,403)
    assert round(u["readings"]["base_progression"]) == 47847 == table[
        "base: RCT HR 0.51 read as slower progression (progression structure)"]
    assert round(u["readings"]["lower_bound_no_carry_over"]) == 13729 == table[
        "lower bound: same HR, no carry-over beyond the usual-care start age"]
    tied = 0
    for r in u["one_way_sensitivity"]["rows"]:
        assert r["case"] in table, r["case"]
        assert round(r["nmb"]) == table[r["case"]], r["case"]
        tied += 1
    assert tied >= 20
    bounds = {b["hazard_ratio"]: round(b["nmb"]) for b in u["trial_interval_one_way"]["rows"]}
    assert bounds == {0.12: 177397, 0.19: 133247, 1.0: -655, 1.39: -21281, 2.2: -46847}


def test_what_the_model_marks_scenario_only_or_unsourced_is_never_carried_into_a_range():
    cases = [r["case"] for r in _alport(5)["uncertainty"]["one_way_sensitivity"]["rows"]]
    assert cases and not [c for c in cases
                          if c.startswith(("[scenario only", "[illustrative", "meta-analysis"))]


def test_p_hazard_ratio_below_one_is_the_models_own_figure():
    from econ import alport_pathway as ap
    p = _alport(5)["uncertainty"]["p_hazard_ratio_below_1"]
    assert p["trial_interval"] == pytest.approx(ap.prob_benefit(ap.RCT_HR)) and \
        round(p["trial_interval"], 2) == 0.82
    assert p["bayesian_synthesis"] == pytest.approx(ap.prob_benefit(ap.BAYES_HR)) and \
        round(p["bayesian_synthesis"], 2) == 0.90


def test_the_break_even_is_a_root_in_the_engines_own_dollars():
    from econ import alport_pathway as ap
    from econ import case_result as cr
    u = _alport(5)["uncertainty"]
    cv = cr._carrier_value()
    be = u["break_even_hazard_ratio"]["value"]

    def nmb(h):
        q, c = ap.value_per_identified(5.0, hr=h)
        return MT._carrier_value(cv, (5.0, q, c), float(ep.value("wtp_per_qaly")))[0]
    assert nmb(be - 2e-3) > 0 > nmb(be + 2e-3)
    # the model's own dollars (before the counseling charge) root is higher, and said so (0.9971 before D-038, which restates the
    # model's 2022 costs to the threshold's 2026 dollars)
    assert u["break_even_hazard_ratio"]["model_dollars_value"] == pytest.approx(0.9974, abs=1e-4)
    assert be < u["break_even_hazard_ratio"]["model_dollars_value"]


def test_the_sign_statement_is_derived_from_the_numbers():
    u = _alport(5)["uncertainty"]
    s = u["sign"]
    assert s["positive_at_base"] and s["positive_at_lower_bound"] and s["reverses_within_trial_interval"]
    assert "reverses within the trial's own interval" in s["text"]


def test_no_probability_interval_on_the_net_monetary_benefit_is_published():
    """'Do not manufacture uncertainty intervals where none have been
    established.' The block reports readings, one-way ranges, a break-even and a
    probability about the hazard ratio -- and no interval on the value."""
    u = _alport(5)["uncertainty"]

    def walk(o, path=""):
        if isinstance(o, dict):
            for k, v in o.items():
                yield path + "/" + str(k)
                yield from walk(v, path + "/" + str(k))
        elif isinstance(o, list):
            for i, v in enumerate(o):
                yield from walk(v, f"{path}[{i}]")
    banned = re.compile(r"(^|/)(p0?5|p50|p95|p97|ci|ci_low|ci_high|interval|credible|confidence|percentile)(/|$)", re.I)
    assert not [k for k in walk(u) if banned.search(k)]
    assert re.search(r"probability interval on the net monetary benefit", u["not_established"][0])
    assert "no source distribution" in u["not_established"][0]
    assert "never combined into an interval" in u["not_established"][0]
    assert "is not a confidence or credible interval" in u["trial_interval_one_way"]["text"]


def test_the_block_is_withheld_when_its_base_does_not_reproduce_the_headline():
    from econ import case_result as cr
    rec = cr.CaseRecord(label="SYN-1", gene="COL4A5", sex="male", age=5,
                        zygosity="hemizygous", classification="Pathogenic")
    u = cr.uncertainty_block(rec, {"nmb": 12345.0}, wtp=WTP)
    assert u["available"] is False and "to the cent" in u["reason"]
    assert "readings" not in u


def test_nothing_is_reported_when_nothing_was_computed():
    zero = _alport(8, proteinuria_status="proteinuria")
    assert zero["status"] == "not_computed" and zero["uncertainty"] is None
    from econ import case_result as cr
    r = cr.run_case(cr.CaseRecord(label="SYN-1", gene="COL4A5", sex="male", age=16,
                                  zygosity="hemizygous", classification="Pathogenic"))
    assert r["status"] == "not_computed" and r["uncertainty"] is None


def test_the_document_states_what_is_not_established_and_draws_no_interval():
    from report.case_result_html import render_case_html
    html = render_case_html(_alport(5))
    t = _text(html)
    assert "Uncertainty: what the model supports" in t
    assert "Not established, and not reported." in t
    assert "A probability interval on the net monetary benefit" in t
    assert "$47,847" in t and "$13,729" in t and "$177,397" in t
    assert re.search(r"P\(hazard ratio below 1\): 0\.82", t)
    assert "5th" not in t and "95th" not in t


def test_the_sunk_test_is_stated_as_not_the_value_of_testing():
    items = {x["item"]: x for x in _alport(5)["not_computed"]}
    t = items["Cost of finding the variant"]["text"]
    assert "sunk" in t and "whether acting on this finding is worth it" in t
    assert "not whether finding it was worth the test" in t


# ════════════════════════════════════════════════════════════════════════════
# 7. PERSPECTIVE: THE ROW'S OWN DECLARATION, ON THE REPOSITORY'S CANONICAL ENUM
#    (the pediatric registry's consumer rows, health-system rows, payer rows)
# ════════════════════════════════════════════════════════════════════════════
#
# Rows that EXPLICITLY declare different perspectives are not added; a row that
# declares none is disclosed, never refused; two wordings of one perspective are
# one perspective. The declarations below are quoted from the pediatric registry
# (data/pediatric_registry/registry.json, 2026-10-05) and the engine's sources.

PED_CONSUMER = ("the consumer, assuming full insurance coverage: net benefit counts QALYs "
                "only; the payer cost is reported apart and not charged")
PED_INDIVIDUAL = ("the individual, assuming full insurance coverage of medical costs: the "
                  "payer cost is recorded beside the value and not charged to the person; "
                  "household costs (food) are charged")
HEALTH_SYSTEM = ("US health care sector; reference case 1 true actionable child per "
                 "100,000 births, incremental to state newborn screening")
PAYER = "US, payer perspective"
SOCIETAL = "US, societal perspective"


def bare(**kw):
    """A source context that states nothing about perspective."""
    return {"setting": None, "source_discount_rate": None, "stage": None,
            "source_horizon": None, **kw}


def ped(label, nmb, text, i=1, **kw):
    """A pediatric-registry-shaped row: the perspective is the ROW'S OWN field,
    its source context states none (as in `carrier_ped_*`)."""
    return row(label, nmb, ident(f"i{i}", f"o{i}"), bare(), perspective=text, **kw)


def other(label, nmb, setting, i=2):
    """A row whose perspective comes from its source context's setting."""
    return row(label, nmb, ident(f"i{i}", f"o{i}"), bare(setting=setting))


def test_the_perspective_classes_are_the_repositorys_canonical_enum():
    from econ.economic_attribution import Perspective as P
    assert [P.HEALTHCARE_SECTOR.value, P.SOCIETAL.value, P.PATIENT_OUT_OF_POCKET.value] == [
        A.PERSPECTIVE_HEALTH_SYSTEM, A.PERSPECTIVE_SOCIETAL, A.PERSPECTIVE_CONSUMER]
    # the enum's own words are the reason a pair refuses
    assert P.SOCIETAL.nests_with(P.HEALTHCARE_SECTOR)
    # the enum and its words live in `econ/qualification/perspective.py` since A17 (the credit layer's identity carries it)
    words = " ".join((ROOT / "econ" / "qualification" / "perspective.py").read_text()
                     .replace("#:", " ").split())
    assert "must not be added to a healthcare-sector arm either" in words
    assert "CONTAINS the healthcare-sector figure; never additive with it" in words


def test_the_pediatric_registrys_declarations_are_the_consumers_though_they_name_the_payer():
    """The trap a keyword match falls into: 'the payer cost is reported apart and
    not charged' is a qualifier of a CONSUMER declaration, not a payer one."""
    assert "payer" in PED_CONSUMER and "payer" in PED_INDIVIDUAL
    for text in (PED_CONSUMER, PED_INDIVIDUAL, "individual", "the consumer",
                 "the patient, out-of-pocket costs only"):
        assert A.perspective_parse(text) == (A.PERSPECTIVE_CONSUMER, False), text
    # the head clause decides: a payer mentioned after the semicolon does not
    assert A.perspective_of("the consumer; payer perspective") == A.PERSPECTIVE_CONSUMER


def test_health_system_payer_government_and_nhs_declarations_are_one_perspective():
    """HEALTHCARE_SECTOR is 'payer and provider direct medical costs' in the
    repository's own enum, and the engine already sums these rows."""
    for text in (HEALTH_SYSTEM, PAYER, "Germany, payer perspective",
                 "Australia, government perspective",
                 "UK, NHS perspective (costs converted to USD at the 2022 rate; not a US "
                 "adaptation)", "US, health care sector perspective", "Healthcare sector"):
        assert A.perspective_parse(text) == (A.PERSPECTIVE_HEALTH_SYSTEM, False), text


def test_an_ambiguous_declaration_is_disclosed_never_guessed_and_never_refused():
    both = "Healthcare sector (reference case), societal reported alongside"
    assert A.perspective_parse(both) == (None, True)
    assert A.perspective_parse("payer and employer perspective") == (None, True)
    r = row("amb", 40.0, ident("i1", "o1"), bare(setting=both))
    v = A.assess([r, other("pay", 60.0, PAYER)])
    assert v["additive"], v["conflicts"]
    assert v["disclosed"]["perspective_ambiguous_rows"] == ["amb"]
    assert v["disclosed"]["unstated"]["perspective"] == 1


def test_the_guard_reads_a_rows_own_perspective_field_and_discloses_its_wording():
    r = ped("ped_a", 150.0, PED_CONSUMER)
    c, contradictions = A.claim_of(r, "decision")
    assert (c.perspective, c.perspective_source, contradictions) == (
        A.PERSPECTIVE_CONSUMER, "row", ())
    v = A.assess([r])
    assert v["additive"]
    assert v["disclosed"]["perspective_declarations"] == {A.PERSPECTIVE_CONSUMER: [PED_CONSUMER]}
    assert v["basis"]["perspective"] == [A.PERSPECTIVE_CONSUMER]


def test_a_row_that_declares_two_different_perspectives_is_refused():
    r = row("both", 10.0, ident("i1", "o1"), bare(setting=PAYER), perspective=PED_CONSUMER)
    v = A.assess([r])
    assert not v["additive"] and kinds(v) == ["perspective"]
    assert "two different perspectives" in v["conflicts"][0]["detail"]
    # a row whose field and context AGREE contradicts nothing
    ok = row("agree", 10.0, ident("i1", "o1"), bare(setting=HEALTH_SYSTEM), perspective=PAYER)
    assert A.assess([ok])["additive"]


# ── compatible rows are added ────────────────────────────────────────────────

def test_two_wordings_of_the_consumer_perspective_are_one_perspective_and_add():
    rows = [ped("scenario", 150.0, PED_CONSUMER, 1), ped("model", 5080.0, PED_INDIVIDUAL, 2)]
    v = A.assess(rows)
    assert v["additive"], v["conflicts"]
    assert A.total(rows, v) == 5230.0
    (wordings,) = v["disclosed"]["perspective_declarations"].values()
    assert len(wordings) == 2 and v["basis"]["perspective"] == [A.PERSPECTIVE_CONSUMER]


def test_a_consumer_row_beside_rows_that_state_no_perspective_is_not_refused_for_the_gap():
    """Missing perspective metadata is not an incompatibility."""
    rows = [ped("scenario", 150.0, PED_CONSUMER, 1),
            row("pgx_a", 15.06, ident("i2", "o2"), bare()),
            row("pgx_b", 19.87, ident("i3", "o3"), {"setting": "US"})]
    v = A.assess(rows)
    assert v["additive"], v["conflicts"]
    assert A.total(rows, v) == pytest.approx(184.93)
    assert v["disclosed"]["unstated"]["perspective"] == 2


def test_health_system_and_payer_rows_add_whatever_their_wording():
    rows = [other("sector", 700.0, HEALTH_SYSTEM, 1), other("payer", 20.0, PAYER, 2),
            other("nhs", 35.0, "UK, NHS perspective", 3)]
    v = A.assess(rows)
    assert v["additive"] and A.total(rows, v) == 755.0
    assert v["basis"]["perspective"] == [A.PERSPECTIVE_HEALTH_SYSTEM]


# ── explicitly declared, incompatible perspectives are refused ───────────────

def test_a_consumer_row_beside_a_health_system_row_is_refused_and_each_subtotal_survives():
    rows = [ped("scenario", 150.0, PED_CONSUMER, 1), ped("model", 5080.0, PED_INDIVIDUAL, 2),
            other("sector_a", 700.0, HEALTH_SYSTEM, 3), other("sector_b", 20.0, PAYER, 4)]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["perspective"]
    assert A.total(rows, v) is None                                   # never 0.0
    by = {g["perspective"]: g for g in v["groups"]}
    assert set(by) == {A.PERSPECTIVE_CONSUMER, A.PERSPECTIVE_HEALTH_SYSTEM}
    assert by[A.PERSPECTIVE_CONSUMER]["value"] == 5230.0
    assert by[A.PERSPECTIVE_CONSUMER]["rows"] == ["model", "scenario"]
    assert by[A.PERSPECTIVE_HEALTH_SYSTEM]["value"] == 720.0
    assert by[A.PERSPECTIVE_HEALTH_SYSTEM]["rows"] == ["sector_a", "sector_b"]
    detail = v["conflicts"][0]["detail"]
    assert "consumer (the person's own costs): 2 row(s)" in detail
    assert "health-care sector (payer and provider costs): 2 row(s)" in detail
    assert "transfer from the payer's side" in detail
    assert v["barred_rows"] == []                  # every row is still in a valid subtotal


def test_a_consumer_row_beside_a_payer_row_is_refused():
    rows = [ped("scenario", 150.0, PED_CONSUMER, 1), other("payer", 20.0, PAYER, 2)]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["perspective"]
    assert {g["perspective"]: g["value"] for g in v["groups"]} == {
        A.PERSPECTIVE_CONSUMER: 150.0, A.PERSPECTIVE_HEALTH_SYSTEM: 20.0}


def test_a_societal_row_is_added_to_neither_a_consumer_nor_a_health_system_row():
    for text in (PED_CONSUMER, HEALTH_SYSTEM):
        v = A.assess([ped("a", 150.0, text, 1), other("soc", 90.0, SOCIETAL, 2)]
                     if text == PED_CONSUMER else
                     [other("a", 150.0, text, 1), other("soc", 90.0, SOCIETAL, 2)])
        assert not v["additive"] and kinds(v) == ["perspective"], text
        assert {g["perspective"] for g in v["groups"]} == {
            A.perspective_of(text), A.PERSPECTIVE_SOCIETAL}


def test_a_consumer_row_beside_the_pooled_engine_is_refused_by_the_engines_declaration():
    engine_row = {"condition": "Pool", "label": "pooled disease", "nmb": 55.5}
    v = A.assess([ped("scenario", 150.0, PED_CONSUMER), engine_row], engine_rate=0.03)
    assert not v["additive"] and kinds(v) == ["perspective"]
    assert {g["perspective"] for g in v["groups"]} == {
        A.PERSPECTIVE_CONSUMER, A.PERSPECTIVE_HEALTH_SYSTEM}


def test_the_engines_own_declared_perspective_is_the_one_the_guard_assumes_for_its_rows():
    """Declared once by the engine, read here: if either declaration changes, this
    fails and the engine rows' class is decided again, not inherited."""
    from econ import engine, report_checks
    declared = engine.REFERENCE_PERSPECTIVE     # was cheers_checklist's default argument, deleted with it (A4)
    assert declared.lower().startswith("healthcare sector (reference case)")
    assert ("Perspective", "Healthcare sector") in report_checks.model_framework()
    assert A.perspective_of("Healthcare sector") == A.PERSPECTIVE_HEALTH_SYSTEM
    c, _ = A.claim_of({"condition": "X", "label": "pool", "nmb": 1.0}, "engine", engine_rate=0.03)
    assert (c.perspective, c.perspective_source) == (A.PERSPECTIVE_HEALTH_SYSTEM, "engine")


def test_a_three_way_mixture_keeps_three_individually_valid_subtotals():
    rows = [ped("ped_a", 150.0, PED_CONSUMER, 1), ped("ped_b", 5080.0, PED_INDIVIDUAL, 2),
            other("sector", 700.0, HEALTH_SYSTEM, 3),
            row("silent_a", 15.0, ident("i4", "o4"), bare()),
            row("silent_b", 20.0, ident("i5", "o5"), bare())]
    v = A.assess(rows)
    assert not v["additive"] and kinds(v) == ["perspective"]
    by = {g["perspective"]: g for g in v["groups"]}
    assert by[A.PERSPECTIVE_CONSUMER]["value"] == 5230.0
    assert by[A.PERSPECTIVE_HEALTH_SYSTEM]["value"] == 700.0
    assert by[None]["value"] == 35.0 and by[None]["rows"] == ["silent_a", "silent_b"]
    # no subtotal holds a row of another declared perspective
    assert set(by[A.PERSPECTIVE_CONSUMER]["rows"]) == {"ped_a", "ped_b"}


def test_a_perspective_conflict_through_the_real_build_is_refused_with_the_reason(monkeypatch):
    """Two decisions of a real build, one declared as a consumer's and one as a
    payer's: both published totals are refused, the reason names the two
    perspectives, and the control (two consumer wordings) still adds."""
    ok = _panel_build()
    monkeypatch.setitem(MI.MODEL_CONTEXT, "clopidogrel", MI._ctx(
        "p", "i", "c", PED_CONSUMER, None, None, "USD", 2016, MI.STAGE_RETURN, "carrier"))
    monkeypatch.setitem(MI.MODEL_CONTEXT, "dpyd", MI._ctx(
        "p", "i", "c", "Germany, payer perspective", None, None, "USD", 2020,
        MI.STAGE_RETURN, "carrier"))
    out = _panel_build()
    assert out["evidence_supported_value"] is None and out["research_value"] is None
    why = out["not_summed"]["evidence_supported_value"]
    assert "Not summed (perspective)" in why
    assert "consumer (the person's own costs)" in why and "health-care sector" in why
    groups = {g["perspective"]: g["value"]
              for g in out["additivity"]["evidence_supported"]["groups"]}
    assert set(groups) == {A.PERSPECTIVE_CONSUMER, A.PERSPECTIVE_HEALTH_SYSTEM}
    assert groups[A.PERSPECTIVE_CONSUMER] == next(
        r["nmb"] for r in ok["decisions"] if r["decision"] == "clopidogrel")
    # control: the same two rows, both worded as the consumer's, add as before
    monkeypatch.setitem(MI.MODEL_CONTEXT, "dpyd", MI._ctx(
        "p", "i", "c", PED_INDIVIDUAL, None, None, "USD", 2020, MI.STAGE_RETURN, "carrier"))
    same = _panel_build()
    assert same["evidence_supported_value"] == ok["evidence_supported_value"]
    assert same["research_value"] == ok["research_value"] and same["not_summed"] == {}
