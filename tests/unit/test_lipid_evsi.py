# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GenomeLens's first production EVSI pathway, held to its economic bounds."""

import json

import pytest

from econ import lipid_evsi as le
from econ import params as ep

_ORACLE = pytest.importorskip("_lipid_evsi_oracle", reason="oracle module")

A = dict(sex="female", age=35, sbp=110, egfr=100)   # cannot change decision
B = dict(sex="female", age=48, sbp=125, egfr=95)    # sometimes changes


def _terms():
    return (ep.value("cost_statin_10yr"), ep.value("statin_rrr_primary"),
            ep.restated("coi_mace") + ep.value("qaly_loss_mace")
            * ep.value("wtp_per_qaly"))


# ── against an independent implementation ────────────────────────────────

@pytest.mark.parametrize("person", [A, B])
def test_production_agrees_with_the_independent_oracle(person):
    statin_cost, rrr, loss = _terms()
    got = le.evaluate(**person)
    want = _ORACLE.oracle_evsi(statin_cost=statin_cost, rrr=rrr, loss=loss,
                               **person)
    assert got.evsi == pytest.approx(want["evsi"], abs=1e-9)
    assert got.probability_decision_changes == pytest.approx(want["switch"], abs=1e-9)
    assert got.current_expected_nmb == pytest.approx(want["v_current"], abs=1e-6)
    assert got.n_states == want["n"]


# ── §18 the three synthetic states ───────────────────────────────────────

def test_a_test_that_cannot_change_the_decision_is_worth_nothing():
    r = le.evaluate(**A)
    assert r.evsi == 0.0
    assert r.probability_decision_changes == 0.0
    assert r.economic_status == "MODELED", "zero here is modeled, not missing"


def test_a_test_that_sometimes_changes_the_decision_is_worth_something():
    r = le.evaluate(**B)
    assert r.evsi > 0
    assert 0.0 < r.probability_decision_changes < 1.0


def test_information_can_be_worth_less_than_it_costs():
    r = le.evaluate(**B)
    assert r.evsi > 0 > r.net_information_value, (
        "this is a real result and must not be suppressed for being negative")


# ── §9 economic bounds ───────────────────────────────────────────────────

@pytest.mark.parametrize("person", [A, B])
def test_evsi_is_never_negative(person):
    assert le.evaluate(**person).evsi >= 0.0


def test_the_price_of_the_test_moves_the_net_value_and_not_the_evsi():
    cheap, dear = le.evaluate(**B, test_cost=1.0), le.evaluate(**B, test_cost=500.0)
    assert cheap.evsi == dear.evsi
    assert dear.net_information_value < cheap.net_information_value
    assert dear.net_information_value < 0


def test_collapsing_the_distribution_to_one_state_removes_all_value():
    """With nothing left to learn the panel cannot be worth anything."""
    statin_cost, rrr, loss = _terms()
    one = [[200.0, 50.0, 1.0]]
    out = _ORACLE.oracle_evsi(statin_cost=statin_cost, rrr=rrr, loss=loss,
                              states=one, **B)
    assert out["evsi"] == pytest.approx(0.0, abs=1e-12)


# ── §8 the pairing must survive ──────────────────────────────────────────

def test_the_joint_pairing_is_preserved_and_matters():
    """Mutation. Permuting HDL across respondents keeps both marginals exactly
    and destroys the covariance PREVENT consumes. If that leaves EVSI
    unchanged, nothing in this pathway is using the joint distribution."""
    statin_cost, rrr, loss = _terms()
    key = le.stratum_key(**{k: B[k] for k in ("sex", "age")})
    states = json.loads(le.ARTIFACT.read_text())["strata"][key]["states"]
    shuffled = [[tc, hdl, w] for (tc, _, w), (_, hdl, _)
                in zip(states, states[::-1])]
    intact = _ORACLE.oracle_evsi(statin_cost=statin_cost, rrr=rrr, loss=loss,
                                 states=states, **B)
    broken = _ORACLE.oracle_evsi(statin_cost=statin_cost, rrr=rrr, loss=loss,
                                 states=shuffled, **B)
    assert intact["evsi"] != pytest.approx(broken["evsi"], abs=1e-6)


def test_the_survey_weight_is_not_ignored():
    """Unweighted respondents are a different population and must not silently
    substitute for the weighted one."""
    statin_cost, rrr, loss = _terms()
    key = le.stratum_key(**{k: B[k] for k in ("sex", "age")})
    states = json.loads(le.ARTIFACT.read_text())["strata"][key]["states"]
    flat = [[tc, hdl, 1.0] for tc, hdl, _ in states]
    weighted = _ORACLE.oracle_evsi(statin_cost=statin_cost, rrr=rrr, loss=loss,
                                   states=states, **B)
    unweighted = _ORACLE.oracle_evsi(statin_cost=statin_cost, rrr=rrr, loss=loss,
                                     states=flat, **B)
    assert weighted["evsi"] != pytest.approx(unweighted["evsi"], abs=1e-6)


# ── provenance and honesty ───────────────────────────────────────────────

def test_the_truncated_weight_is_reported_rather_than_normalised_away():
    r = le.evaluate(**B)
    assert 0.0 < r.truncated_weight < 0.15
    assert r.as_dict()["truncated_weight"] == pytest.approx(r.truncated_weight, abs=1e-6)


def test_individualization_is_not_overstated():
    r = le.evaluate(**B)
    assert r.individualization_level == "POPULATION_CONDITIONAL"
    assert "individualized" not in json.dumps(r.as_dict()).lower()


def test_treatment_cost_is_not_subtracted_twice():
    """Statin cost lives inside the action net benefit. Subtracting it again as
    a downstream cost would double-count it."""
    d = le.evaluate(**B).as_dict()
    assert d["expected_downstream_cost"] == 0.0
    assert d["net_information_value"] == pytest.approx(d["evsi"] - d["test_cost"], abs=1e-6)


def test_an_unsupported_person_fails_closed():
    r = le.evaluate(sex="female", age=25, sbp=120, egfr=95)
    assert r.evsi is None and r.economic_status == "POPULATION_MISMATCH"
    assert r.as_dict()["evsi"] is None


def test_the_artifact_records_enough_to_rebuild_it():
    a = json.loads(le.ARTIFACT.read_text())
    for field in ("cycle", "source_sha256", "weight_variable", "inclusion",
                  "counts", "stratification", "individualization_level"):
        assert a[field], field
    assert a["weight_variable"] == "WTPH2YR"
    assert len(a["source_sha256"]) == 4


def test_design_uncertainty_is_documented_and_not_conflated_with_evsi():
    """The BRR interval must be reported as uncertainty ABOUT the estimate, and
    must not be folded into the estimate. It also must not be claimed as
    reassurance: for the strongest case the interval crosses the panel cost."""
    doc = le.design_uncertainty.__doc__
    assert "PREDICTIVE" in doc and "ESTIMATION" in doc
    assert "IID bootstrap" in doc, "must say why the easy method is wrong"
    with pytest.raises(NotImplementedError, match="5.73"):
        le.design_uncertainty(sex="female", age=48, sbp=125, egfr=95)
    # The module must not overclaim that the panel is established as not worth it.
    assert "do not report" in le.__doc__.lower()


def test_the_conclusion_not_the_figure_is_what_survives_cycle_choice():
    """Rebuilt on NHANES 2017-March 2020 the EVSI moves -32% to +18% while the
    underlying distributions differ by under 1%. EVSI is tail-sensitive -- it
    depends on mass near the decision threshold -- so the dollar figure is
    indicative and the conclusion is what holds. This pins the conclusion.
    """
    for person in (A, B):
        r = le.evaluate(**person)
        assert r.net_information_value < 0, (
            f"{person} now shows information worth more than the panel costs; "
            "the cycle-sensitivity note in econ/lipid_evsi.py says the "
            "conclusion held across both cycles and would need revisiting")


# ── wiring into the live report ──────────────────────────────────────────

def _voi(person):
    from econ.value_of_information import _lipid_panel_candidate
    return {"available": True, "candidate_information": [_lipid_panel_candidate(person)]}


def test_the_voi_result_carries_the_candidate_entry():
    from econ.value_of_information import analyze_value_of_information

    r = analyze_value_of_information(
        person={"age": 48, "sex": "female", "sbp": 125, "egfr": 95})
    assert "candidate_information" in r
    entry = r["candidate_information"][0]
    assert entry["economic_status"] == "MODELED" and entry["evsi"] > 0


@pytest.mark.parametrize("person,status", [
    ({}, "MISSING_CURRENT_INFORMATION"),
    ({"age": 48, "sex": "female", "sbp": 125, "egfr": 95,
      "total_cholesterol": 190}, "MEASUREMENT_ALREADY_OBSERVED"),
    ({"age": 25, "sex": "female", "sbp": 120, "egfr": 95}, "POPULATION_MISMATCH"),
    ({"age": 48, "sex": "female", "sbp": 125, "egfr": 95}, "MODELED"),
])
def test_every_gate_state_is_distinct_and_machine_readable(person, status):
    from econ.value_of_information import _lipid_panel_candidate

    entry = _lipid_panel_candidate(person)
    assert entry["economic_status"] == status
    if status != "MODELED":
        assert entry["evsi"] is None and entry["blocker"]


def test_the_rendered_card_never_shows_a_dollar_zero_for_an_unknown():
    from report.renderers import build_voi_html

    html = build_voi_html(_voi({}))
    assert "Additional information value" in html
    assert "Not estimated" in html
    assert "$0" not in html.split("Additional information value")[1][:600]


def test_the_rendered_card_carries_no_raw_field_names():
    """`sbp` and `egfr` reached consumer prose once already."""
    import re

    from report.renderers import build_voi_html

    section = build_voi_html(_voi({})).split("Additional information value")[1][:900]
    visible = re.sub(r"<[^>]+>", " ", section)
    for raw in ("sbp", "egfr", "total_cholesterol", "MISSING_CURRENT"):
        assert raw not in visible, raw


def test_the_card_states_it_is_not_a_recommendation():
    from report.renderers import build_voi_html

    html = build_voi_html(_voi({"age": 48, "sex": "female", "sbp": 125, "egfr": 95}))
    assert "not a recommendation to obtain any test" in html
    # $9.43, not the $10.72 this pinned before: the statin relative risk
    # reduction moved 0.27 -> 0.275 when it was re-sourced from a citation
    # that actually prints its components. The point of the assertion is the
    # two-decimal precision, which a single-digit net would round away.
    # 2026 dollars (D-038): $9.43 -> $4.23. The information value FALLS as the threshold rises 100,000 -> 118,891.36: the statin wins in
    # more states (the loss per event is larger), so the chance the test changes the decision drops from 14.8% to 8.5% (the independent
    # oracle gives 9.4279 and 4.2315 at the two thresholds). The $13.09 listed acquisition cost carries no restated year.
    assert "$4.23" in html and "$13.09" in html, (
        "two-decimal precision is load-bearing here")


# ── the decision layer, on the live path ─────────────────────────────────

def _person():
    # DPYD, not CYP2C19: since the pathway inputs were read from sources
    # (2026-10-14) the clopidogrel switch does not pay for itself, so the
    # genome no longer changes that decision economically and its action and
    # information values part. A decision the genome DOES change is needed.
    return {"sex": "male", "ferritin": 500.0, "age": 48, "sbp": 125, "egfr": 95,
            "pgx_phenotypes": {"DPYD": "Poor Metabolizer (PM)"}}


def test_the_decision_layer_reaches_the_live_voi_result():
    """It existed only behind `econ/report_payload.py`, which the pipeline
    never calls, so the separation it enforces was invisible in any real
    report."""
    from econ.value_of_information import _decision_analysis

    d = _decision_analysis(_person())
    assert d["available"] and d["n_decisions"] > 0
    assert d["by_kind"]["action_value"]["total"] is not None
    assert d["by_kind"]["information_value"]["total"] is not None


def test_action_and_information_value_are_shown_apart_and_never_summed():
    """For a decision the genome changed they are the same dollars. The report
    must print both and must not print their sum."""
    from econ.value_of_information import _decision_analysis
    from report.renderers import build_voi_html

    d = _decision_analysis(_person())
    av = d["by_kind"]["action_value"]["total"]
    iv = d["by_kind"]["information_value"]["total"]
    # 9,073.10 x the population prescription probability 0.03 (not exposed): 272.19 in 2026 dollars; it was 7,829.02 x 0.03 = 234.87 in
    # 2024 dollars (x1.159: the payoff's QALY term x1.18891, its 2024-dollar event cost x1.05095) and 230.47 before the 2024 restatement
    assert av == iv == pytest.approx(272.19, abs=0.01)
    html = build_voi_html({"available": True, "decision_analysis": d})
    assert "not\nadded together" in html or "not added together" in html.replace("\n", " ")
    assert f"${av + iv:,.0f}" not in html, "the forbidden sum reached the page"


def test_a_decision_with_no_call_is_listed_with_its_reason_not_a_zero():
    from econ.value_of_information import _decision_analysis
    from report.renderers import build_voi_html

    html = build_voi_html({"available": True,
                           "decision_analysis": _decision_analysis(_person())})
    assert "Decisions carrying no figure" in html
    assert "no CYP2C19 call" in html     # _person() carries a DPYD call only


def test_the_decision_section_survives_a_person_with_nothing_known():
    from econ.value_of_information import _decision_analysis
    from report.renderers import build_voi_html

    d = _decision_analysis({})
    assert d["available"] is True
    html = build_voi_html({"available": True, "decision_analysis": d})
    assert "$0" not in html.split("Value of Information")[-1][:400]


def test_the_sign_of_the_net_information_value_is_not_robust_to_statin_cost():
    """THE ACTION-MODEL BLOCKER, pinned so it cannot be lost.

    `cost_statin_10yr` is $500 with a registered gamma range of $200-$2,000,
    and its own note records that it excludes monitoring visits -- an
    omission that can only push the true figure UP. Inside that range the net
    information value does not merely move, it changes sign: the panel is
    worth more than it costs for a statin course between roughly $550 and
    $950. The point estimate sits just below that band.

    This test does not assert which answer is right. It asserts that the
    evidence does not currently decide, so that anyone reporting "the panel
    is not worth its cost" as established has to delete this first.
    """
    from unittest.mock import patch

    from econ import params as _ep
    real = _ep.value

    def _at(cost, **person):
        with patch.object(_ep, "value",
                          lambda k: float(cost) if k == "cost_statin_10yr"
                          else real(k)):
            return le.evaluate(**person).net_information_value

    lo, hi = _ep.get("cost_statin_10yr").low, _ep.get("cost_statin_10yr").high
    assert lo <= 500.0 <= hi

    point = _at(500.0, **B)
    flipped = _at(700.0, **B)
    assert point < 0, "the committed point estimate should still be negative"
    assert flipped > 0, (
        "the sign no longer flips inside the registered range; if a "
        "monitoring-inclusive statin cost has been sourced, this blocker is "
        "resolved and the module docstring must be updated to say so")
    assert lo <= 700.0 <= hi, "the flip must lie INSIDE the declared range"


def test_the_information_value_respects_its_ceiling():
    """0 <= EVSI = EVPPI(TC,HDL) <= EVPI, computed without the adapter.

    The first relation is an IDENTITY, not a bound, and saying so matters:
    the sample here IS the parameter. Observing the panel reveals TC and HDL
    exactly, so sample information on the lipids and perfect information on
    the lipids are the same quantity. A test asserting `<=` there would pass
    vacuously forever.

    The real ceiling adds the economic parameters -- statin cost, the CTT
    relative risk reduction, and the MACE cost and QALY loss -- each drawn
    from its own registered distribution. That EVPI is an order of magnitude
    above the EVSI, which is itself the finding: most of what is unresolved
    about this decision is not the person's cholesterol.
    """
    import random

    from wellness.bloodwork import prevent_ascvd_10yr_detailed as prevent

    for person in (A, B):
        raw = json.loads(le.ARTIFACT.read_text())["strata"][
            le.stratum_key(person["sex"], person["age"])]["states"]
        keep = [(tc, h, w) for tc, h, w in raw
                if le.TC_RANGE[0] <= tc <= le.TC_RANGE[1]
                and le.HDL_RANGE[0] <= h <= le.HDL_RANGE[1]]
        tw = sum(w for _, _, w in keep)
        st = [(tc, h, w / tw) for tc, h, w in keep]
        rk = [prevent(total_chol=tc, hdl=h, smoking=0, diabetes=0,
                      **person)[0] / 100.0 for tc, h, _ in st]
        p = [w for _, _, w in st]
        wtp = ep.value("wtp_per_qaly")
        P = [ep.get(k) for k in ("cost_statin_10yr", "statin_rrr_primary",
                                 "coi_mace", "qaly_loss_mace")]

        rng = random.Random(ep.DEFAULT_SEED)
        n, t_none, t_statin, t_max = 1500, 0.0, 0.0, 0.0
        for _ in range(n):
            cost, rrr, coi, ql = (ep.draw(rng, q) for q in P)
            coi = ep.restate(coi, "coi_mace")       # as the engine uses it: restated if it carries a price year (D-039)
            loss = coi + ql * wtp
            a = [-r * loss for r in rk]
            b = [-cost - r * (1.0 - rrr) * loss for r in rk]
            t_none += sum(pi * x for pi, x in zip(p, a))
            t_statin += sum(pi * x for pi, x in zip(p, b))
            t_max += sum(pi * max(x, y) for pi, x, y in zip(p, a, b))
        evpi = t_max / n - max(t_none / n, t_statin / n)

        evsi = le.evaluate(**person).evsi
        assert evsi >= -1e-9, "EVSI must not be negative"
        assert evsi <= evpi + 1e-6, (
            f"{person}: EVSI {evsi} exceeds its EVPI ceiling {evpi}")


# ── the axis this pathway actually responds to: clinical decision state ──
# PUBLIC/SYNTHETIC profiles. Not anyone's clinical data, and not clinical
# advice. Asserted as economic identities and structural properties rather
# than as memorized headline dollars, which an implementation change should
# be free to move.

_CERTAIN_LOW = dict(sex="female", age=35, sbp=105, egfr=100)
_NEAR_BOUND = dict(sex="female", age=45, sbp=120, egfr=95)
_CERTAIN_HIGH = dict(sex="male", age=70, sbp=160, egfr=55,
                     smoking=1, diabetes=1)


def test_evsi_is_largest_where_the_decision_is_genuinely_uncertain():
    """The economic claim the pathway is allowed to make.

    Information is worth something only where a result could change what is
    done. Far below the treatment threshold no statin is preferred whatever
    the lipids say; far above it a statin is preferred whatever they say. In
    both the panel buys nothing, and that is a result rather than a gap.

    Asserted as an ORDERING, not a curve: PREVENT carries a spline knot in
    systolic pressure at 110 mmHg, so the response is not monotonic on either
    side and nothing here should pretend it is.
    """
    near = le.evaluate(**_NEAR_BOUND).evsi
    low = le.evaluate(**_CERTAIN_LOW).evsi
    high = le.evaluate(**_CERTAIN_HIGH).evsi
    assert low == 0.0, "no state switches below the threshold"
    assert high == 0.0, "no state switches above it"
    assert near > low and near > high
    assert le.evaluate(**_NEAR_BOUND).probability_decision_changes > 0.0


def test_the_break_even_test_cost_is_the_evsi_itself():
    """MODEL-DERIVED break-even, not a recommended or fair price. At a panel
    priced exactly at its EVSI the net information value is zero, and the
    EVSI is unmoved -- acquisition price never enters the information."""
    r = le.evaluate(**_NEAR_BOUND)
    at_be = le.evaluate(**_NEAR_BOUND, test_cost=r.evsi)
    assert at_be.evsi == r.evsi
    assert abs(at_be.net_information_value) < 1e-9


def test_lipid_evsi_is_clinical_state_dependent_and_not_genotype_dependent():
    """AN ARCHITECTURAL RATCHET, NOT A BIOLOGICAL RESULT.

    No genomic term reaches this pathway today: `evaluate` takes sex, age,
    SBP, eGFR, smoking and diabetes, and nothing else. Two persons differing
    only in genomic fields therefore get an identical answer by construction.

    This is recorded as a test so that the day someone adds a genomic term --
    a polygenic score entering the risk update, say -- this fails and forces
    the contract change to be deliberate and documented rather than silent.
    It must not be "fixed" by deleting it.
    """
    from econ.value_of_information import _lipid_panel_candidate

    base = dict(_NEAR_BOUND)
    g1 = dict(base, pgx_phenotypes={"CYP2C19": "Poor Metabolizer (PM)"},
              ferritin=612.0, current_medications=("clopidogrel",))
    g2 = dict(base, pgx_phenotypes={"DPYD": "Normal Metabolizer"})
    a, b, c = (_lipid_panel_candidate(dict(p)) for p in (g1, g2, base))
    assert a["evsi"] == b["evsi"] == c["evsi"]
    assert a["probability_decision_changes"] == c["probability_decision_changes"]


def test_the_same_clinical_state_gives_the_same_answer_every_time():
    """Exact weighted enumeration, so repetition is bit-identical. A drift
    here means a set iteration or a float accumulation order has crept in."""
    runs = [le.evaluate(**_NEAR_BOUND) for _ in range(3)]
    assert len({r.evsi for r in runs}) == 1
    assert len({r.probability_decision_changes for r in runs}) == 1


def test_the_smoking_and_diabetes_defaults_are_explicit_and_material():
    """These two default to 0 in the signature, which is a DOCUMENTED default
    rather than a hidden one -- but it is not a harmless one, and that is
    what this pins. Assuming a non-smoker without diabetes is a substantive
    clinical assumption: supplying either flag moves the same profile off the
    decision boundary and collapses the information value.
    """
    import inspect

    sig = inspect.signature(le.evaluate).parameters
    assert sig["smoking"].default == 0 and sig["diabetes"].default == 0

    plain = le.evaluate(**_NEAR_BOUND).evsi
    smoker = le.evaluate(**_NEAR_BOUND, smoking=1).evsi
    diabetic = le.evaluate(**_NEAR_BOUND, diabetes=1).evsi
    assert plain != smoker and plain != diabetic, (
        "the defaults would be inert; if this holds the assumption is safe "
        "and this test should be relaxed deliberately")


def test_an_undeterminable_sex_is_not_reported_as_an_age_problem():
    """FOUND BY RUNNING A REAL WHOLE GENOME.

    The GIAB v4.2.1 benchmark callsets are chr1-22, so QC reports sex as
    undeterminable rather than male or female. `stratum_key` returns None for
    that AND for an out-of-range age, and the candidate used to report both
    as "outside the age 30 to 79 range" -- telling a reader whose age was 45
    to go and fix their age. The two causes now say which one applies.
    """
    from core.qc import SEX_NOT_DETERMINABLE
    from econ.value_of_information import _lipid_panel_candidate

    unresolved = _lipid_panel_candidate(
        {"sex": SEX_NOT_DETERMINABLE, "age": 45, "sbp": 125.0, "egfr": 95.0})
    assert unresolved["economic_status"] == "MISSING_CURRENT_INFORMATION"
    assert unresolved["evsi"] is None
    assert "resolve sex" in unresolved["blocker"]
    assert "age 30 to 79" not in unresolved["blocker"]

    # A genuine age mismatch must still say so.
    too_young = _lipid_panel_candidate(
        {"sex": "male", "age": 25, "sbp": 125.0, "egfr": 95.0})
    assert too_young["economic_status"] == "POPULATION_MISMATCH"
    assert "age 30 to 79" in too_young["blocker"]


def test_a_withheld_evpi_renders_its_reason_instead_of_crashing():
    """ALSO FOUND BY RUNNING A REAL WHOLE GENOME, and it killed the report.

    `analyze_evpi` returns `available: True` with `evpi: None` when the
    licensed interval shapes disagree at reporting precision -- the point
    estimate is deliberately withheld. The renderer read that with
    `.get('evpi', 0)`, which does not fire on a present-but-None value, and
    died formatting None. A withheld ceiling must show why it was withheld,
    and must never be substituted with $0.
    """
    from report.renderers import build_voi_html

    gate = {"risk_adjusted": {"available": True, "roi_multiple": 2,
                              "reward_to_variability": 1,
                              "certainty_equivalent": 10,
                              "risk_aversion_gamma": 2, "note": ""}}
    html = build_voi_html(dict(
        gate, available=True,
        evpi={"available": True, "evpi": None,
              "evpi_withheld_because": "the licensed interval shapes disagree "
                                       "at reporting precision"}))
    assert "Not reported as a point estimate" in html
    assert "interval shapes disagree" in html
    assert "$0</strong>. Current information" not in html


# ── the two provenance repairs ───────────────────────────────────────────

def test_the_statin_effect_is_readable_from_the_source_it_cites():
    """FIX 1. The tier contract reserves `published` for a value a reader can
    read off the cited paper, and `derived` for one computed from it by a
    stated step. The old entry claimed `published` against CTT 2012, which
    prints RRR 0.21 overall per 1.0 mmol/L of LDL lowering on a composite
    that includes coronary revascularization over ~5 years. 0.27 was none of
    those numbers, and three estimand transfers stood between the citation
    and the use.

    It is now derived from USPSTF 2022, which reports the two components of
    PREVENT's own endpoint separately, so the revascularization-bearing
    composite can be avoided. Both component figures are asserted here, so
    the derivation cannot drift from the source it names.
    """
    q = ep.get("statin_rrr_primary")
    assert q.tier == "derived"
    assert "35997724" in q.citation
    assert "USPSTF 2022" in q.note or "USPSTF" in q.note

    mi_rrr, stroke_rrr = 1 - 0.67, 1 - 0.78          # JAMA 2022;328(8):754-771
    assert q.value == pytest.approx((mi_rrr + stroke_rrr) / 2, abs=5e-4), (
        "the value must remain the midpoint the note says it is")
    assert q.low == pytest.approx(stroke_rrr, abs=5e-3)
    assert q.high == pytest.approx(mi_rrr, abs=5e-3)
    assert q.low <= q.value <= q.high, (
        "an incidence-weighted composite lies between its components")
    assert q.validate() == [], q.validate()


def test_the_registry_still_clears_its_own_provenance_floor():
    """The retier that exposed this defect dropped the registry to 74.3%
    sourced, below the 75% floor the project asserts on itself. Re-sourcing
    the parameter is what restored it -- lowering the floor would have been
    the other way out and was not one. The author later lowered the floor to
    68% himself (decision D-045, 2026-11-19), with five retiers whose sources
    print no such figure: a label made true is not a value invented."""
    srcd = [q for q in ep._REGISTRY if q.tier in ("published", "derived")]
    pct = 100.0 * len(srcd) / len(ep._REGISTRY)
    assert pct >= 68.0, f"registry is {pct:.1f}% sourced"


def test_the_evsi_carries_the_same_evidence_state_as_the_gate_it_shares():
    """FIX 2. `health_economics` withholds a dollar figure on a PREVENT risk
    because the chain from a percentage to a dollar has unevidenced links.
    This module composes a relative risk reduction onto the same absolute
    risk and publishes dollars. Both can be defensible, but they cannot
    silently disagree about the evidence state -- so the state is IMPORTED
    from the gate rather than retyped here.
    """
    from econ.health_economics import PREVENT_EVIDENCE_STATE

    d = le.evaluate(**B).as_dict()
    assert d["risk_chain_evidence_state"] == PREVENT_EVIDENCE_STATE
    assert "not" in (d["risk_chain_caveat"] or "").lower()

    import pathlib
    src = pathlib.Path(le.__file__).read_text()
    assert "RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED" not in src, (
        "the state must be imported from the gate, never copied as a literal")


def test_the_threshold_is_declared_economic_and_not_the_guideline_cut():
    """The same report states 7.5% as the clinical statin-consideration
    threshold. This pathway acts at roughly 0.8%, derived from the economics.
    Both numbers appearing without the distinction would read as a
    contradiction to anyone who noticed."""
    d = le.evaluate(**B).as_dict()
    basis = d["decision_threshold_basis"]
    assert "economic optimum" in basis
    assert "7.5%" in basis and "NOT" in basis


def test_the_card_states_the_direction_and_withholds_the_verdict():
    """The rendered card used to print "is worth more than it costs to
    obtain" from a point estimate whose sign reverses at both ends of the
    willingness-to-pay range this model is run across. It also reported a
    switch probability with no direction, which a reader naturally reads
    backwards."""
    from econ.value_of_information import _lipid_panel_candidate
    from report.renderers import build_voi_html

    html = build_voi_html({"available": True, "candidate_information":
                           [_lipid_panel_candidate(dict(B))]})
    assert "worth more than it costs" not in html
    assert "worth less than it costs" not in html
    assert "argues the other way" in html
    assert "enumerated results" in html, "these are survey respondents"
    assert "simulated results" not in html
    assert "Evidence state:" in html


def test_the_quantity_is_named_evppi_because_that_is_what_it_computes():
    """The module computes perfect information, not sample information.

    `E[max] - max E` over a predictive distribution is the EVPPI integral.
    EVSI requires a likelihood and a posterior, and neither exists in this
    file. The distinction is not pedantic: a real lipid panel carries assay
    and within-person biological variability, so true EVSI is strictly lower
    than this, and submitting the number as EVSI invites rejection on the
    definition before the method is read.
    """
    from econ.lipid_evsi import evaluate
    d = evaluate(sex="F", age=48, sbp=125, egfr=95).as_dict()
    assert "evppi_on_measured_lipids" in d
    assert d["evppi_on_measured_lipids"] == d["evsi"], "alias must not drift"
    assert "upper bound" in d["evsi_note"]


def test_the_panel_cost_declares_what_it_leaves_out():
    """`PANEL_COST_EXCLUDES` was defined and never read, so `test_cost: 13.09`
    surfaced as though it were the cost of obtaining a panel."""
    from econ.lipid_evsi import PANEL_COST_EXCLUDES, evaluate
    d = evaluate(sex="F", age=48, sbp=125, egfr=95).as_dict()
    assert d["test_cost_excludes"] == list(PANEL_COST_EXCLUDES)
    assert d["test_cost_excludes"], "an empty exclusion list hides the caveat"
