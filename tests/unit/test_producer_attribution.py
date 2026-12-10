# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The bare-dict producers, routed through the attribution contract.

The migration's job is not to make every number pass. It is to make
every number either carry its attribution or say which axis it cannot
declare — and to stop a figure being credited on the strength of
looking like a number.
"""
from __future__ import annotations

import dataclasses
import pathlib

import pytest

import econ.producer_attribution as pa
from econ.double_counting import EconomicConstruct
from econ.economic_attribution import (
    AttributedQuantity,
    AttributionGap,
    MonetaryKind,
    Perspective,
    UnattributedEconomicNumber,
    ValuationStatus,
    assert_aggregatable,
    assert_renderable,
)
from econ.methods import engine as _engine
from econ.parameters import params as ep
from econ.producer_attribution import (
    BIA_MIXED_INPUTS,
    MIXED_NMB_PERSPECTIVE,
    NEUTRAL_HEALTH_VALUE,
    PRODUCERS,
    AttributionFailure,
    ProducerInput,
    attribute,
    attribute_all,
    audit_producer_registry,
    migration_audit,
    perspective_audit,
    supported_perspective,
)
from tools.dev.pipeline_source import run_source

ROOT = pathlib.Path(__file__).resolve().parents[2]

#: ONE REAL CALL, shared by the three producers that read it (A11). This fixture hand-built `monetized_health` as 12,500 under
#: the healthcare sector and 18,900 under the societal perspective, numbers the engine never returns: it sets both from one
#: product of QALYs and the threshold, so they are always equal. A fixture built to satisfy a value_key measures itself.
_DUAL = _engine.dual_perspective(1000.0, 0.05, conditions=[{"condition": "Alzheimer", "cases_averted": 0.01}])

RESULTS = {
    "engine.dual_perspective.healthcare_sector": _DUAL,
    "engine.dual_perspective.societal": _DUAL,
    "engine.dual_perspective.monetized_health": _DUAL,
    "markov.budget_impact": {"year5_net": 412000.0, "pmpm": 0.03},
    "decision.distributional_cea": {"equally_distributed_equivalent": 0.0871},
    "decision.evpi": {"evpi_per_person": 143.0},
    "decision.evppi": {"evppi": 61.0},
    "decision.population_evpi": {"population_evpi": 143000000.0},
    "value_of_information.real_option": {"option_value_of_waiting": 22.0},
    # `gross_benefit`, matching what `value_of_information` actually emits.
    # This said `gross_value`, which no code path writes -- so the fixture
    # satisfied a value_key that could never resolve in production.
    "value_of_information.employer_value":
        {"employer_value": {"gross_benefit": 5100.0}},
}


def test_every_declared_producer_is_resolved_one_way_or_the_other():
    out = attribute_all(RESULTS)
    assert set(out) == {s.producer_id for s in PRODUCERS}
    for pid, r in out.items():
        assert isinstance(r, (AttributedQuantity, AttributionFailure)), pid


def test_the_registry_is_not_stale():
    """A declared producer that no longer names real code is the defect
    the artifact-emission registry already caught once."""
    reg = audit_producer_registry(ROOT)
    assert reg["stale"] == [], reg["stale"]
    assert len(reg["verified"]) == reg["declared"]


# ── the point of the whole exercise ──────────────────────────────────────
def test_the_registry_audit_can_actually_report_staleness(monkeypatch):
    """The check must be able to fire, not merely be present.

    Disabling the staleness comparison breaks no test that only asserts
    `stale == []` -- the list is empty either way. This plants an entry
    naming a function that does not exist and requires the audit to
    surface it. Without this, the mutation that removes the check
    survives, which is the defect the house standard names.
    """
    import dataclasses

    import econ.producer_attribution as pa
    ghost = dataclasses.replace(pa.PRODUCERS[0],
                                producer_id="ghost",
                                func="a_function_that_does_not_exist")
    monkeypatch.setattr(pa, "PRODUCERS", (ghost,))
    reg = pa.audit_producer_registry(ROOT)
    assert [s["producer_id"] for s in reg["stale"]] == ["ghost"]
    assert "missing" in reg["stale"][0]["why"]
    assert reg["verified"] == []


def test_the_registry_audit_notices_a_missing_module(monkeypatch):
    import dataclasses

    import econ.producer_attribution as pa
    ghost = dataclasses.replace(pa.PRODUCERS[0], producer_id="ghost",
                                module="econ/no_such_module.py")
    monkeypatch.setattr(pa, "PRODUCERS", (ghost,))
    reg = pa.audit_producer_registry(ROOT)
    assert reg["stale"][0]["why"] == "module missing"


def test_the_dual_perspective_pair_cannot_be_summed():
    """`engine.py:1225` computes the societal `cost_averted` as healthcare + extra.

    Both figures are individually correct, which is what made this the
    most plausible-looking double-count in the engine. Before the
    migration nothing could refuse it, because neither carried a
    perspective.
    """
    out = attribute_all(RESULTS)
    hs = out["engine.dual_perspective.healthcare_sector"]
    soc = out["engine.dual_perspective.societal"]
    assert isinstance(hs, AttributedQuantity)
    assert isinstance(soc, AttributedQuantity)
    assert (hs.value, soc.value) == (1000.0, _DUAL["societal"]["cost_averted"])
    assert soc.value > hs.value        # the societal figure really does contain the sector's, plus the itemized additions
    assert soc.value - hs.value == _DUAL["delta"]
    assert hs.construct is soc.construct is EconomicConstruct.COST_OFFSET_ONLY
    assert_renderable(hs)
    assert_renderable(soc)             # each is fine alone
    with pytest.raises(UnattributedEconomicNumber) as e:
        assert_aggregatable([hs, soc])
    assert e.value.gap is AttributionGap.NESTED_PERSPECTIVES


def test_a_blocked_producer_keeps_its_number_and_names_the_axis():
    """Excluded and counted, never silently dropped."""
    r = attribute_all(RESULTS)["decision.evpi"]
    assert isinstance(r, AttributionFailure)
    assert r.gap is AttributionGap.PERSPECTIVE_NOT_DECLARED
    assert r.value == 143.0            # the figure survives
    assert not r.may_enter_a_headline  # it just cannot be credited
    assert "value_of_information.py:1873" in r.reason          # and it says where the defect is


def test_the_blocked_producers_have_three_root_causes():
    """Seven of ten producers cannot declare a perspective (A11, payer scan R1), for three reasons. FIVE share the per-person
    NMB that counts the health system's averted cost and the patient's own outlay in one numerator; ONE is a QALY times a
    threshold, the same number in both perspectives; ONE, the budget impact, declared a payer's administered rate on a
    consumer's list price. Each is recomputed from the producer's own inputs (`test_every_declared_perspective_...`)."""
    a = migration_audit(ROOT)
    assert (a["producers_declared"], a["attributable"], a["blocked"]) == (10, 3, 7)
    assert a["distinct_root_causes"] == 3
    causes = {k: sorted(v) for k, v in a["root_causes"].items()}
    assert causes[MIXED_NMB_PERSPECTIVE] == ["decision.evpi", "decision.evppi", "decision.population_evpi",
                                              "value_of_information.employer_value", "value_of_information.real_option"]
    assert causes[NEUTRAL_HEALTH_VALUE] == ["engine.dual_perspective.monetized_health"]
    assert causes[BIA_MIXED_INPUTS] == ["markov.budget_impact"]


def test_budget_impact_declares_no_payer_perspective_its_inputs_do_not_support():
    """A11 (payer scan R1). It declared a program's administered rate (`PAYER_PROGRAM_PAYMENT`), and its test price is the
    direct-to-consumer list price (`cost_wgs`), the person's own money, with two unsourced estimates beside it. So it is
    blocked, keeps its number, and says why. It was always a plan-sized figure in a single-person report, a scenario
    and never a headline."""
    bi = attribute_all(RESULTS)["markov.budget_impact"]
    assert isinstance(bi, AttributionFailure) and bi.gap is AttributionGap.PERSPECTIVE_NOT_DECLARED
    assert bi.value == 412000.0 and not bi.may_enter_a_headline
    assert "administered rate actually paid by a program" in bi.reason and "direct-to-consumer list price" in bi.reason
    spec = next(s for s in PRODUCERS if s.producer_id == "markov.budget_impact")
    assert spec.valuation_status is ValuationStatus.CONDITIONAL_ON_SCENARIO and spec.perspective is Perspective.UNSTATED


def test_monetized_health_is_one_number_under_two_perspective_labels():
    """A11. `dual_perspective` sets both results' `monetized_health` from one product of QALYs and the threshold, so a
    perspective cannot be declared for it; the perspectives differ only in `cost_averted`."""
    assert _DUAL["healthcare_sector"]["monetized_health"] == _DUAL["societal"]["monetized_health"] == round(
        _DUAL["healthcare_sector"]["qaly_gained"] * ep.value("wtp_per_qaly"))
    assert _DUAL["healthcare_sector"]["cost_averted"] != _DUAL["societal"]["cost_averted"]
    r = attribute_all(RESULTS)["engine.dual_perspective.monetized_health"]
    assert isinstance(r, AttributionFailure) and r.gap is AttributionGap.PERSPECTIVE_NOT_DECLARED
    assert r.value == _DUAL["healthcare_sector"]["monetized_health"]            # the figure survives, uncredited
    assert "supports no perspective of its own" in r.reason


def test_the_distributional_cea_is_stratum_gated():
    """It runs on a synthetic five-group cohort, not this genome. A
    stratified figure may not be charged to an unstratified person."""
    d = attribute_all(RESULTS)["decision.distributional_cea"]
    assert isinstance(d, AttributedQuantity)
    assert d.population.source_stratified
    assert not d.population.applies_without_stratum


# ── the two constructs the migration required ────────────────────────────
def test_ex_ante_and_ex_post_value_of_information_do_not_sum():
    """They answer different questions: EVPI is bounded by the loss from
    decision error, not by the health gain, and for anyone whose
    management would not change it is zero while the ex-post figure is
    not."""
    a = EconomicConstruct.VALUE_OF_INFORMATION_EX_ANTE
    b = EconomicConstruct.VALUE_OF_INFORMATION_EX_POST
    assert not a.additive_with(b)
    assert not b.additive_with(a)


def test_budget_impact_is_not_additive_with_per_person_net_cash():
    """Affordability and efficiency are different questions."""
    assert not EconomicConstruct.BUDGET_IMPACT_NET_CASH.additive_with(
        EconomicConstruct.NET_CASH_FLOW_NO_HEALTH_TERM)


# ── absence handling ─────────────────────────────────────────────────────
def test_a_missing_value_is_a_named_failure_not_a_zero():
    r = attribute(
        next(s for s in PRODUCERS if s.producer_id == "engine.dual_perspective.healthcare_sector"),
        {})
    assert isinstance(r, AttributionFailure)
    assert r.gap is AttributionGap.VALUATION_CARRIES_NO_NUMBER
    assert r.value is None


def test_every_producer_without_an_interval_says_why():
    """A missing interval must be declared missing. Six of the nine here
    have none, and each states the reason rather than rendering a
    zero-width band."""
    from econ.economic_attribution import UncertaintyKind
    for s in PRODUCERS:
        if s.uncertainty.kind is UncertaintyKind.POINT_WITH_DECLARED_ABSENCE:
            assert s.uncertainty.absence_reason.strip(), s.producer_id


def test_the_audit_reports_the_counts_the_migration_is_answerable_for():
    a = migration_audit(ROOT)
    assert a["producers_declared"] == a["attributable"] + a["blocked"]
    assert a["attributable"] == a["headline_eligible"] + a["scenario_only"]
    assert a["carrying_an_interval"] + a["declared_absent_interval"] == \
        a["producers_declared"]


def test_no_producer_declares_an_unstated_monetary_kind():
    """`ProvenanceRef` would raise, so this is a registry-shape check
    that fails at import time rather than at run time."""
    from econ.economic_attribution import MonetaryKind
    for s in PRODUCERS:
        assert s.monetary_kind is not MonetaryKind.UNSTATED, s.producer_id


def test_a_blocked_producer_is_blocked_by_perspective_not_by_convenience():
    """`blocked_by` must name a defect, not merely say 'todo'."""
    for s in PRODUCERS:
        if s.is_blocked:
            assert len(s.blocked_by) > 60, s.producer_id
            assert ".py:" in s.blocked_by, s.producer_id


# ── curated tables ───────────────────────────────────────────────────────
def test_every_live_curated_entry_has_declared_facts():
    """A gene added to GENE_ANCHORS cannot acquire an attribution nobody
    wrote, and a facts row cannot outlive the entry it describes."""
    from econ.producer_attribution import curated_migration_audit
    a = curated_migration_audit()
    assert a["entries_without_facts"] == [], a["entries_without_facts"]
    assert a["facts_without_a_live_entry"] == [], \
        a["facts_without_a_live_entry"]
    assert a["entries_in_live_tables"] == a["entries_with_declared_facts"]


def test_a_new_hand_listed_entry_is_reported_as_having_no_facts(monkeypatch):
    """`HLA_ECONOMICS` facts are hand-listed, so a new allele has none."""
    import econ.health_economics as he
    import econ.producer_attribution as pa
    monkeypatch.setattr(he, "HLA_ECONOMICS",
                        {**he.HLA_ECONOMICS,
                         "HLA-X*99:01": {"outcome_value": 1.0, "src": "x"}})
    a = pa.curated_migration_audit()
    assert "HLA_ECONOMICS[HLA-X*99:01]" in a["entries_without_facts"]


def test_a_new_gene_anchor_gets_derived_facts_with_unstated_ascertainment(
        monkeypatch):
    """`GENE_ANCHORS` facts are DERIVED from the live table, so a new gene
    acquires a row automatically -- which is right, and is exactly why
    the ascertainment lookup must fall to `unstated` rather than to a
    plausible default. A gene whose penetrance ascertainment nobody
    stated must not inherit one.
    """
    import econ.gene_anchors as ga
    import econ.producer_attribution as pa
    monkeypatch.setattr(ga, "GENE_ANCHORS",
                        {**ga.GENE_ANCHORS,
                         "NEWGENE": {"coi_key": "CAD", "outcome_value": 1.0}})
    facts = {f.key: f for f in pa._anchor_facts()}
    assert "NEWGENE" in facts
    assert facts["NEWGENE"].stratum_id == "unstated"
    # ...and the ascertainment invariant now fails, which is the point
    with pytest.raises(AssertionError):
        assert all(f.stratum_id != "unstated" for f in pa._anchor_facts()), \
            "a gene with no declared ascertainment"


def test_the_audit_reports_a_facts_row_that_outlived_its_entry(monkeypatch):
    """The orphan check must be able to fire.

    Asserting `facts_without_a_live_entry == []` passes whether or not
    the comparison runs -- the same trivially-satisfied shape that let
    the producer-registry staleness mutation survive. This plants a
    facts row for an allele that is not in the live table.
    """
    import dataclasses

    import econ.producer_attribution as pa
    orphan = dataclasses.replace(pa.CURATED_FACTS[0], key="HLA-GONE*00:01")
    monkeypatch.setattr(pa, "CURATED_FACTS",
                        pa.CURATED_FACTS + (orphan,))
    a = pa.curated_migration_audit()
    assert "HLA_ECONOMICS[HLA-GONE*00:01]" in a["facts_without_a_live_entry"]


def test_every_curated_entry_reports_all_its_gaps_not_just_the_first():
    """Construction stops at the first raise, and the first gap then
    shadows the rest. All thirteen fail on price year, which would hide
    whether any other axis also failed."""
    from econ.producer_attribution import (CURATED_FACTS,
                                           probe_curated_gaps)
    from econ.economic_attribution import AttributionGap
    import dataclasses
    broken = dataclasses.replace(
        CURATED_FACTS[0], applies_without_stratum=True,
        intervention_id="", uncertainty_absence_reason="")
    gaps = {g for g, _ in probe_curated_gaps(broken, {})}
    assert AttributionGap.PRICE_YEAR_NOT_DECLARED in gaps
    assert AttributionGap.STRATUM_GATE_MISSING in gaps
    assert AttributionGap.IDENTITY_NOT_DECLARED in gaps
    assert AttributionGap.UNCERTAINTY_NOT_DECLARED in gaps
    assert AttributionGap.VALUATION_CARRIES_NO_NUMBER in gaps
    assert len(gaps) >= 5


def test_no_curated_monetary_figure_declares_a_price_year():
    """A finding, recorded as a test so it cannot quietly change.

    All thirteen curated entries in both tables carry undated dollars.
    A publication year is not a price year: a 2015 paper may report 2012
    dollars, and inferring one from the other would be invention.
    """
    from econ.producer_attribution import curated_migration_audit
    a = curated_migration_audit()
    assert a["all_gaps"].get("PRICE_YEAR_NOT_DECLARED") == 13


def test_every_curated_entry_declares_why_it_has_no_interval():
    """GENE_ANCHORS has no interval field at all, so penetrance and rrr
    never reach the tornado. That must be stated, not silent."""
    from econ.producer_attribution import CURATED_FACTS, _anchor_facts
    for f in list(CURATED_FACTS) + list(_anchor_facts()):
        assert f.uncertainty_absence_reason.strip(), f"{f.table}[{f.key}]"


def test_the_hla_entries_are_declared_not_chargeable_without_a_stratum():
    """Carrier frequency spans an order of magnitude by ancestry and the
    published US ICER crosses the threshold between groups."""
    from econ.producer_attribution import CURATED_FACTS
    hla = [f for f in CURATED_FACTS if f.table == "HLA_ECONOMICS"]
    assert len(hla) == 3
    for f in hla:
        assert f.source_stratified
        assert not f.applies_without_stratum


def test_the_declared_hla_scope_is_enforceable_in_production():
    """THE DEFECT, MEASURED RATHER THAN ASSERTED, AND ITS REPAIR.

    A figure declared not-chargeable-without-a-stratum is only gated if
    the function charging it can see the stratum. `_hla_findings` used to
    take `hla_result` and nothing else; it now also takes the person's
    ancestry and their observed age and sex, so the declared scope is one
    production can honor. Declaring the scope without this check would
    read as a guarantee.
    """
    from econ.producer_attribution import scope_enforceability
    r = scope_enforceability(ROOT)["HLA_ECONOMICS"]
    assert r["consumer_found"]
    assert r["entries_declare_a_stratum"]
    assert r["consumer_parameters"] == ["hla_result", "ancestry", "person"]
    assert r["consumer_can_see_a_stratum"]
    assert r["declared_scope_is_enforceable"]


def test_scope_enforceability_passes_where_no_stratum_is_declared():
    """Anti-vacuity: the check must not fail everything."""
    from econ.producer_attribution import scope_enforceability
    assert scope_enforceability(ROOT)["GENE_ANCHORS"][
        "declared_scope_is_enforceable"]


def test_penetrance_ascertainment_is_declared_for_every_anchor():
    """Family-ascertained penetrance is inflated relative to
    population-ascertained, and the direction is known. A gene with no
    ascertainment entry falls to 'unstated'."""
    from econ.producer_attribution import _anchor_facts
    facts = _anchor_facts()
    assert len(facts) == 10
    assert all(f.stratum_id != "unstated" for f in facts), \
        [f.key for f in facts if f.stratum_id == "unstated"]
    assert {f.stratum_id for f in facts} >= {
        "family_clinic_ascertained", "surveilled_prospective_cohort",
        "unsourced"}


# ── the pipeline emits the attribution state ─────────────────────────────
def test_the_payload_carries_the_attribution_state():
    """An unattributed figure must be visible in the artifact, not only
    in a test."""
    import ast as _ast
    src = run_source()
    assert '_pdoc["economic_attribution"]' in src
    tree = _ast.parse(src)          # the wiring must at least parse
    assert tree is not None
    # and the three audits it reports must all be importable and callable
    from econ.producer_attribution import (curated_migration_audit,
                                           migration_audit,
                                           scope_enforceability)
    import json
    json.dumps({"producers": migration_audit(),
                "curated_tables": curated_migration_audit(),
                "scope_enforceability": scope_enforceability()},
               default=str)


def test_the_root_cause_reaches_the_artifact_whole():
    """A truncated reason publishes the file:line and drops the diagnosis.

    `root_causes` was emitted as `{k[:70] + "...": v}`. The first 70
    characters of MIXED_NMB_PERSPECTIVE are the location; the clause that
    says *why* -- three payers in one numerator -- begins after it. A
    reader of the payload got the address of the problem and none of the
    finding, which is the opposite of what this block is for.
    """
    from econ.producer_attribution import MIXED_NMB_PERSPECTIVE
    audit = migration_audit()
    causes = audit["root_causes"]
    assert causes, "no root causes to check"
    assert not any(k.endswith("...") for k in causes), (
        f"a root cause is still prefix-truncated: {list(causes)}")
    assert MIXED_NMB_PERSPECTIVE in causes, (
        "the full cause is not the key; got: "
        f"{[k[:90] for k in causes]}")
    # the diagnosis, not just the address
    assert "two payers' money in one number" in (
        " ".join(causes).lower())


def test_two_causes_sharing_a_prefix_do_not_collapse(monkeypatch):
    """Planted, because asserting on today's data proves nothing.

    There is exactly one root cause in the live registry, so a test that
    only reads `migration_audit()` passes whether or not the key is
    lossy. This plants a second cause that agrees with the first for 70
    characters and then diverges: under the truncating comprehension the
    two collapsed to one entry and the second producer vanished from the
    map while `distinct_root_causes` still counted it.
    """
    import dataclasses

    import econ.producer_attribution as pa

    blocked = [s for s in pa.PRODUCERS if s.is_blocked]
    assert len(blocked) >= 2, "need two blocked producers to plant with"
    shared = pa.MIXED_NMB_PERSPECTIVE[:70]
    assert ";" not in shared, "the grouping key splits on ';'"
    a = dataclasses.replace(blocked[0], blocked_by=shared + "cause ONE")
    b = dataclasses.replace(blocked[1], blocked_by=shared + "cause TWO")
    monkeypatch.setattr(pa, "PRODUCERS", (a, b))

    audit = pa.migration_audit()
    causes = audit["root_causes"]
    assert audit["distinct_root_causes"] == 2
    assert len(causes) == audit["distinct_root_causes"], (
        f"{audit['distinct_root_causes']} causes counted but "
        f"{len(causes)} emitted -- the map contradicts the count")
    survivors = {p for v in causes.values() for p in v}
    assert survivors == {a.producer_id, b.producer_id}, (
        f"a blocked producer was dropped from the map: {survivors}")


# ── a declared perspective is the one the inputs support (A11, payer scan R1) ────────────────────────────────────────────
def test_every_declared_perspective_is_the_one_its_inputs_support():
    a = perspective_audit()
    assert a["mismatches"] == [] and a["unknown_params"] == [], a
    assert a["checked"] == 9                       # every producer but the distributional CEA, which is not money
    by = {r["producer_id"]: r for r in a["rows"]}
    assert by["engine.dual_perspective.societal"]["supported"] == "SOCIETAL"
    assert by["engine.dual_perspective.healthcare_sector"]["supported"] == "HEALTHCARE_SECTOR"
    assert by["markov.budget_impact"]["why_none"] == "mixed: HEALTHCARE_SECTOR, PATIENT_OUT_OF_POCKET"


def test_a_producer_is_blocked_exactly_when_its_inputs_support_no_perspective():
    for s in PRODUCERS:
        if s.monetary_kind is MonetaryKind.NOT_MONETARY:
            continue
        supported, _ = supported_perspective(s.inputs)
        assert s.is_blocked == (supported is Perspective.UNSTATED), s.producer_id
        assert s.perspective is supported, s.producer_id


def test_the_derivation_reads_whose_money_each_input_is():
    P = Perspective
    assert supported_perspective([ProducerInput("a", P.HEALTHCARE_SECTOR), ProducerInput("b", None)]) == (
        P.HEALTHCARE_SECTOR, "")
    assert supported_perspective([ProducerInput("a", P.HEALTHCARE_SECTOR), ProducerInput("b", P.SOCIETAL)]) == (
        P.SOCIETAL, "")                                  # societal contains it
    assert supported_perspective([ProducerInput("a", P.PATIENT_OUT_OF_POCKET), ProducerInput("b", P.HEALTHCARE_SECTOR)]) == (
        P.UNSTATED, "mixed: HEALTHCARE_SECTOR, PATIENT_OUT_OF_POCKET")
    assert supported_perspective([ProducerInput("a", None)]) == (P.UNSTATED, "no input states whose money it is")
    assert supported_perspective([]) == (P.UNSTATED, "no input states whose money it is")


def test_the_audit_catches_a_declaration_the_inputs_do_not_support(monkeypatch):
    """Planted, because asserting on today's registry proves nothing about whether the check can fail: the budget impact as it
    was declared before A11 (a program's rate, unblocked) over inputs that include a consumer's list price."""
    bia = next(s for s in pa.PRODUCERS if s.producer_id == "markov.budget_impact")
    old = dataclasses.replace(bia, perspective=Perspective.PAYER_PROGRAM_PAYMENT, blocked_by="")
    monkeypatch.setattr(pa, "PRODUCERS", (old,))
    a = pa.perspective_audit()
    assert [r["producer_id"] for r in a["mismatches"]] == ["markov.budget_impact"]
    assert a["mismatches"][0]["declared"] == "PAYER_PROGRAM_PAYMENT" and a["mismatches"][0]["supported"] == "UNSTATED"
    # an input that names a parameter the registry does not hold is reported
    ghost = dataclasses.replace(bia, inputs=(ProducerInput("a ghost", None, "no_such_parameter"),))
    monkeypatch.setattr(pa, "PRODUCERS", (ghost,))
    assert pa.perspective_audit()["unknown_params"] == [{"producer_id": "markov.budget_impact", "param": "no_such_parameter"}]


def test_the_payload_block_carries_the_perspective_audit():
    a = migration_audit(ROOT)["perspective_audit"]
    assert a == {"checked": 9, "mismatches": [], "unknown_params": []}
