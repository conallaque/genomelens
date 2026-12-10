# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D15 phases 41, 49, 63 - refusals book nothing, and no numeric result
reaches a total without a complete identity.

Contract: docs/evidence/D15-AGGREGATION-SPEC.md §7.6
"""
from __future__ import annotations

import pytest

from econ.double_counting import (AggregationRole, EconomicConstruct,
                                  ExclusionReason, IdentitySource,
                                  aggregate_results)
from econ.double_counting import (is_refusal_sentinel,
                                  refusal_ground_of)
from econ.qualified_surface import (QualifiedEconomics,
                                    from_pgx_rows, from_pooled_economics,
                                    from_prevent, from_replacement_testing,
                                    from_reproductive, from_voi)
from econ.qualification.perspective import Perspective

_REFUSAL_SURFACES = {
    "voi": lambda: from_voi({"x": 1}),
    "prevent": lambda: from_prevent({}),
    "reproductive": lambda: from_reproductive({"display": {}}),
    "replacement": lambda: from_replacement_testing(
        {"total_usd": 990.6, "basis": "CMS CLFS 2025"}),
    "pooled": lambda: from_pooled_economics(
        {"pooled_economics": {"available": True, "cea": {"inmb": -300.0,
                                      "incremental_qaly": 0.01,
                                      "incremental_cost": 350.0}}}),
}


# ── PHASE 41: the refusal invariant ───────────────────────────────────

@pytest.mark.parametrize("name", sorted(_REFUSAL_SURFACES))
def test_every_refusal_surface_is_non_aggregatable(name):
    for r in _REFUSAL_SURFACES[name]():
        assert r.economic_identity is not None, (
            f"{name}: a refusal still needs enough pathway identity to "
            f"explain itself")
        assert (r.economic_identity.aggregation_role
                is AggregationRole.NON_AGGREGATABLE), name


@pytest.mark.parametrize("name", sorted(_REFUSAL_SURFACES))
def test_a_refusal_invents_no_causal_pair(name):
    """§7.6. Naming an intervention and an outcome for a rejected causal
    chain asserts the very claim the evidence review refused."""
    for r in _REFUSAL_SURFACES[name]():
        i = r.economic_identity
        assert is_refusal_sentinel(i.intervention_id), (name, i.intervention_id)
        assert is_refusal_sentinel(i.clinical_outcome_id), name
        # The sentinel names the GROUND of refusal, not just the fact of
        # it. A single generic sentinel once sat on rows refused for
        # non-transportability, whose causal chain exists and is
        # published -- so the sentinel's own name was false on most of
        # its uses.
        assert refusal_ground_of(i.intervention_id) is not None, name


@pytest.mark.parametrize("name", sorted(_REFUSAL_SURFACES))
def test_a_refusal_books_nothing_and_is_not_zero(name):
    q = QualifiedEconomics(results=tuple(_REFUSAL_SURFACES[name]()))
    assert q.total() is None, name
    assert q.total() != 0, name


def test_the_sentinel_is_not_an_empty_string():
    """'Explicitly not applicable' and 'missing' are different facts
    with different fixes. Collapsing them would make a completed
    refusal indistinguishable from an unmigrated producer."""
    from econ.double_counting import RefusalGround, refusal_sentinel
    v = refusal_sentinel(RefusalGround.NO_CAUSAL_CHAIN, "benefit:x")
    assert v and v.strip() == v
    assert "REFUSED" in v
    assert is_refusal_sentinel(v)
    assert not is_refusal_sentinel("")
    assert not is_refusal_sentinel("genotype_guided_warfarin_dosing")


def test_a_sentinel_cannot_be_built_without_its_pathway():
    """'Explicitly not applicable' has to say what it is not
    applicable to, or two unrelated refusals share one key."""
    from econ.double_counting import (MissingEconomicIdentity, RefusalGround,
                                      refusal_sentinel)
    with pytest.raises(MissingEconomicIdentity):
        refusal_sentinel(RefusalGround.NO_CAUSAL_CHAIN, "")


def test_a_refusal_sentinel_cannot_carry_an_aggregating_role():
    """CONSTRUCTION-TIME COUPLING. Authoring the pair and the role
    independently is how a refusal acquires a causal claim: the pair is
    written once, the role changes years later when an adjudication
    reopens, and nothing rechecks the pair."""
    from econ.double_counting import (AggregationRole, EconomicConstruct,
                                      EconomicIdentity,
                                      MissingEconomicIdentity, RefusalGround,
                                      refusal_sentinel)
    sv = refusal_sentinel(RefusalGround.EFFECT_NOT_ESTABLISHED, "benefit:x")
    for role in (AggregationRole.PRIMARY, AggregationRole.COMPONENT,
                 AggregationRole.BENCHMARK_ALTERNATE):
        with pytest.raises(MissingEconomicIdentity, match="cannot contribute"):
            EconomicIdentity("benefit:x", sv, sv,
                             EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
                             role, perspective=Perspective.HEALTHCARE_SECTOR)


def test_half_a_refusal_is_refused():
    from econ.double_counting import (AggregationRole, EconomicConstruct,
                                      EconomicIdentity,
                                      MissingEconomicIdentity, RefusalGround,
                                      refusal_sentinel)
    sv = refusal_sentinel(RefusalGround.NO_CAUSAL_CHAIN, "benefit:x")
    with pytest.raises(MissingEconomicIdentity, match="half a refusal"):
        EconomicIdentity("benefit:x", sv, "real_outcome",
                         EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
                         AggregationRole.NON_AGGREGATABLE, perspective=Perspective.HEALTHCARE_SECTOR)


def test_a_refused_pathway_does_not_name_the_outcome_its_trial_missed():
    """THE VIOLATION A HOSTILE REVIEW FOUND. Warfarin is adjudicated
    EFFECT_NOT_ESTABLISHED, and its identity named
    `warfarin_major_bleeding` as the canonical outcome -- while its own
    adjudication says attaching a major-bleeding cost "would monetize a
    component the trial looked for and did not establish". The identity
    asserted precisely the claim the evidence review refused."""
    from econ.double_counting import RefusalGround
    rows = [{"kind": "pgx", "gene": g, "canonical_benefit_id": "",
             "outcome_value": 100.0, "finding": g, "comparator": "uc",
             "provenance_basis": "syn",
             "result_qualification_reason": "fx"}
            for g in ("CYP2C9", "UGT1A1")]
    for r in from_pgx_rows(rows):
        i = r.economic_identity
        assert is_refusal_sentinel(i.clinical_outcome_id)
        assert "bleeding" not in i.clinical_outcome_id.split("::")[0]
        assert "neutropenia" not in i.clinical_outcome_id.split("::")[0]
        assert (refusal_ground_of(i.clinical_outcome_id)
                is RefusalGround.EFFECT_NOT_ESTABLISHED)


def test_two_unrelated_refusals_do_not_collide_on_the_sentinel():
    """THE COLLISION QUESTION, ANSWERED BY TEST RATHER THAN ARGUMENT.
    Every refusal shares the sentinel, so their credit keys are equal.
    They never meet because uniqueness is checked only over
    CONTRIBUTING records and nothing NON_AGGREGATABLE contributes."""
    rs = list(_REFUSAL_SURFACES["voi"]()) + list(
        _REFUSAL_SURFACES["prevent"]())
    # cluster_key, not credit_key: two CONSTRUCTS of one pathway
    # legitimately share a credit key -- a cost offset and an NMB for
    # one consequence are two views of it, not two claims on it. The
    # dedup basis is the credit key PLUS the construct.
    keys = [r.economic_identity.cluster_key for r in rs]
    # DISTINCT BY CONSTRUCTION, not merely harmless by exclusion
    # ordering. A shared sentinel gave two genuinely different
    # quantities one dedup key; nothing broke, because refusals never
    # contribute -- but that is safety by ordering, and the natural
    # "fix" for the resulting false positive would be loosening the
    # uniqueness rule itself.
    assert len(set(keys)) == len(keys), keys
    agg = aggregate_results(rs, headline_only=False)   # must not raise
    assert agg.contributing == ()
    assert not agg.is_available


def test_a_refusal_carries_no_source_reported_value_into_a_total():
    """The relocated F11/F12 values are EXTERNAL_REFERENCE and may
    never aggregate. Asserted on the registry, independently of the
    ledger's own role check -- defense in depth (§30)."""
    from econ.numeric_coverage import SOURCE_REPORTED
    assert SOURCE_REPORTED, "the registry must not be empty"
    for k, v in SOURCE_REPORTED.items():
        assert v.may_aggregate is False, k
        assert v.is_a_genomelens_output is False, k
        assert v.role == "EXTERNAL_REFERENCE", k


# ── PHASE 49: the quantity contract runs first ────────────────────────

def test_an_unregistered_quantity_never_reaches_the_ledger(monkeypatch):
    """ORDER IS LOAD-BEARING. An invalid NMB does not become valid
    because its identity is unique, so admissibility is settled before
    aggregation is asked anything."""
    import econ.double_counting as dc
    from econ.economic_result import (DimensionStatus,
                                      EconomicResultGateway as G)
    from econ.double_counting import EconomicIdentity

    seen = []
    real = dc.aggregate_credits
    monkeypatch.setattr(dc, "aggregate_credits",
                        lambda rs, **kw: (seen.append(len(list(rs)))
                                          or real(rs, **kw)))
    req = G.required_dimensions("EXPECTED_COST_OFFSET")
    r = G.build(
        "EXPECTED_COST_OFFSET", 500.0, "USD",
        dimensions=[DimensionStatus(d, True, "published") for d in req],
        arm="individual_health", benefit_id="benefit:x",
        economic_identity=EconomicIdentity(
            economic_pathway_id="benefit:x", intervention_id="i",
            clinical_outcome_id="o",
            economic_construct=EconomicConstruct.COST_OFFSET_ONLY,
            aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
        identity_source=IdentitySource.AUTHORITATIVE_MODEL_SPEC)
    q = QualifiedEconomics(results=(r,))
    assert q.total() is None
    assert seen == [0], (
        "the quantity contract must filter BEFORE the ledger is asked; "
        "an inadmissible quantity should never become a CreditRecord")


# ── PHASE 63: no unsafe numeric result ────────────────────────────────

def test_no_numeric_production_result_aggregates_without_full_identity():
    """Every result that CAN be credited carries a complete identity, a
    typed construct, a typed role and a provenance-classified source."""
    rows = [{"kind": "pgx", "gene": g, "canonical_benefit_id": "",
             "outcome_value": 100.0, "finding": f"{g} (drug)",
             "comparator": "usual care", "provenance_basis": "synthetic",
             "result_qualification_reason": "fixture"}
            for g in ("CYP2C9", "VKORC1", "UGT1A1", "CYP3A5", "SLCO1B1")]
    unsafe = []
    for r in from_pgx_rows(rows):
        if not r.aggregation_eligible:
            continue
        i = r.economic_identity
        if not (i.economic_pathway_id and i.intervention_id
                and i.clinical_outcome_id
                and isinstance(i.economic_construct, EconomicConstruct)
                and isinstance(i.aggregation_role, AggregationRole)
                and r.identity_source.admissible_for_aggregation):
            unsafe.append(r.quantity)
    assert unsafe == [], unsafe


def test_an_unmigrated_producer_is_counted_not_credited():
    """Migration progress is MEASURED, not asserted: an unmigrated row
    appears in `excluded` with a reason rather than vanishing."""
    rows = [{"kind": "monogenic", "gene": "LDLR",
             "canonical_benefit_id": "", "outcome_value": 5000.0,
             "finding": "LDLR", "comparator": "usual care",
             "provenance_basis": "synthetic",
             "result_qualification_reason": "fixture"}]
    rs = from_pgx_rows(rows)
    assert any(r.identity_source is IdentitySource.PROVISIONAL_LABEL_BASED
               for r in rs)
    reasons = {r.identity_exclusion_reason for r in rs}
    assert ExclusionReason.PROVISIONAL_IDENTITY_SOURCE in reasons


# ── Mutation-driven: three guards had no sensitive test ───────────────

def test_the_pooled_refusals_have_distinct_dedup_keys():
    """M7. THE ACTUAL COLLISION CASE, which the earlier test missed by
    using two surfaces whose constructs already differed. The pooled
    analysis emits ΔLY and ΔQALY, and BOTH are
    HEALTH_QUANTITY_NOT_MONETISED -- so an unscoped sentinel gave two
    genuinely different quantities one identical dedup key."""
    rs = _REFUSAL_SURFACES["pooled"]()
    ly = [r for r in rs if r.quantity == "ΔLY"]
    qaly = [r for r in rs if r.quantity == "ΔQALY"]
    assert ly and qaly, "precondition: the pooled surface emits both"
    a, b = ly[0].economic_identity, qaly[0].economic_identity
    assert a.economic_construct is b.economic_construct, (
        "precondition: they share a construct, which is what makes the "
        "sentinel the only thing separating them")
    assert a.cluster_key != b.cluster_key
    assert a.intervention_id != b.intervention_id


def test_every_pooled_refusal_key_is_distinct():
    rs = _REFUSAL_SURFACES["pooled"]()
    keys = [r.economic_identity.cluster_key for r in rs]
    assert len(set(keys)) == len(keys), keys


def test_a_valued_reproductive_result_cannot_enter_the_personal_headline():
    """M9. THE ARM FILTER. Family-cascade value accrues to a different
    beneficiary; adding it to a personal medical total is a category
    error whatever its evidence quality. Previously the reproductive
    arm was held out only by a hardcoded value=None and a hardcoded
    NON_AGGREGATABLE -- two one-line edits from leaking."""
    from econ.double_counting import EconomicIdentity
    from econ.economic_result import (DimensionStatus,
                                      EconomicResultGateway as G)
    req = G.required_dimensions("NMB")
    repro = G.build(
        "NMB", 5000.0, "USD",
        dimensions=[DimensionStatus(d, True, "published") for d in req],
        arm="reproductive", beneficiary="prospective_child",
        benefit_id="benefit:reproductive:x",
        economic_identity=EconomicIdentity(
            economic_pathway_id="benefit:reproductive:x",
            intervention_id="partner_carrier_screening",
            clinical_outcome_id="affected_offspring",
            economic_construct=(
                EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED),
            aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
        identity_source=IdentitySource.AUTHORITATIVE_MODEL_SPEC)
    q = QualifiedEconomics(results=(repro,))
    assert q.total() is None

    # THE BUCKET PATH IS WHERE THE ARM CHECK WAS ACTUALLY MISSING, and
    # asserting on the headline alone does not test it: `total()` runs
    # `headline_only=True`, so `EconomicResult.headline_eligible`
    # catches a non-individual arm there regardless. `bucket()` passes
    # `headline_only=False`, which switches that check off -- so the
    # probe has to be a result whose qualification tier lands in a
    # bucket rather than in the headline.
    synth = G.build(
        "NMB", 5000.0, "USD",
        dimensions=[DimensionStatus(d, True, "published") for d in req],
        synthetic=True,
        arm="reproductive", beneficiary="prospective_child",
        benefit_id="benefit:reproductive:synth",
        economic_identity=EconomicIdentity(
            economic_pathway_id="benefit:reproductive:synth",
            intervention_id="partner_carrier_screening",
            clinical_outcome_id="affected_offspring",
            economic_construct=(
                EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED),
            aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
        identity_source=IdentitySource.AUTHORITATIVE_MODEL_SPEC)
    b = QualifiedEconomics(results=(synth,)).bucket()
    assert b["scenario_or_synthetic_total"] is None, (
        "a reproductive-arm value reached a personal-medical bucket")
    for k, v in b.items():
        if k.endswith("_total"):
            assert v is None, (k, v)


def test_a_valued_individual_arm_result_does_enter():
    """The arm filter must not be a blanket refusal.

    The beneficiary is "individual", the vocabulary `economic_state` and the
    reconciliation's `n_cross_beneficiary` use. It was "patient", which the
    headline credited while the reconciliation counted the same row as
    cross-beneficiary -- a headline the validator then blocked. A beneficiary
    outside the vocabulary now fails closed, and that is asserted too."""
    from econ.double_counting import EconomicIdentity
    from econ.economic_result import (DimensionStatus,
                                      EconomicResultGateway as G)
    req = G.required_dimensions("NMB")

    def _r(beneficiary):
        return G.build(
            "NMB", 5000.0, "USD",
            dimensions=[DimensionStatus(d, True, "published") for d in req],
            arm="individual_health", beneficiary=beneficiary,
            benefit_id="benefit:x",
            economic_identity=EconomicIdentity(
                economic_pathway_id="benefit:x", intervention_id="i",
                clinical_outcome_id="o",
                economic_construct=(
                    EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED),
                aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
            identity_source=IdentitySource.AUTHORITATIVE_MODEL_SPEC)
    assert QualifiedEconomics(results=(_r("individual"),)).total() == \
        pytest.approx(5000.0)
    assert QualifiedEconomics(results=(_r("patient"),)).total() is None


def test_two_units_inside_one_construct_are_refused():
    """M12. A construct does not determine a unit: life-years and
    QALYs both sit in HEALTH_QUANTITY_NOT_MONETISED. The callers happen
    to pre-filter on unit, and a guard that lives only in the callers
    is not a guard on the authority."""
    from econ.double_counting import (CreditRecord, EconomicIdentity,
                                      MixedUnitSubtotal, aggregate_credits)
    hq = EconomicConstruct.HEALTH_QUANTITY_NOT_MONETISED

    def rec(pathway, unit, value):
        return CreditRecord(
            identity=EconomicIdentity(
                economic_pathway_id=pathway,
                intervention_id=f"i::{pathway}",
                clinical_outcome_id=f"o::{pathway}",
                economic_construct=hq,
                aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
            value=value, headline_eligible=True, unit=unit)

    with pytest.raises(MixedUnitSubtotal, match="dimensionally"):
        aggregate_credits([rec("p:a", "QALY", 1.0),
                           rec("p:b", "life-years", 2.0)],
                          headline_only=False)


def test_one_unit_inside_one_construct_is_fine():
    from econ.double_counting import (CreditRecord, EconomicIdentity,
                                      aggregate_credits)
    hq = EconomicConstruct.HEALTH_QUANTITY_NOT_MONETISED

    def rec(pathway, value):
        return CreditRecord(
            identity=EconomicIdentity(
                economic_pathway_id=pathway,
                intervention_id=f"i::{pathway}",
                clinical_outcome_id=f"o::{pathway}",
                economic_construct=hq,
                aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR),
            value=value, headline_eligible=True, unit="QALY")

    r = aggregate_credits([rec("p:a", 1.0), rec("p:b", 2.0)],
                          headline_only=False)
    assert r.subtotal(hq) == pytest.approx(3.0)
