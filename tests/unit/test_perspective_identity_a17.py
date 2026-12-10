# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A17 (2026-11-23): whose money a figure is belongs to its identity (MISSING-CONSTRUCTS R2).

`EconomicIdentity` had five fields. A figure's perspective lived on the quantity, in the additivity guard's keyword reading and in
prose, and none of it reached the credit ledger: two quantities that differ only in whose money they are shared one key (and read
as one consequence credited twice), while a societal and a health-care-sector figure for different consequences could be added
into one subtotal. The tests are named for what each one re-admits if it is deleted. Synthetic fixtures only.
"""
from __future__ import annotations

import pytest

from econ.attribution.economic_attribution import (
    AttributedQuantity,
    AttributionGap,
    MonetaryKind,
    PopulationScope,
    ProvenanceRef,
    UnattributedEconomicNumber,
    UncertaintyKind,
    UncertaintySpec,
    ValuationStatus,
)
from econ.qualification import qualified_surface as qs
from econ.qualification.double_counting import (
    LEGACY_CREDIT_RECORDS,
    AggregationRole,
    CreditRecord,
    DuplicateEconomicCredit,
    EconomicConstruct,
    EconomicIdentity,
    IdentitySource,
    MissingEconomicIdentity,
    MixedPerspectiveSubtotal,
    aggregate_by_perspective,
    aggregate_credits,
    assert_unique_credit,
)
from econ.qualification.economic_result import DimensionStatus
from econ.qualification.economic_result import EconomicResultGateway as G
from econ.qualification.perspective import Perspective
from econ.qualification.qualified_surface import QualifiedEconomics, Surface
from report.payload import EconomicsReportPayload
from report.validate import _check_headline_recomputed

HC = Perspective.HEALTHCARE_SECTOR
SOC = Perspective.SOCIETAL
OOP = Perspective.PATIENT_OUT_OF_POCKET
NONE_STATED = Perspective.UNSTATED
NMB = EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED
OFFSET = EconomicConstruct.COST_OFFSET_ONLY


def ident(pathway="p:a", intervention="i", outcome="o", *, construct=NMB, role=AggregationRole.PRIMARY, perspective=HC):
    return EconomicIdentity(economic_pathway_id=pathway, intervention_id=intervention, clinical_outcome_id=outcome,
                            economic_construct=construct, aggregation_role=role, perspective=perspective)


def rec(pathway="p:a", intervention="i", outcome="o", value=1000.0, *, construct=NMB, perspective=HC, component=""):
    role = AggregationRole.COMPONENT if component else AggregationRole.PRIMARY
    return CreditRecord(identity=ident(pathway, intervention, outcome, construct=construct, role=role, perspective=perspective),
                        value=value, headline_eligible=True, component_id=component)


# ── the field itself ──────────────────────────────────────────────────────────

def test_an_identity_with_no_perspective_cannot_be_built():
    """No default, on purpose: a default is the unchecked default `Money` carries on its perspective, and every site that builds an
    identity has to say which it means (`UNSTATED` included)."""
    with pytest.raises(TypeError, match="perspective"):
        EconomicIdentity(economic_pathway_id="p", intervention_id="i", clinical_outcome_id="o", economic_construct=NMB,
                         aggregation_role=AggregationRole.PRIMARY)


@pytest.mark.parametrize("not_a_member", ["HEALTHCARE_SECTOR", "healthcare sector", "societal", None, 1])
def test_only_a_perspective_member_is_a_perspective(not_a_member):
    """A string that only looks like a perspective is how a spelling drifts."""
    with pytest.raises(MissingEconomicIdentity, match="Perspective member"):
        ident(perspective=not_a_member)


def test_the_enum_is_one_class_however_it_is_imported():
    from econ.attribution import economic_attribution as ea
    from econ.qualification import additivity as add
    from econ.qualification import perspective as pm
    assert ea.Perspective is pm.Perspective
    assert add._Perspective is pm.Perspective


# ── the keys ─────────────────────────────────────────────────────────────────

def test_the_perspective_is_in_the_cluster_and_the_dedup_key():
    a, b = ident(perspective=HC), ident(perspective=SOC)
    assert a.cluster_key == ("i", "o", NMB.value, "HEALTHCARE_SECTOR")
    assert a.cluster_key != b.cluster_key
    assert a.credit_key == b.credit_key, "the credit key is the consequence, which is the same"
    ra, rb = rec(perspective=HC), rec(perspective=SOC)
    assert ra.dedup_key != rb.dedup_key
    part = rec(component="share", perspective=SOC)
    assert part.dedup_key == (*part.identity.cluster_key, "share"), "a component's name still follows the whole cluster key"


def test_two_records_that_differ_only_in_perspective_are_not_duplicate_credit():
    """One consequence counted from two perspectives is two quantities, not one credited twice."""
    assert_unique_credit([("hc", rec(perspective=HC).dedup_key), ("soc", rec(perspective=SOC).dedup_key)])


def test_two_records_of_one_perspective_still_are():
    """Anti-vacuity: adding a key part must not have loosened the rule."""
    with pytest.raises(DuplicateEconomicCredit, match="credited once"):
        assert_unique_credit([("a", rec(pathway="p:a", perspective=HC).dedup_key),
                              ("b", rec(pathway="p:b", perspective=HC).dedup_key)])
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_credits([rec(pathway="p:a", perspective=SOC), rec(pathway="p:b", perspective=SOC)])


def test_a_record_that_states_no_perspective_collides_with_a_declared_one_of_its_consequence():
    """The key tells declared perspectives apart. An unstated record cannot be shown to be a different quantity, so it collides
    with every record of its consequence; otherwise it would pass beside a declared one, the double count the key exists to catch."""
    for declared in (HC, SOC, OOP):
        with pytest.raises(DuplicateEconomicCredit, match="states no perspective"):
            aggregate_credits([rec(pathway="p:a", perspective=declared), rec(pathway="p:b", perspective=NONE_STATED)])


def test_an_unstated_record_of_another_consequence_does_not_collide():
    r = aggregate_credits([rec("p:a", "i1", "o1", 100.0, perspective=HC), rec("p:b", "i2", "o2", 5.0, perspective=NONE_STATED)])
    assert r.subtotal(NMB) == pytest.approx(105.0)


def test_the_sort_order_is_fixed_for_records_that_differ_only_in_perspective():
    recs = [rec(perspective=p) for p in (SOC, HC, OOP)]
    assert [r.identity.perspective for r in sorted(recs, key=lambda r: r.sort_key)] == [HC, OOP, SOC]
    assert sorted(recs, key=lambda r: r.sort_key) == sorted(reversed(recs), key=lambda r: r.sort_key)


# ── the subtotal ─────────────────────────────────────────────────────────────

def test_one_consequence_from_two_perspectives_is_a_mixed_subtotal_not_a_duplicate():
    with pytest.raises(MixedPerspectiveSubtotal):
        aggregate_credits([rec(pathway="p:a", perspective=HC), rec(pathway="p:b", perspective=SOC)])


def test_a_transfer_pair_is_refused_and_says_what_one_counts_as_the_other():
    with pytest.raises(MixedPerspectiveSubtotal, match="transfer"):
        aggregate_credits([rec("p:a", "i1", "o1", perspective=HC), rec("p:b", "i2", "o2", perspective=OOP)])


def test_a_nested_pair_is_refused_and_says_one_contains_the_other():
    """A societal figure contains the health-care-sector one: the most plausible-looking double count there is."""
    with pytest.raises(MixedPerspectiveSubtotal, match="contains the other"):
        aggregate_credits([rec("p:a", "i1", "o1", perspective=HC), rec("p:b", "i2", "o2", perspective=SOC)])


def test_a_record_that_states_no_perspective_is_not_a_second_perspective():
    """The additivity guard's rule: an unstated perspective is disclosed, never a conflict (as an empty unit is not)."""
    r = aggregate_credits([rec("p:a", "i1", "o1", 100.0, perspective=HC), rec("p:b", "i2", "o2", 50.0, perspective=NONE_STATED)])
    assert r.subtotal(NMB) == pytest.approx(150.0)


def test_one_declared_perspective_aggregates_as_before():
    r = aggregate_credits([rec("p:a", "i1", "o1", 100.0, perspective=SOC), rec("p:b", "i2", "o2", 40.0, perspective=SOC)])
    assert r.subtotal(NMB) == pytest.approx(140.0)


def test_the_guard_is_per_construct_so_two_constructs_may_state_two_perspectives():
    r = aggregate_credits([rec("p:a", "i1", "o1", 100.0, construct=NMB, perspective=HC),
                           rec("p:b", "i2", "o2", 9.0, construct=OFFSET, perspective=SOC)])
    assert r.subtotal(NMB) == pytest.approx(100.0)
    assert r.subtotal(OFFSET) == pytest.approx(9.0)


def test_aggregate_by_perspective_gives_one_subtotal_per_perspective():
    recs = [rec("p:a", "i1", "o1", 100.0, perspective=HC), rec("p:b", "i2", "o2", 40.0, perspective=HC),
            rec("p:c", "i3", "o3", 7.0, perspective=SOC), rec("p:d", "i4", "o4", 3.0, perspective=NONE_STATED)]
    by = aggregate_by_perspective(recs)
    assert list(by) == [HC, SOC, NONE_STATED]
    assert by[HC].subtotal(NMB) == pytest.approx(140.0)
    assert by[SOC].subtotal(NMB) == pytest.approx(7.0)
    assert by[NONE_STATED].subtotal(NMB) == pytest.approx(3.0), "an unstated record is its own group, never folded into a declared one"
    assert list(aggregate_by_perspective(reversed(recs))) == list(by), "input order does not matter"


def test_aggregate_by_perspective_keeps_the_duplicate_rule_inside_each_group():
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_by_perspective([rec(pathway="p:a", perspective=HC), rec(pathway="p:b", perspective=HC),
                                  rec(pathway="p:c", perspective=SOC)])


def test_the_serialized_result_names_each_contributing_perspective():
    d = aggregate_credits([rec("p:a", "i1", "o1", perspective=SOC), rec("p:b", "i2", "o2", perspective=SOC)]).to_dict()
    assert [c["perspective"] for c in d["contributing"]] == ["SOCIETAL", "SOCIETAL"]


def test_the_legacy_credits_state_no_perspective_and_stay_barred():
    assert LEGACY_CREDIT_RECORDS
    assert all(r.identity.perspective is NONE_STATED for r in LEGACY_CREDIT_RECORDS)
    assert aggregate_credits(LEGACY_CREDIT_RECORDS).subtotal(OFFSET) is None, "none of them enters a subtotal"


# ── the quantity and its identity ─────────────────────────────────────────────

def _quantity(perspective, identity_perspective):
    return AttributedQuantity(
        value=1.0, unit="USD", construct=OFFSET, identity=ident(construct=OFFSET, perspective=identity_perspective),
        perspective=perspective, valuation_status=ValuationStatus.VALUED,
        provenance=ProvenanceRef(MonetaryKind.PROGRAM_PAYMENT, "Jutkowitz 2017", "27916277", 2017),
        population=PopulationScope("asian", source_stratified=True, applies_without_stratum=False),
        uncertainty=UncertaintySpec(UncertaintyKind.INTERVAL_FROM_SOURCE, 0.5, 2.0), label="x")


def test_a_quantity_and_its_identity_must_state_the_same_perspective():
    assert _quantity(HC, HC).perspective is HC
    with pytest.raises(UnattributedEconomicNumber) as e:
        _quantity(HC, SOC)
    assert e.value.gap is AttributionGap.PERSPECTIVE_NOT_DECLARED
    assert "HEALTHCARE_SECTOR" in str(e.value) and "SOCIETAL" in str(e.value)


# ── the producers ────────────────────────────────────────────────────────────

def test_the_drug_gene_identities_state_the_health_care_sector_and_a_refusal_states_none():
    from econ.pathways.pgx.pgx_pathways import DECISION_IDENTITY
    credited = refused = 0
    for bid in DECISION_IDENTITY:
        identity, _source = qs._pgx_identity(bid, NMB)
        assert identity is not None, bid
        if identity.aggregation_role is AggregationRole.NON_AGGREGATABLE:
            refused += 1
            assert identity.perspective is NONE_STATED, bid
        else:
            credited += 1
            assert identity.perspective is HC, bid
    assert credited and refused, "the registry has both kinds, or this test checks one branch only"


@pytest.mark.parametrize("row, expected", [
    ({"perspective": "Healthcare sector (reference case)"}, HC),
    ({"perspective": "societal"}, SOC),
    ({"perspective": "the consumer, assuming full insurance coverage: the payer cost is reported apart"}, OOP),
    ({"model_context": {"setting": "US payer perspective"}}, HC),
    ({"perspective": "societal", "model_context": {"setting": "US payer perspective"}}, SOC),
    ({"perspective": "Healthcare sector (reference case), societal reported alongside"}, NONE_STATED),
    ({"perspective": "no keyword in here"}, NONE_STATED),
    ({"perspective": 5}, NONE_STATED),
    ({}, NONE_STATED),
])
def test_a_modeled_row_declares_the_perspective_the_additivity_guard_reads(row, expected):
    """The row's own text first, then its source setting; an ambiguous or silent row is UNSTATED, never guessed."""
    assert qs._modeled_perspective(row) is expected


def test_a_refusal_identity_states_no_perspective():
    identity, source = qs._refusal_identity("benefit:x:y", NMB)
    assert identity.perspective is NONE_STATED
    assert identity.aggregation_role is AggregationRole.NON_AGGREGATABLE
    assert source is IdentitySource.AUTHORITATIVE_MODEL_SPEC


# ── the surface: a total is in one perspective ───────────────────────────────

def _dims(tier="published"):
    return [DimensionStatus(d, True, tier, "fixture") for d in G.required_dimensions("NMB")]


def _row(pid, value, perspective=HC, *, tier="published", intervention=None, outcome=None):
    return G.build("NMB", value, "USD", dimensions=_dims(tier), benefit_id=pid, arm="individual_health", beneficiary="individual",
                   economic_identity=ident(pid, intervention or f"i::{pid}", outcome or f"o::{pid}", perspective=perspective),
                   identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)


def _surface(*rows) -> QualifiedEconomics:
    return QualifiedEconomics(tuple(rows), (Surface.PGX_FINDINGS,), ())


def test_a_headline_over_two_perspectives_holds_the_other_out_and_says_so():
    """The ledger refuses a mixed subtotal (`MixedPerspectiveSubtotal`); the surface must never ask it to, or one societal row would
    crash a report. It adds the reference case's rows, holds the others out and lists them with whose money they are."""
    q = _surface(_row("benefit:v:a", 500.0, HC), _row("benefit:v:b", 300.0, OOP), _row("benefit:v:c", 90.0, SOC))
    d = q.as_dict()
    assert d["reconciliation"]["headline_value"] == 500.0
    assert [c["benefit_id"] for c in d["reconciliation"]["contributions"]] == ["benefit:v:a"]
    assert d["reconciliation"]["n_other_perspective_excluded"] == 2
    held = d["headline"]["other_perspective_excluded"]
    assert sorted((x["benefit_id"], x["perspective"]) for x in held) == [
        ("benefit:v:b", "PATIENT_OUT_OF_POCKET"), ("benefit:v:c", "SOCIETAL")]
    assert {x["qualification"] for x in held} == {"evidence_qualified"}


def test_a_surface_of_one_perspective_has_nothing_held_out():
    d = _surface(_row("benefit:v:a", 500.0), _row("benefit:v:b", 300.0)).as_dict()
    assert d["reconciliation"]["headline_value"] == 800.0
    assert d["reconciliation"]["n_other_perspective_excluded"] == 0
    assert d["headline"]["other_perspective_excluded"] == []


def test_a_row_that_states_no_perspective_is_still_added():
    """The additivity verdict's convention, unchanged: an unstated perspective is disclosed there, never a conflict."""
    d = _surface(_row("benefit:v:a", 500.0, HC), _row("benefit:v:b", 300.0, NONE_STATED)).as_dict()
    assert d["reconciliation"]["headline_value"] == 800.0
    assert d["headline"]["other_perspective_excluded"] == []


def test_the_buckets_hold_other_perspectives_out_too():
    q = _surface(_row("benefit:v:a", 100.0, HC, tier="assumption"), _row("benefit:v:b", 40.0, SOC, tier="assumption"))
    head = q.as_dict()["headline"]
    assert head["assumption_driven_total"] == 100.0
    assert [(x["benefit_id"], x["qualification"]) for x in head["other_perspective_excluded"]] == [
        ("benefit:v:b", "assumption_driven")]


def test_the_held_out_rows_are_on_the_economics_page():
    from report.pages.economics.tables import build_qualified_economics_html
    html = build_qualified_economics_html(_surface(_row("benefit:v:a", 500.0, HC), _row("benefit:v:b", 300.0, SOC)))
    assert "Held out of every total" in html
    assert "benefit:v:b" in html and "SOCIETAL" in html


# ── the payload and the validator ───────────────────────────────────────────

def _payload(*rows) -> EconomicsReportPayload:
    p = EconomicsReportPayload()
    p.qualified_economics = _surface(*rows).as_dict()
    return p


def _errors(p):
    return [f.detail for f in _check_headline_recomputed(p)]


def test_the_published_rows_and_contributions_carry_the_perspective():
    p = _payload(_row("benefit:v:a", 500.0), _row("benefit:v:b", 300.0))
    qe = p.qualified_economics
    assert {r["identity"]["perspective"] for r in qe["results"]} == {"HEALTHCARE_SECTOR"}
    assert {c["perspective"] for c in qe["reconciliation"]["contributions"]} == {"HEALTHCARE_SECTOR"}
    assert qe["reconciliation"]["headline_value"] == 800.0
    assert _errors(p) == [], "the untampered payload passes"


def test_a_payload_that_held_a_row_out_for_its_perspective_passes():
    """The validator recomputes the headline on its own predicates: it must hold the societal row out as the producer did."""
    p = _payload(_row("benefit:v:a", 500.0), _row("benefit:v:b", 300.0, SOC))
    assert p.qualified_economics["reconciliation"]["headline_value"] == 500.0
    assert _errors(p) == []


def test_a_payload_that_credited_a_row_of_another_perspective_is_named_by_its_predicate():
    p = _payload(_row("benefit:v:a", 500.0), _row("benefit:v:b", 300.0))
    b = next(r for r in p.qualified_economics["results"] if r["benefit_id"] == "benefit:v:b")
    b["identity"]["perspective"] = "SOCIETAL"       # published as societal while still summed into the headline of 800
    found = _errors(p)
    assert any("perspective:" in d and "credited" in d for d in found), found
    assert any("recomputed" in d for d in found), found


def test_a_row_that_states_no_perspective_does_not_trip_the_validator():
    p = _payload(_row("benefit:v:a", 500.0), _row("benefit:v:b", 300.0))
    b = next(r for r in p.qualified_economics["results"] if r["benefit_id"] == "benefit:v:b")
    b["identity"]["perspective"] = "UNSTATED"
    assert _errors(p) == []


def test_an_old_payload_that_states_no_perspective_passes():
    p = _payload(_row("benefit:v:a", 500.0), _row("benefit:v:b", 300.0))
    for r in p.qualified_economics["results"]:
        r["identity"].pop("perspective")
    for c in p.qualified_economics["reconciliation"]["contributions"]:
        c.pop("perspective")
    assert _errors(p) == []
