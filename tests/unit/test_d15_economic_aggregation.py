# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D15 - one credit-attribution authority, proven by mutation.

Each test here mutates an input in one specific way and asserts the
aggregator notices. A test that merely calls the aggregator and checks
it returns something would pass against a function that adds every
number it is given, which is the defect.

Contract: docs/evidence/D15-AGGREGATION-SPEC.md
"""
from __future__ import annotations

import json

import pytest

from econ.double_counting import (
    LEDGER,
    LEGACY_CREDIT_RECORDS,
    NOT_AVAILABLE,
    AggregationRole,
    CreditRecord,
    DecompositionMode,
    DuplicateEconomicCredit,
    EconomicAggregationResult,
    EconomicConstruct,
    EconomicIdentity,
    ExclusionReason,
    MissingEconomicIdentity,
    aggregate_credits,
    naive_total,
)
from econ.qualification.perspective import Perspective

NMB = EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED
OFFSET = EconomicConstruct.COST_OFFSET_ONLY
CC = EconomicConstruct.COST_CONSEQUENCE_UNCOMBINED


def rec(pathway, intervention, outcome, value=1000.0, *,
        construct=NMB, role=AggregationRole.PRIMARY,
        headline=True, component=""):
    return CreditRecord(
        identity=EconomicIdentity(
            economic_pathway_id=pathway,
            intervention_id=intervention,
            clinical_outcome_id=outcome,
            economic_construct=construct,
            aggregation_role=role, perspective=Perspective.HEALTHCARE_SECTOR),
        value=value, headline_eligible=headline, component_id=component)


# ── Duplicate credit ──────────────────────────────────────────────────

def test_two_primaries_on_one_identity_raise():
    """The core claim. Two routes to one averted event, one credit."""
    with pytest.raises(DuplicateEconomicCredit, match="credited once"):
        aggregate_credits([
            rec("pgx:a", "statin_intensification", "ascvd_event", 5000.0),
            rec("pgx:b", "statin_intensification", "ascvd_event", 7000.0),
        ])


def test_duplicate_is_refused_not_silently_deduplicated():
    """Refusing is the point. Silently keeping one would let an author
    ship two PRIMARYs and never learn the second was discarded."""
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_credits([rec("p:x", "i", "o"), rec("p:y", "i", "o")])


def test_same_outcome_different_intervention_both_aggregate():
    r = aggregate_credits([
        rec("p:a", "statin_intensification", "ascvd_event", 5000.0),
        rec("p:b", "blood_pressure_control", "ascvd_event", 3000.0),
    ])
    assert r.subtotal(NMB) == pytest.approx(8000.0)
    assert len(r.contributing) == 2


def test_same_intervention_different_outcome_both_aggregate():
    r = aggregate_credits([
        rec("p:a", "statin_intensification", "ascvd_event", 5000.0),
        rec("p:a2", "statin_intensification", "ischemic_stroke", 2000.0),
    ])
    assert r.subtotal(NMB) == pytest.approx(7000.0)


# ── The convergence cases: many genes, one consequence ────────────────

def test_tricyclic_two_cytochrome_genes_is_one_credit():
    """MANDATORY CASE. CYP2D6 and CYP2C19 both inform one
    tricyclic-antidepressant dose. That is one management change
    preventing one adverse reaction, not two."""
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_credits([
            rec("pgx:tca:CYP2D6", "tca_dose_selection",
                "tca_adverse_reaction", 800.0),
            rec("pgx:tca:CYP2C19", "tca_dose_selection",
                "tca_adverse_reaction", 800.0),
        ])


def test_monogenic_fh_three_genes_converge_to_one_credit():
    """LDLR, APOB and PCSK9 are three genes and one intervention on one
    cardiovascular system."""
    genes = ["LDLR", "APOB", "PCSK9"]
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_credits([
            rec(f"benefit:monogenic:{g}", "lipid_lowering_therapy",
                "atherosclerotic_cardiovascular_event", 200_000.0)
            for g in genes])


def test_two_variants_in_one_gene_is_one_credit():
    """Compound heterozygosity is not two preventions."""
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_credits([
            rec("benefit:monogenic:LDLR:c.1A>G", "lipid_lowering_therapy",
                "atherosclerotic_cardiovascular_event"),
            rec("benefit:monogenic:LDLR:c.2T>C", "lipid_lowering_therapy",
                "atherosclerotic_cardiovascular_event"),
        ])


# ── Legitimate coexistence: the cases that must NOT raise ─────────────

def test_alternate_model_coexists_and_does_not_aggregate():
    """An alternate model shares the full identity by design. Raising
    here would reject a sensitivity comparison as double counting."""
    r = aggregate_credits([
        rec("pgx:clopidogrel", "antiplatelet_selection", "stent_thrombosis",
            4000.0),
        rec("pgx:clopidogrel:alt", "antiplatelet_selection",
            "stent_thrombosis", 9000.0,
            role=AggregationRole.BENCHMARK_ALTERNATE),
    ])
    assert r.subtotal(NMB) == pytest.approx(4000.0)
    assert (ExclusionReason.ROLE_IS_BENCHMARK_ALTERNATE
            in {x[1] for x in r.excluded})


def test_alternate_model_value_never_reaches_a_subtotal():
    """The alternate is the LARGER number here on purpose: if role were
    ignored the subtotal would be 13000, and if rank-style
    winner-take-all leaked in it would be 9000."""
    r = aggregate_credits([
        rec("p:base", "i", "o", 4000.0),
        rec("p:alt", "i", "o", 9000.0,
            role=AggregationRole.BENCHMARK_ALTERNATE),
    ])
    assert r.subtotal(NMB) == pytest.approx(4000.0)


def test_information_timing_arms_are_one_credit_not_two():
    """Both arms are the same carrier; the contrast is WHEN they know.
    Two timing arms authored as PRIMARY on one identity is the double
    count, and it must raise."""
    with pytest.raises(DuplicateEconomicCredit):
        aggregate_credits([
            rec("brca1:discovered_now", "risk_reducing_surgery",
                "breast_cancer", 50_000.0),
            rec("brca1:discovered_later", "risk_reducing_surgery",
                "breast_cancer", 30_000.0),
        ])


def test_information_timing_alternate_is_admissible():
    r = aggregate_credits([
        rec("brca1:discovered_now", "risk_reducing_surgery",
            "breast_cancer", 50_000.0),
        rec("brca1:discovered_later", "risk_reducing_surgery",
            "breast_cancer", 30_000.0,
            role=AggregationRole.BENCHMARK_ALTERNATE),
    ])
    assert r.subtotal(NMB) == pytest.approx(50_000.0)


# ── Decomposition ─────────────────────────────────────────────────────

def test_parent_and_components_never_share_a_subtotal():
    """Either the parent aggregates or its components do. Both would
    book the same value twice and the total would look plausible."""
    parent = rec("p:x", "i", "o", 1000.0)
    parts = [rec("p:x", "i", "o", 600.0, role=AggregationRole.COMPONENT,
                 component="screening"),
             rec("p:x", "i", "o", 400.0, role=AggregationRole.COMPONENT,
                 component="surgery")]

    top = aggregate_credits([parent, *parts])
    assert top.subtotal(NMB) == pytest.approx(1000.0)
    assert len(top.contributing) == 1

    bottom = aggregate_credits(
        [parent, *parts], decomposition=DecompositionMode.COMPONENTS_AGGREGATE)
    assert bottom.subtotal(NMB) == pytest.approx(1000.0)
    assert len(bottom.contributing) == 2

    assert top.subtotal(NMB) == pytest.approx(bottom.subtotal(NMB))


def test_two_components_of_one_parent_are_not_duplicate_credit():
    r = aggregate_credits(
        [rec("p:x", "i", "o", 600.0, role=AggregationRole.COMPONENT,
             component="a"),
         rec("p:x", "i", "o", 400.0, role=AggregationRole.COMPONENT,
             component="b")],
        decomposition=DecompositionMode.COMPONENTS_AGGREGATE)
    assert r.subtotal(NMB) == pytest.approx(1000.0)


def test_component_without_a_name_is_refused():
    with pytest.raises(MissingEconomicIdentity, match="component_id"):
        rec("p:x", "i", "o", 600.0, role=AggregationRole.COMPONENT)


def test_two_unnamed_components_would_be_indistinguishable():
    """Why the previous test matters: without a component name, two
    parts of one parent collide on the parent's own key."""
    a = rec("p:x", "i", "o", 600.0, role=AggregationRole.COMPONENT,
            component="a")
    b = rec("p:x", "i", "o", 400.0, role=AggregationRole.COMPONENT,
            component="b")
    assert a.dedup_key != b.dedup_key
    assert a.dedup_key[:3] == b.dedup_key[:3]


# ── External reference and refusal ────────────────────────────────────

def test_external_reference_never_aggregates():
    """A number a source reported is not a number this engine produced."""
    r = aggregate_credits([
        rec("f11", "i", "o", 96.0, role=AggregationRole.EXTERNAL_REFERENCE),
    ])
    assert r.subtotal(NMB) is None
    assert not r.is_available
    assert r.excluded[0][1] is ExclusionReason.ROLE_IS_EXTERNAL_REFERENCE


def test_refusal_carrying_a_source_value_leaks_nothing():
    """THE HIGHEST-RISK LEAKAGE PATH. The number is real, the citation
    is real, and only the attribution would be wrong -- so nothing
    about the value itself looks suspicious."""
    r = aggregate_credits([
        rec("refused:pathway", "i", "o", 96.0,
            role=AggregationRole.NON_AGGREGATABLE),
        rec("refused:pathway:src", "i", "o", 96.0,
            role=AggregationRole.EXTERNAL_REFERENCE),
    ])
    assert not r.is_available
    assert r.subtotal(NMB) is None
    assert len(r.excluded) == 2


def test_external_reference_is_reported_as_such_not_as_ineligible():
    """Both statements are true; only one is informative."""
    r = aggregate_credits([
        rec("f12", "i", "o", 96.0, headline=False,
            role=AggregationRole.EXTERNAL_REFERENCE),
    ])
    assert r.excluded[0][1] is ExclusionReason.ROLE_IS_EXTERNAL_REFERENCE


# ── Identity discipline ───────────────────────────────────────────────

@pytest.mark.parametrize("field", ["economic_pathway_id", "intervention_id",
                                   "clinical_outcome_id"])
def test_missing_identity_field_is_refused(field):
    kwargs = dict(economic_pathway_id="p", intervention_id="i",
                  clinical_outcome_id="o", economic_construct=NMB,
                  aggregation_role=AggregationRole.PRIMARY)
    kwargs[field] = ""
    with pytest.raises(MissingEconomicIdentity, match=field):
        EconomicIdentity(**kwargs, perspective=Perspective.HEALTHCARE_SECTOR)


def test_whitespace_is_not_an_identity():
    with pytest.raises(MissingEconomicIdentity):
        EconomicIdentity(economic_pathway_id="p", intervention_id="   ",
                         clinical_outcome_id="o", economic_construct=NMB,
                         aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)


def test_credit_record_carries_no_evidence_rank():
    """STRUCTURAL GUARANTEE, not a convention. The historical ledger
    picks cluster winners by evidence rank. If the canonical record
    also carried a rank, a future author would aggregate by it and D15
    would reappear inside its own fix. Role is authored; rank is not
    reachable from here."""
    assert "evidence_rank" not in CreditRecord.__dataclass_fields__
    assert "evidence_rank" not in EconomicIdentity.__dataclass_fields__


# ── Constructs do not mix ─────────────────────────────────────────────

def test_constructs_are_only_additive_with_themselves():
    for a in EconomicConstruct:
        for b in EconomicConstruct:
            assert a.additive_with(b) is (a is b)


def test_reproductive_cost_consequence_is_not_added_to_nmb():
    """The CFTR arm is a cost-consequence result with no defensible
    utility. Adding its cost side to an NMB produces a number with no
    interpretation, and the arithmetic does not complain."""
    r = aggregate_credits([
        rec("pgx:x", "i1", "o1", 5000.0, construct=NMB),
        rec("benefit:reproductive:cftr_partner_screening", "i2", "o2",
            1588.0, construct=CC),
    ])
    assert r.subtotal(NMB) == pytest.approx(5000.0)
    assert r.subtotal(CC) == pytest.approx(1588.0)
    assert set(r.qualifying_constructs) == {NMB, CC}


def test_same_identity_in_two_constructs_is_not_duplicate_credit():
    """A cost offset and an NMB for one averted event are two views of
    it, not two claims on it."""
    r = aggregate_credits([
        rec("p:x", "i", "o", 3000.0, construct=NMB),
        rec("p:x", "i", "o", 1200.0, construct=OFFSET),
    ])
    assert r.subtotal(NMB) == pytest.approx(3000.0)
    assert r.subtotal(OFFSET) == pytest.approx(1200.0)


def test_there_is_no_scalar_total():
    """No field named `total`. A scalar plus a construct label invites
    the first caller to render one construct as 'the number'."""
    r = aggregate_credits([rec("p:x", "i", "o", 1.0)])
    for forbidden in ("total", "headline_total", "grand_total",
                      "portfolio_total"):
        assert not hasattr(r, forbidden), forbidden
        assert forbidden not in \
            EconomicAggregationResult.__dataclass_fields__, forbidden


def test_sole_subtotal_is_absent_when_constructs_disagree():
    """More than one qualifying construct is not an error -- it means
    the honest answer is several numbers."""
    one = aggregate_credits([rec("p:x", "i", "o", 3000.0)])
    assert one.sole_subtotal == (NMB, pytest.approx(3000.0))

    two = aggregate_credits([rec("p:x", "i", "o", 3000.0),
                             rec("p:y", "i2", "o2", 9.0, construct=CC)])
    assert two.sole_subtotal is None


# ── Absent is not zero ────────────────────────────────────────────────

def test_nothing_qualifying_gives_absent_not_zero():
    r = aggregate_credits([
        rec("p:x", "i", "o", 1000.0, role=AggregationRole.NON_AGGREGATABLE),
    ])
    assert r.subtotal(NMB) is None
    assert r.subtotal(NMB) != 0
    assert r.to_dict()["subtotals"][NMB.value] == NOT_AVAILABLE


def test_empty_input_gives_absent_not_zero():
    r = aggregate_credits([])
    assert not r.is_available
    assert r.to_dict()["subtotals"] == {}
    assert r.sole_subtotal is None


def test_unregistered_value_is_unresolved_not_zero():
    """PALB2's shape: the authored record for this identity carries no
    registered value. Crediting zero would assert a measured
    consequence worth nothing."""
    r = aggregate_credits([
        rec("benefit:monogenic:PALB2", "enhanced_screening", "breast_cancer",
            None),
    ])
    assert r.subtotal(NMB) is None
    assert len(r.unresolved) == 1
    assert "credited zero" in r.unresolved[0][1]
    assert r.excluded[0][1] is ExclusionReason.VALUE_NOT_REGISTERED


def test_unresolved_does_not_fall_back_to_a_lower_ranked_value():
    """Falling back would attribute polygenic-score economics to a
    monogenic pathway - the source substitution refused everywhere
    else. The cluster is excluded, not rescued."""
    r = aggregate_credits([
        rec("benefit:monogenic:PALB2", "enhanced_screening", "breast_cancer",
            None),
        rec("prs:breast_cancer", "enhanced_screening", "breast_cancer",
            120_000.0, role=AggregationRole.BENCHMARK_ALTERNATE),
    ])
    assert r.subtotal(NMB) is None
    assert not r.is_available


# ── Headline gate is separate from numeric validity ───────────────────

def test_headline_only_defaults_to_the_strict_answer():
    """A caller who forgets the flag must not get a permissive total."""
    r = aggregate_credits([rec("p:x", "i", "o", 1000.0, headline=False)])
    assert r.headline_filtered is True
    assert r.subtotal(NMB) is None
    assert r.excluded[0][1] is ExclusionReason.NOT_HEADLINE_ELIGIBLE


def test_in_frame_run_and_headline_run_differ_and_are_labelled():
    recs = [rec("p:x", "i", "o", 1000.0, headline=False)]
    head = aggregate_credits(recs, headline_only=True)
    frame = aggregate_credits(recs, headline_only=False)
    assert head.subtotal(NMB) is None
    assert frame.subtotal(NMB) == pytest.approx(1000.0)
    assert head.headline_filtered != frame.headline_filtered


# ── The legacy quarantine ─────────────────────────────────────────────

def test_legacy_ledger_rows_cannot_reach_a_subtotal():
    """ACCEPTANCE CRITERION 4.8. The nine historical credits are round
    unsourced figures. Their naive total is $1,190,000 and their
    deduplicated total is $260,000; neither may become a headline."""
    r = aggregate_credits(LEGACY_CREDIT_RECORDS, headline_only=False)
    assert len(LEGACY_CREDIT_RECORDS) == len(LEDGER) == 9
    assert r.contributing == ()
    assert not r.is_available
    assert {x[1] for x in r.excluded} == {
        ExclusionReason.ROLE_IS_LEGACY_COMPATIBILITY}


def test_legacy_naive_total_is_the_size_of_the_averted_leak():
    assert naive_total() == pytest.approx(1_190_000.0)
    r = aggregate_credits(LEGACY_CREDIT_RECORDS, headline_only=False)
    assert all(v is None for _, v in r.subtotals)


def test_every_legacy_row_carries_the_quarantine_role():
    """Asserted on the data, so adding a tenth row without a role
    cannot pass silently."""
    assert all(x.identity.aggregation_role
               is AggregationRole.LEGACY_COMPATIBILITY
               for x in LEGACY_CREDIT_RECORDS)
    assert all(x.headline_eligible is False for x in LEGACY_CREDIT_RECORDS)


# ── Order independence ────────────────────────────────────────────────

def _spread():
    return [
        rec("p:a", "i1", "o1", 1234.56),
        rec("p:b", "i2", "o1", 0.07),
        rec("p:c", "i1", "o2", 987_654.321, construct=OFFSET),
        rec("p:d", "i3", "o3", 1e-9),
        rec("p:e", "i4", "o4", None),
        rec("p:f", "i5", "o5", 42.0, role=AggregationRole.EXTERNAL_REFERENCE),
        rec("p:g", "i1", "o1", 99.0,
            role=AggregationRole.BENCHMARK_ALTERNATE),
    ]


def test_permutation_invariance():
    """Magnitudes span 1e-9 to 1e6 on purpose: a left-to-right sum over
    two permutations of these floats can differ in the last bits, which
    is the version of order dependence hardest to notice."""
    import itertools
    base = aggregate_credits(_spread(), headline_only=False)
    recs = _spread()
    for perm in itertools.islice(itertools.permutations(recs), 40):
        other = aggregate_credits(list(perm), headline_only=False)
        assert other.subtotals == base.subtotals
        assert other.to_dict() == base.to_dict()


def test_reversed_input_is_identical():
    a = aggregate_credits(_spread(), headline_only=False)
    b = aggregate_credits(list(reversed(_spread())), headline_only=False)
    assert a.to_dict() == b.to_dict()


def test_idempotence_on_subtotals():
    """Re-aggregating what contributed changes no subtotal. It does not
    reproduce `excluded`, because those records were correctly not
    carried forward."""
    once = aggregate_credits(_spread(), headline_only=False)
    twice = aggregate_credits(list(once.contributing), headline_only=False)
    assert twice.subtotals == once.subtotals
    assert twice.excluded == ()


def test_determinism_is_byte_identical():
    a = json.dumps(aggregate_credits(_spread(), headline_only=False).to_dict(),
                   sort_keys=True)
    b = json.dumps(aggregate_credits(_spread(), headline_only=False).to_dict(),
                   sort_keys=True)
    assert a == b


def test_no_running_clamp_during_accumulation():
    """A negative contribution must survive. Clamping it would make the
    result depend on where in the order it appeared."""
    r = aggregate_credits([rec("p:a", "i1", "o1", 5000.0),
                           rec("p:b", "i2", "o2", -2000.0)],
                          headline_only=False)
    assert r.subtotal(NMB) == pytest.approx(3000.0)
    flipped = aggregate_credits([rec("p:b", "i2", "o2", -2000.0),
                                 rec("p:a", "i1", "o1", 5000.0)],
                                headline_only=False)
    assert flipped.subtotal(NMB) == pytest.approx(3000.0)


# ── Closed enumerations ───────────────────────────────────────────────

def test_exclusion_reasons_have_no_generic_option():
    banned = {"OTHER", "GENERIC", "UNKNOWN", "MISC", "UNSPECIFIED", "NA",
              "DEFAULT"}
    for r in ExclusionReason:
        # Tokens, not substrings: "NA" is a substring of "ALTERNATE" and a
        # substring check here fails on a perfectly specific reason.
        assert not (set(r.value.split("_")) & banned), r.value


def test_every_excluded_record_has_a_reason():
    r = aggregate_credits(_spread(), headline_only=False)
    assert all(isinstance(reason, ExclusionReason) for _, reason in r.excluded)
    assert len(r.contributing) + len(r.excluded) == len(_spread())


def test_only_primary_and_component_can_enter_a_subtotal():
    for role in AggregationRole:
        assert role.enters_subtotal is (
            role in (AggregationRole.PRIMARY, AggregationRole.COMPONENT))
