# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""COMPONENT_PARENT_DOUBLE_COUNT = 0: a component is never credited beside
its parent.

One PGx row emits two results on one pathway: an expected cost offset (a
benefit component, construct COST_OFFSET_ONLY) and a 3-year NPV that already
nets that offset against the spend (a net figure, NET_CASH_FLOW_NO_HEALTH_TERM).
`additive` was keyed on the pathway id alone, so with both qualified the NPV
was the headline and the cost offset was marked additive and headline-eligible
beside it. The reconciliation also described each contribution by the FIRST
result on its pathway, so the NPV's contribution could report the cost
offset's state. Synthetic fixtures only.
"""
from __future__ import annotations

import pytest

from econ.double_counting import (AggregationRole, EconomicConstruct as EC,
                                  EconomicIdentity, IdentitySource)
from econ.economic_result import (DimensionStatus, EconomicResultGateway as G,
                                  Unestablished)
from econ.qualified_surface import QualifiedEconomics, Surface
from econ.qualification.perspective import Perspective

PID = "benefit:pgx:synthetic_pair"


def _ident(pid, construct, role=AggregationRole.PRIMARY):
    return EconomicIdentity(
        economic_pathway_id=pid, intervention_id=f"i::{pid}",
        clinical_outcome_id=f"o::{pid}", economic_construct=construct,
        aggregation_role=role, perspective=Perspective.HEALTHCARE_SECTOR)


def _row(quantity, value, construct, *, pid=PID, tier="published",
         missing=()):
    dims = [DimensionStatus(d, False, "missing", "fixture gap",
                            unestablished_reason=Unestablished.MISSING)
            if d.value in missing else
            DimensionStatus(d, True, tier, "fixture")
            for d in G.required_dimensions(quantity)]
    return G.build(quantity, value, "USD", dimensions=dims, benefit_id=pid,
                   arm="individual_health", beneficiary="individual",
                   economic_identity=_ident(pid, construct),
                   identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)


def _offset(value=204.0, **kw):
    return _row("EXPECTED_COST_OFFSET", value, EC.COST_OFFSET_ONLY, **kw)


def _npv(value=-4.85, **kw):
    return _row("NPV_BENEFIT_MINUS_SPEND", value,
                EC.NET_CASH_FLOW_NO_HEALTH_TERM, **kw)


def _q(*results):
    return QualifiedEconomics(tuple(results), (Surface.PGX_FINDINGS,), ())


def _by_quantity(d):
    return {(x["benefit_id"], x["quantity"]): x for x in d["results"]}


def test_the_pgx_pair_credits_the_npv_and_not_its_cost_offset():
    d = _q(_offset(), _npv()).as_dict()
    rec = d["reconciliation"]
    assert rec["headline_value"] == -4.85
    assert rec["headline_construct"] == EC.NET_CASH_FLOW_NO_HEALTH_TERM.value
    rows = _by_quantity(d)
    npv, off = (rows[(PID, "NPV_BENEFIT_MINUS_SPEND")],
                rows[(PID, "EXPECTED_COST_OFFSET")])
    assert npv["additive"] is True and npv["headline_eligible"] is True
    # Both flags were True on the cost offset: one saving counted twice.
    assert off["additive"] is False
    assert off["headline_eligible"] is False
    assert off["economic_state"] == "QUALIFIED", "still shown, with its state"


def test_a_contribution_is_described_by_its_own_row_not_its_neighbour():
    """The cost offset is listed first and has no established comparator,
    so it is UNRESOLVED; the NPV is evidence-qualified. Read from the first
    row on the pathway, the NPV's contribution reported the offset's state
    and 'no established comparator' -- a false contradiction on a clean
    headline, and a real one would have been hidden the same way."""
    q = _q(_offset(missing=("comparator",)), _npv())
    rec = q.reconciliation()
    (c,) = rec["contributions"]
    assert c["quantity"] == "NPV_BENEFIT_MINUS_SPEND"
    assert c["qualification"] == "evidence_qualified"
    assert c["bookable"] is True and c["comparator_established"] is True
    assert rec["n_without_comparator"] == 0


def test_additive_is_exactly_the_credited_results_on_a_two_construct_pathway():
    """A pathway carrying a net benefit and a component in another construct,
    beside a second pathway: exactly the two net benefits are additive."""
    q = _q(_row("NMB", 500.0, EC.NET_MONETARY_BENEFIT_QALY_BASED,
                pid="benefit:t:a"),
           _row("COST_AVERTED", 450.0, EC.COST_OFFSET_ONLY,
                pid="benefit:t:a"),
           _row("NMB", 300.0, EC.NET_MONETARY_BENEFIT_QALY_BASED,
                pid="benefit:t:b"))
    d = q.as_dict()
    rec = d["reconciliation"]
    assert rec["headline_value"] == 800.0 and rec["residual"] == 0.0
    credited = {(c["pathway_id"], c["quantity"]) for c in rec["contributions"]}
    assert credited == {("benefit:t:a", "NMB"), ("benefit:t:b", "NMB")}
    for x in d["results"]:
        assert x["additive"] is ((x["benefit_id"], x["quantity"]) in credited)
    assert sum(x["additive"] for x in d["results"]) == 2


def test_the_gate_is_zero_and_would_count_a_credited_component():
    from tools.econ_gates import (_component_parent_double_count,
                                  _qualified_fixture)
    for q in (_q(_offset(), _npv()), _qualified_fixture()):
        assert _component_parent_double_count(q.as_dict()["results"]) == 0
    # Anti-vacuity: the gate counts the shape it exists to catch.
    planted = [{"quantity": "EXPECTED_COST_OFFSET", "additive": True,
                "headline_eligible": True},
               {"quantity": "NPV_BENEFIT_MINUS_SPEND", "additive": True,
                "headline_eligible": True}]
    assert _component_parent_double_count(planted) == 1


def test_contributions_outside_the_headline_construct_are_never_listed(
        monkeypatch):
    """The construct filter in the reconciliation, under a stubbed ledger.

    Under the real ledger this filter is redundant: a contributing record
    always carries a value, so a construct with any contributing record has
    a subtotal, and whenever there is a sole subtotal every contributing
    record is already in it. A ledger that reported a contributing record
    in a construct whose subtotal it withheld would otherwise have that
    record listed as part of a headline in a different construct."""
    from dataclasses import replace

    q = _q(_npv(), _offset())
    real = QualifiedEconomics.aggregate

    def stub(self, unit="USD", *, headline_only=True):
        agg = real(self, unit, headline_only=headline_only)
        from econ.double_counting import credit_record_from_result
        stray = credit_record_from_result(_offset())
        return replace(agg, contributing=tuple(agg.contributing) + (stray,),
                       subtotals=tuple(agg.subtotals)
                       + ((EC.COST_OFFSET_ONLY, None),))

    monkeypatch.setattr(QualifiedEconomics, "aggregate", stub)
    rec = q.reconciliation()
    assert rec["headline_value"] == -4.85
    assert [c["quantity"] for c in rec["contributions"]] == [
        "NPV_BENEFIT_MINUS_SPEND"]
    assert rec["residual"] == 0.0


@pytest.mark.parametrize("order", ["offset_first", "npv_first"])
def test_input_order_does_not_change_what_is_credited(order):
    rows = (_offset(), _npv()) if order == "offset_first" else (_npv(),
                                                                _offset())
    d = _q(*rows).as_dict()
    assert [x["quantity"] for x in d["results"] if x["additive"]] == [
        "NPV_BENEFIT_MINUS_SPEND"]
