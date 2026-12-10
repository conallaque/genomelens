# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The validator recomputes the headline from the canonical rows itself.

`_check_headline_reconciles` compared the published headline with the
published sum of the published contributions: three outputs of one
aggregation call. It caught tampering and nothing structural. A producer that
credited a row from another arm listed that row as a contribution, added it
into the headline and reported a residual of zero; every counter was computed
by the code that made the mistake.

`_check_headline_recomputed` reads `qualified_economics.results` and applies
its own explicit predicates: evidence-qualified, individual-health arm,
individual beneficiary, headline-admissible quantity, not a component, not
refused, a creditable (PRIMARY, admissibly sourced) identity. The fixture
below carries one row that each predicate alone must exclude, so a producer
that stops applying any one of them publishes a headline this check rejects.
Synthetic fixtures only.
"""
from __future__ import annotations

import copy
import inspect

import pytest

from econ.double_counting import (AggregationRole, EconomicConstruct as EC,
                                  EconomicIdentity, IdentitySource)
from econ.economic_result import (DimensionStatus, EconomicResultGateway as G,
                                  Unestablished)
from econ.qualified_surface import QualifiedEconomics, Surface
from report.payload import EconomicsReportPayload
from report.validate import (_check_headline_reconciles,
                             _check_headline_recomputed, errors_in,
                             validate_payload)
from econ.qualification.perspective import Perspective

NMB = EC.NET_MONETARY_BENEFIT_QALY_BASED


def _ident(pid, construct=NMB, role=AggregationRole.PRIMARY, *, iv=None,
           oc=None, perspective=Perspective.HEALTHCARE_SECTOR):
    return EconomicIdentity(
        economic_pathway_id=pid, intervention_id=iv or f"i::{pid}",
        clinical_outcome_id=oc or f"o::{pid}", economic_construct=construct,
        aggregation_role=role, perspective=perspective)


def _dims(quantity, tier="published", *, refused=False):
    if refused:
        return [DimensionStatus(d, False, "missing", "refused on evidence",
                                unestablished_reason=(
                                    Unestablished.POLICY_REFUSAL))
                for d in G.required_dimensions(quantity)]
    return [DimensionStatus(d, True, tier, "fixture")
            for d in G.required_dimensions(quantity)]


def _r(pid, value, *, quantity="NMB", tier="published", refused=False,
       arm="individual_health", beneficiary="individual", ident="default",
       source=IdentitySource.AUTHORITATIVE_REGISTRY, component_id=""):
    identity = _ident(pid) if ident == "default" else ident
    return G.build(quantity, value, "USD",
                   dimensions=_dims(quantity, tier, refused=refused),
                   benefit_id=pid, arm=arm, beneficiary=beneficiary,
                   economic_identity=identity,
                   identity_source=(source if identity is not None
                                    else IdentitySource
                                    .PROVISIONAL_LABEL_BASED),
                   component_id=component_id)


def _refusal_identity(pid):
    from econ.qualified_surface import _refusal_identity as ri
    return ri(pid, NMB)[0]


#: One row per predicate, each excluded by that predicate ALONE: the arm row
#: accrues to the individual, the beneficiary row is on the individual arm,
#: and so on. Only A (500) and B (300) belong in the headline.
BAD = {
    "arm": lambda: _r("benefit:v:arm", 7000.0, arm="replacement_testing"),
    "beneficiary": lambda: _r("benefit:v:payer", 9000.0, beneficiary="payer"),
    "qualification": lambda: _r("benefit:v:assumption", 9999.0,
                                tier="assumption"),
    "refused_status": lambda: _r("benefit:v:refused", 4000.0, refused=True),
    "refused_identity": lambda: _r(
        "benefit:v:refusal", 6000.0,
        ident=_refusal_identity("benefit:v:refusal"),
        source=IdentitySource.AUTHORITATIVE_MODEL_SPEC),
    "component_quantity": lambda: _r(
        "benefit:v:a", 450.0, quantity="EXPECTED_COST_OFFSET",
        ident=_ident("benefit:v:a", EC.COST_OFFSET_ONLY)),
    "component_role": lambda: _r(
        "benefit:v:a", 250.0,
        ident=_ident("benefit:v:a", role=AggregationRole.COMPONENT),
        component_id="benefit:v:a#part"),
    "information_value": lambda: _r(
        "benefit:v:voi", 12000.0, quantity="VOI",
        ident=_ident("benefit:v:voi", EC.VALUE_OF_INFORMATION_EX_POST)),
    "perspective": lambda: _r(
        "benefit:v:societal", 8000.0,
        ident=_ident("benefit:v:societal", perspective=Perspective.SOCIETAL)),
    "unvalued": lambda: _r("benefit:v:none", None),
    "no_identity": lambda: _r("provisional:gene:x", 777.0, ident=None),
}


def _fixture() -> QualifiedEconomics:
    return QualifiedEconomics(
        (_r("benefit:v:a", 500.0), _r("benefit:v:b", 300.0),
         *(make() for make in BAD.values())), (Surface.PGX_FINDINGS,), ())


def _payload(q) -> EconomicsReportPayload:
    p = EconomicsReportPayload()
    p.qualified_economics = q.as_dict()
    return p


def _new(p):
    return [f.detail for f in _check_headline_recomputed(p)]


def _row(p, pid, quantity="NMB"):
    return next(r for r in p.qualified_economics["results"]
                if r["benefit_id"] == pid and r["quantity"] == quantity)


def _credit_consistently(p, row):
    """Tamper the way a defective producer would: list the row as a
    contribution, add it into the headline and the stated total, keep the
    residual at zero and every counter at zero, and flag it additive."""
    qe = p.qualified_economics
    rec = qe["reconciliation"]
    ident = row.get("identity") or {}
    rec["contributions"].append({
        "benefit_id": row["benefit_id"],
        "pathway_id": ident.get("pathway_id", ""),
        "intervention_id": ident.get("intervention_id", ""),
        "clinical_outcome_id": ident.get("clinical_outcome_id", ""),
        "aggregation_role": ident.get("aggregation_role", ""),
        "component_id": row.get("component_id", ""),
        "quantity": row["quantity"],
        "construct": ident.get("construct", ""),
        "value": row["value"], "qualification": "evidence_qualified",
        "bookable": True, "headline_eligible": True, "additive": True,
        "arm": "individual_health", "beneficiary": "individual",
        "comparator_established": True})
    total = round(rec["headline_value"] + float(row["value"] or 0.0), 2)
    rec["headline_value"] = rec["sum_of_contributions"] = total
    qe["headline"]["evidence_qualified_total"] = total
    row["additive"] = True


# ── the canaries: each producer bypass mutant must fail one of these ───────

def test_the_new_check_passes_the_producer_built_fixture():
    p = _payload(_fixture())
    assert p.qualified_economics["reconciliation"]["headline_value"] == 800.0
    assert _new(p) == []


def test_the_old_check_passes_the_producer_built_fixture():
    assert _check_headline_reconciles(_payload(_fixture())) == []


def test_no_validator_error_on_the_producer_built_fixture():
    assert errors_in(validate_payload(_payload(_fixture()))) == []


# ── what was wrong, measured ────────────────────────────────────────────────

def test_the_old_check_was_blind_to_a_consistent_bypass():
    p = _payload(_fixture())
    _credit_consistently(p, _row(p, "benefit:v:arm"))
    assert p.qualified_economics["reconciliation"]["headline_value"] == 7800.0
    assert _check_headline_reconciles(p) == [], "the old check passes it"
    new = _new(p)
    assert any("recomputed" in d and "800.0" in d for d in new), new
    assert any("arm:" in d and "credited" in d for d in new), new


@pytest.mark.parametrize("kind,predicate", [
    ("arm", "arm:"), ("beneficiary", "beneficiary:"),
    ("qualification", "qualification:"), ("refused_status", "refused:"),
    ("refused_identity", "non-aggregatable identity"),
    ("component_quantity", "construct:"), ("component_role", "component:"),
    ("information_value", "construct:"), ("no_identity", "identity: none"),
    ("perspective", "perspective:"),
])
def test_each_bad_row_credited_consistently_is_named_by_its_predicate(
        kind, predicate):
    p = _payload(_fixture())
    row = next(r for r in p.qualified_economics["results"]
               if r["benefit_id"] == BAD[kind]().benefit_id
               and r["quantity"] == BAD[kind]().quantity
               and r.get("component_id") == BAD[kind]().component_id)
    _credit_consistently(p, row)
    assert _check_headline_reconciles(p) == [], "the old check passes it"
    new = _new(p)
    assert any(predicate in d and "credited" in d for d in new), new
    assert any("recomputed" in d for d in new), new


def test_a_qualifying_row_left_out_is_reported_as_an_understatement():
    p = _payload(_fixture())
    rec = p.qualified_economics["reconciliation"]
    rec["contributions"] = [c for c in rec["contributions"]
                            if c["pathway_id"] != "benefit:v:b"]
    rec["headline_value"] = rec["sum_of_contributions"] = 500.0
    p.qualified_economics["headline"]["evidence_qualified_total"] = 500.0
    _row(p, "benefit:v:b")["additive"] = False
    assert _check_headline_reconciles(p) == []
    new = _new(p)
    assert any("recomputed" in d and "800.0" in d for d in new), new
    assert any("not among the headline contributions" in d for d in new), new


def test_an_additive_flag_on_an_uncredited_row_is_reported():
    p = _payload(_fixture())
    _row(p, "benefit:v:a", "EXPECTED_COST_OFFSET")["additive"] = True
    assert any("`additive`" in d for d in _new(p))


def test_two_rows_claiming_one_credit_are_reported():
    p = _payload(_fixture())
    twin = copy.deepcopy(_row(p, "benefit:v:a"))
    twin["benefit_id"] = twin["identity"]["pathway_id"] = "benefit:v:a2"
    p.qualified_economics["results"].append(twin)
    assert any("both claim" in d for d in _new(p))


def test_a_contribution_matching_no_row_is_reported():
    p = _payload(_fixture())
    p.qualified_economics["reconciliation"]["contributions"][0][
        "intervention_id"] = "i::elsewhere"
    assert any("matches 0 result rows" in d for d in _new(p))


def test_a_misstated_headline_construct_is_reported():
    p = _payload(_fixture())
    p.qualified_economics["reconciliation"]["headline_construct"] = (
        EC.NET_CASH_FLOW_NO_HEALTH_TERM.value)
    assert any("headline construct" in d for d in _new(p))


# ── honest payloads pass ────────────────────────────────────────────────────

def test_several_qualifying_constructs_expect_no_headline():
    q = QualifiedEconomics((
        _r("benefit:v:a", 1000.0),
        _r("benefit:v:n", 50.0, quantity="NPV_BENEFIT_MINUS_SPEND",
           ident=_ident("benefit:v:n", EC.NET_CASH_FLOW_NO_HEALTH_TERM))),
        (Surface.PGX_FINDINGS,), ())
    p = _payload(q)
    assert p.qualified_economics["reconciliation"]["headline_value"] is None
    assert _new(p) == []
    p.qualified_economics["reconciliation"]["headline_value"] = 1050.0
    assert any("recomputed" in d for d in _new(p))


def test_a_qualified_zero_is_credited_and_passes():
    q = QualifiedEconomics((_r("benefit:v:zero", 0.0),),
                           (Surface.PGX_FINDINGS,), ())
    p = _payload(q)
    rec = p.qualified_economics["reconciliation"]
    assert rec["headline_value"] == 0.0 and len(rec["contributions"]) == 1
    assert _new(p) == []


def test_the_reference_scenario_and_the_existing_fixtures_pass():
    from tests.unit.test_headline_reconciliation import _q, _result
    from tools.econ_gates import _qualified_fixture
    from tools.econ_reference_scenario import build
    b = build()
    assert _new(b["payload"]) == []
    assert errors_in(validate_payload(b["payload"])) == []
    for q in (_qualified_fixture(),
              _q(_result("benefit:t:a", 500.0), _result("benefit:t:b", 300.0),
                 _result("benefit:t:c", 9999.0, tier="assumption"))):
        assert _new(_payload(q)) == []


def test_the_reconstructed_stray_contribution_is_rejected(monkeypatch):
    """M2 through the validator: a contribution outside the headline's
    construct, under a stubbed ledger that reports one. With the
    reconciliation's construct filter in place nothing is listed and the
    check passes; without it the stray is listed and rejected."""
    from dataclasses import replace

    from econ.double_counting import credit_record_from_result
    offset = _r("benefit:v:p", 204.0, quantity="EXPECTED_COST_OFFSET",
                ident=_ident("benefit:v:p", EC.COST_OFFSET_ONLY))
    npv = _r("benefit:v:p", -4.85, quantity="NPV_BENEFIT_MINUS_SPEND",
             ident=_ident("benefit:v:p", EC.NET_CASH_FLOW_NO_HEALTH_TERM))
    real = QualifiedEconomics.aggregate

    def stub(self, unit="USD", *, headline_only=True):
        agg = real(self, unit, headline_only=headline_only)
        return replace(
            agg, contributing=tuple(agg.contributing)
            + (credit_record_from_result(offset),),
            subtotals=tuple(agg.subtotals) + ((EC.COST_OFFSET_ONLY, None),))

    monkeypatch.setattr(QualifiedEconomics, "aggregate", stub)
    p = _payload(QualifiedEconomics((npv, offset), (Surface.PGX_FINDINGS,),
                                    ()))
    assert _new(p) == []


# ── the arm and beneficiary wrappers, on the bucket path (kills M3) ─────────

@pytest.mark.parametrize("arm,beneficiary", [
    ("reproductive", "individual"), ("individual_health", "payer")])
def test_a_bucket_holds_only_the_individual_on_the_individual_arm(
        arm, beneficiary):
    """`bucket()` passes headline_only=False, which switches
    `headline_eligible` off, so the summation path's own arm and
    beneficiary checks are the only ones there. Each probe fails exactly one
    of them: an assumption-tier value on another arm that names the
    individual, and one on the individual arm that accrues to a payer."""
    q = QualifiedEconomics((_r("benefit:v:x", 9000.0, tier="assumption",
                               arm=arm, beneficiary=beneficiary),),
                           (Surface.PGX_FINDINGS,), ())
    b = q.bucket()
    assert b["assumption_driven_total"] is None, (arm, beneficiary)
    assert [x["benefit_id"] for x in b["separate_arm_excluded"]] == [
        "benefit:v:x"]


# ── the validator is independent of the producer, and pinned to it ─────────

def test_the_recomputation_imports_no_producer_predicate():
    import report.validate as v
    for fn in (v._check_headline_recomputed, v._headline_row_failures,
               v._is_refusal_id):
        src = inspect.getsource(fn)
        assert "import" not in src, fn.__name__
    for name in ("is_headline_admissible", "economic_state",
                 "on_personal_medical_arm", "accrues_to_the_individual",
                 "HEADLINE_ADMISSIBLE", "admissible_for_aggregation"):
        assert not hasattr(v, name), name


def test_each_restated_literal_matches_its_producer_rule():
    import report.validate as v
    from econ.double_counting import RefusalGround, refusal_sentinel
    from econ.economic_result import (INDIVIDUAL_BENEFICIARIES,
                                      PERSONAL_MEDICAL_ARMS)
    from econ.quantity_contract import HEADLINE_ADMISSIBLE
    assert v._HEADLINE_QUANTITIES == HEADLINE_ADMISSIBLE
    assert v._PERSONAL_ARMS == frozenset(PERSONAL_MEDICAL_ARMS)
    assert v._INDIVIDUAL == frozenset(INDIVIDUAL_BENEFICIARIES)
    assert v._ADMISSIBLE_IDENTITY_SOURCES == frozenset(
        s.value for s in IdentitySource if s.admissible_for_aggregation)
    assert v._CREDITABLE_ROLE == AggregationRole.PRIMARY.value
    from econ.qualified_surface import TOTAL_PERSPECTIVES
    stated_by_the_producer = frozenset({None, ""}) | {x.value for x in TOTAL_PERSPECTIVES}
    assert stated_by_the_producer == v._TOTAL_PERSPECTIVES
    assert [r for r in AggregationRole if r.enters_subtotal] == [
        AggregationRole.PRIMARY, AggregationRole.COMPONENT]
    for g in RefusalGround:
        assert v._is_refusal_id(refusal_sentinel(g, "p"))
    assert not v._is_refusal_id("i::benefit:v:a")
