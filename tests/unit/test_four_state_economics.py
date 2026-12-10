# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§12–§14, §44: four independent states, one derived economic vocabulary.

VISIBLE, BOOKABLE, HEADLINE_ELIGIBLE and ADDITIVE are separate. Every
serialized canonical result carries `additive` (credited in the
reconciliation) and `economic_state` (derived from qualification, the kind
of gap, arm and value -- never declared by a producer). Visibility is
measured by tools/econ_parity.py, not asserted here. Synthetic inputs only.
"""
from __future__ import annotations

import pytest

from econ.parameters import params as ep
from econ.double_counting import (AggregationRole, EconomicConstruct,
                                  EconomicIdentity, IdentitySource)
from econ.economic_result import DimensionStatus, EconomicResultGateway as G
from econ.qualified_surface import (ECONOMIC_STATES, QualifiedEconomics,
                                    Surface, economic_state)
from econ.qualification.perspective import Perspective


@pytest.fixture(scope="module")
def scenario():
    from tools.econ_reference_scenario import build
    b = build()
    return {r["benefit_id"] + "|" + r["quantity"]: r
            for r in b["qualified"].as_dict()["results"]}, b


def _state(rows, bid, q="EXPECTED_COST_OFFSET"):
    return rows[f"{bid}|{q}"]["economic_state"]


def test_each_category_derives_its_state(scenario):
    rows, _ = scenario
    assert _state(rows, "benefit:hla:HLA-B*58:01:allopurinol") == \
        "ACTIONABLE_BUT_UNVALUED"
    assert _state(rows, "provisional:gene:monogenic:ccr5") == "REFUSED"
    assert _state(rows, "benefit:pgx:clopidogrel") == "UNRESOLVED"
    assert _state(rows, "benefit:pooled:net_monetary_benefit", "NMB") == \
        "UNRESOLVED"
    assert _state(rows, "benefit:meta:value_of_information", "VOI") == \
        "INFORMATION_ONLY"
    assert _state(rows, "benefit:replace:testing", "ΔCost") == \
        "DIFFERENT_BENEFICIARY"
    repro = [r for k, r in rows.items() if k.startswith("benefit:reproductive:")]
    assert repro and all(r["economic_state"] == "DIFFERENT_BENEFICIARY"
                         for r in repro)
    assert all(r["economic_state"] in ECONOMIC_STATES for r in rows.values())


def test_the_reproductive_id_names_the_genes_it_prices(scenario):
    """It was hardcoded to CFTR for every carrier."""
    rows, b = scenario
    genes = {f["gene"].lower() for f in b["reproductive_econ"]["findings"]}
    (bid,) = {r["benefit_id"] for k, r in rows.items()
              if k.startswith("benefit:reproductive:")}
    assert all(g in bid for g in genes) and "cftr" not in bid


def test_additive_is_exactly_what_the_ledger_credits(scenario):
    """Before the decision models were connected (2026-09-27) nothing in the
    scenario was additive, because nothing reached the ledger. Now the
    additive rows are exactly the reconciliation's contributions, each an
    evidence-qualified decision-model row on the individual arm; no pooled or
    legacy row is additive."""
    rows, b = scenario
    rec = b["qualified"].reconciliation()
    add = {r["benefit_id"] for r in rows.values() if r["additive"]}
    assert add == {c["benefit_id"] for c in rec["contributions"]}
    # and the credited set is the one the modeled total's own rows imply --
    # selected, on the person's arm, every input sourced -- not the adapter's
    from econ.modeled_total import EVIDENCE_SUPPORTED
    mt = b["voi_result"]["modeled_total"]
    want = {f"benefit:modeled:{d['decision']}" for d in mt["decisions"]
            if d["status"] in EVIDENCE_SUPPORTED and d.get("nmb") is not None
            and not d.get("today_missing")}
    assert want and add == want
    for r in rows.values():
        if r["additive"]:
            assert r["benefit_id"].startswith("benefit:modeled:")
            assert r["qualification"] == "evidence_qualified"
            assert r["arm"] == "individual_health"
            assert r["identity"]["aggregation_role"] == "PRIMARY"


def test_the_schema_fields_are_present_and_honest(scenario):
    rows, _ = scenario
    for r in rows.values():
        assert r["quantity_id"].endswith("|" + r["quantity"])
        assert r["currency"] == ("USD" if r["unit"] == "USD" else None)
        if r["benefit_id"].startswith("benefit:modeled:"):
            # the decision models state their frame (2026-09-27); a measured
            # null names no horizon, and says so
            assert r["price_year"] == ep.price_year()   # 2026 (D-038); was 2019
            assert r["time_horizon"] or r["unstated_fields_reason"]
            continue
        for k in ("price_year", "perspective", "time_horizon"):
            assert r[k] is None
        assert r["unstated_fields_reason"]


# ── beneficiary gates, with QUALIFIED values on other arms ───────────────

def _ident(bid, role=AggregationRole.PRIMARY):
    return EconomicIdentity(
        economic_pathway_id=bid, intervention_id=f"i::{bid}",
        clinical_outcome_id=f"o::{bid}",
        economic_construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        aggregation_role=role, perspective=Perspective.HEALTHCARE_SECTOR)


def _qualified(bid, value, *, arm="individual_health",
               beneficiary="individual", quantity="NMB"):
    dims = [DimensionStatus(d, True, "published", "fixture")
            for d in G.required_dimensions(quantity)]
    return G.build(quantity, value, "USD", dimensions=dims, benefit_id=bid,
                   arm=arm, beneficiary=beneficiary,
                   economic_identity=_ident(bid),
                   identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)


def test_qualified_value_on_another_arm_is_never_credited():
    q = QualifiedEconomics((
        _qualified("benefit:t:self", 400.0),
        _qualified("benefit:t:child", 9000.0, arm="reproductive",
                   beneficiary="prospective_child"),
        _qualified("benefit:t:payer", 7000.0, arm="replacement_testing",
                   beneficiary="payer"),
        _qualified("benefit:t:kin", 5000.0, arm="family_cascade",
                   beneficiary="relatives")), (Surface.PGX_FINDINGS,), ())
    rec = q.reconciliation()
    assert rec["headline_value"] == 400.0
    assert {c["benefit_id"] for c in rec["contributions"]} == {"benefit:t:self"}
    assert rec["n_cross_beneficiary"] == 0
    states = {r["benefit_id"]: r["economic_state"]
              for r in q.as_dict()["results"]}
    assert states["benefit:t:self"] == "QUALIFIED"
    assert {states[k] for k in ("benefit:t:child", "benefit:t:payer",
                                "benefit:t:kin")} == {"DIFFERENT_BENEFICIARY"}


def test_information_value_is_never_booked_as_action_value():
    """A qualified VOI figure on the individual arm still cannot enter the
    headline: VOI is not a headline-admissible quantity."""
    q = QualifiedEconomics((
        _qualified("benefit:t:voi", 12000.0, quantity="VOI"),),
        (Surface.VALUE_OF_INFORMATION,), ())
    rec = q.reconciliation()
    assert rec["headline_value"] is None and rec["contributions"] == []
    assert q.as_dict()["results"][0]["economic_state"] == "INFORMATION_ONLY"


def test_a_qualified_zero_is_a_true_zero_not_unvalued():
    q = QualifiedEconomics((_qualified("benefit:t:zero", 0.0),),
                           (Surface.PGX_FINDINGS,), ())
    (r,) = q.as_dict()["results"]
    assert r["economic_state"] == "TRUE_ZERO" and r["value"] == 0.0


def test_additive_is_exactly_the_credited_set():
    q = QualifiedEconomics((_qualified("benefit:t:a", 100.0),
                            _qualified("benefit:t:b", 50.0)),
                           (Surface.PGX_FINDINGS,), ())
    d = q.as_dict()
    credited = {c["pathway_id"] for c in d["reconciliation"]["contributions"]}
    for r in d["results"]:
        assert r["additive"] is (r["benefit_id"] in credited)
    assert all(r["additive"] for r in d["results"])
