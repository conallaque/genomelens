# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The authoritative headline reconciles to its contributions, everywhere.

The main report and the PDF led with the pooled reference-case NMB, a figure
the canonical set classifies as unresolved, and printed the personal sheet's
cross-category total beside it. The headline is now the qualified aggregate,
published once as `reconciliation.headline_value` with every credited
contribution, read (never recomputed) by the renderers, and checked by the
validator. The fixture below is qualified on purpose: with nothing
headline-eligible the residual is zero by construction and proves nothing.
"""
from __future__ import annotations

import re

import pytest

from econ.double_counting import (AggregationRole, EconomicConstruct,
                                  EconomicIdentity, IdentitySource)
from econ.economic_result import (DimensionStatus, EconomicResultGateway as G,
                                  Unestablished)
from econ.qualified_surface import QualifiedEconomics, Surface
from report.payload import EconomicsReportPayload, ReferenceCase
from report.renderers import (build_qualified_economics_html,
                              render_canonical_economic_summary)
from report.validate import errors_in, validate_payload
from econ.qualification.perspective import Perspective


def _ident(bid):
    return EconomicIdentity(
        economic_pathway_id=bid, intervention_id=f"i::{bid}",
        clinical_outcome_id=f"o::{bid}",
        economic_construct=EconomicConstruct.NET_MONETARY_BENEFIT_QALY_BASED,
        aggregation_role=AggregationRole.PRIMARY, perspective=Perspective.HEALTHCARE_SECTOR)


def _result(bid, value, tier="published"):
    dims = [DimensionStatus(d, True, tier, "fixture")
            for d in G.required_dimensions("NMB")]
    return G.build("NMB", value, "USD", dimensions=dims, benefit_id=bid,
                   arm="individual_health", beneficiary="individual",
                   economic_identity=_ident(bid),
                   identity_source=IdentitySource.AUTHORITATIVE_REGISTRY)


def _pooled_unresolved(value):
    dims = [DimensionStatus(d, False, "missing", "no comparator",
                            unestablished_reason=Unestablished.NOT_MODELLED)
            for d in G.required_dimensions("NMB")]
    return G.build("NMB", value, "USD", dimensions=dims,
                   benefit_id="benefit:pooled:net_monetary_benefit",
                   arm="individual_health", beneficiary="individual",
                   reasons=("inherits the unresolved comparator",))


def _q(*results):
    return QualifiedEconomics(tuple(results), (Surface.PGX_FINDINGS,), ())


@pytest.fixture()
def qualified():
    return _q(_result("benefit:t:a", 500.0), _result("benefit:t:b", 300.0),
              _result("benefit:t:c", 9999.0, tier="assumption"),
              _pooled_unresolved(32745.0))


def _payload(q, nmb=32745.0):
    p = EconomicsReportPayload()
    p.reference_case = ReferenceCase(available=True, nmb=nmb,
                                     incremental_qalys=0.2243,
                                     incremental_cost=-10317.0, wtp=100000.0,
                                     horizon_years=10.0, discount_rate=0.03)
    p.qualified_economics = q.as_dict()
    return p


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_reconciliation_is_the_sum_of_the_credited_contributions(qualified):
    rec = qualified.reconciliation()
    assert rec["headline_value"] == 800.0
    assert {c["benefit_id"] for c in rec["contributions"]} == {
        "benefit:t:a", "benefit:t:b"}
    assert rec["sum_of_contributions"] == 800.0 and rec["residual"] == 0.0
    for k in ("n_without_benefit_id", "n_without_reconciled_pathway",
              "n_without_comparator", "n_cross_beneficiary"):
        assert rec[k] == 0, k


def test_an_absent_headline_has_nothing_to_reconcile():
    rec = _q(_pooled_unresolved(32745.0)).reconciliation()
    assert rec["headline_value"] is None
    assert rec["contributions"] == [] and rec["residual"] == 0.0


def test_the_main_report_leads_with_the_reconciled_headline(qualified):
    t = _text(render_canonical_economic_summary(_payload(qualified)))
    a = t.index("A. Qualified personal medical value")
    assert t[a:a + 60].split("value", 1)[1].strip().startswith("$800")
    assert t.index("$800") < t.index("Reference-case NMB (pooled)")
    assert "UNRESOLVED" in t and "not a headline" in t


def test_without_a_qualified_headline_it_says_so_not_zero():
    t = _text(render_canonical_economic_summary(
        _payload(_q(_pooled_unresolved(32745.0)))))
    a = t.index("A. Qualified personal medical value")
    assert "NOT AVAILABLE" in t[a:a + 80]
    assert "$32,745" in t, "the pooled figure stays visible"


def test_the_headline_is_read_not_recomputed(qualified):
    """Tamper with the published headline: the renderer prints it as given
    and the validator flags the contradiction."""
    p = _payload(qualified)
    p.qualified_economics["reconciliation"]["headline_value"] = 1234.0
    assert "$1,234" in _text(render_canonical_economic_summary(p))
    checks = [e["check"] for e in errors_in(validate_payload(p))]
    assert "Headline reconciliation" in checks


def test_the_validator_passes_a_clean_headline_and_honest_uncertainty(
        qualified):
    for q in (qualified, _q(_pooled_unresolved(32745.0))):
        checks = [e["check"] for e in errors_in(validate_payload(_payload(q)))]
        assert "Headline reconciliation" not in checks


@pytest.mark.parametrize("key", ["n_without_benefit_id",
                                 "n_without_reconciled_pathway",
                                 "n_without_comparator",
                                 "n_cross_beneficiary"])
def test_each_contradiction_blocks(qualified, key):
    p = _payload(qualified)
    p.qualified_economics["reconciliation"][key] = 1
    fields = [e["field"] for e in errors_in(validate_payload(p))
              if e["check"] == "Headline reconciliation"]
    assert fields == [f"qualified_economics.reconciliation.{key}"], fields


def test_a_residual_blocks(qualified):
    p = _payload(qualified)
    p.qualified_economics["reconciliation"]["residual"] = 5.0
    assert any(e["check"] == "Headline reconciliation"
               for e in errors_in(validate_payload(p)))


def test_three_surfaces_state_one_headline(qualified):
    """Main-report block, main-report ledger and payload: one number."""
    block = _text(render_canonical_economic_summary(_payload(qualified)))
    ledger = _text(build_qualified_economics_html(qualified))
    payload = _payload(qualified).qualified_economics
    assert payload["reconciliation"]["headline_value"] == 800.0
    assert payload["headline"]["evidence_qualified_total"] == 800.0
    assert "$800" in block and "$800" in ledger


def test_the_econ_sheet_states_the_same_headline(qualified):
    """One renderer for the headline in both artifacts. The main report said
    "not totaled" while the sheet printed the total."""
    from econ.health_economics import analyze_personal_economics
    from report.pages.economics.personal_sheet import render_economic_analysis_html
    p = _payload(qualified)
    sheet = _text(render_economic_analysis_html(analyze_personal_economics(),
                                                payload=p))
    block = _text(render_canonical_economic_summary(p))
    for t in (sheet, block):
        a = t.index("A. Qualified personal medical value")
        assert t[a:a + 60].split("value", 1)[1].strip().startswith("$800")
