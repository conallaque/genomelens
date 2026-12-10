# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The parametric component identity: net cash + monetized health = the value.

The report published ten costed findings whose two visible components did not
add up to the total printed beside them, and the validator passed the payload.
The check that should have caught it asked ``any(...)`` across the value fields
— it fires only when a monetized finding has NO figure anywhere, so a single
zeroed component among populated siblings was invisible to it.

These tests pin both halves of that: the identity fires on the real defect, and
it stays silent on the three states that legitimately have no such identity —
curated pathways carrying no standardized value, findings that are not
monetized, and findings whose value policy withheld. A false ERROR here blocks
the PDF outright, so the negative cases matter as much as the positive one.
"""
from __future__ import annotations

import pytest

from report.payload import (
    EconomicsReportPayload,
    FindingEconomics,
    PricingPath,
    ReferenceCase,
    ReportMetadata,
)
from report.validate import Severity, errors_in, validate_payload

CHECK = "Parametric components do not sum to the value"

# The real Factor V Leiden row from the September run, which is where this
# defect was published: $2,579 averted against a $500 registered intervention,
# 0.00193 QALYs at a $100,000 threshold, and a parametric NMB of $2,273. The
# components as stored are off by $1 from the total purely because
# value_of_information rounds each of them separately — deliberately kept, so
# these tests prove the tolerance is load-bearing rather than proving equality.
_WTP = 100_000.0
_QALY_GAIN = 0.00193
_QALY_VALUE = 193.0          # 0.00193 x 100,000
_NET_CASH = 2079.0           # 2,579 averted - 500 to act
_CANONICAL = 2273.0          # 2,079 + 193 = 2,272, rounded from full precision


def _payload(*findings: FindingEconomics) -> EconomicsReportPayload:
    return EconomicsReportPayload(
        metadata=ReportMetadata(is_synthetic=True, willingness_to_pay=_WTP),
        reference_case=ReferenceCase(available=True, wtp=_WTP,
                                     incremental_qalys=0.032,
                                     incremental_cost=-4223.0, nmb=7423.0),
        findings=list(findings))


def _parametric(**over) -> FindingEconomics:
    """A consistent parametric finding. Override one field per test."""
    kw = dict(
        finding_id="Factor V Leiden / Prothrombin carrier",
        display_name="Factor V Leiden / Prothrombin carrier",
        economic_pathway_id="carrier:f2:venous_thromboembolism_vte_susce",
        pathway_id_is_legacy=False,
        gene="F2",
        condition_id="Venous Thromboembolism (VTE) Susceptibility",
        pricing_path=PricingPath.VOI_PARAMETRIC,
        economic_value_basis="parametric_expected_nmb",
        expected_qaly_gain=_QALY_GAIN,
        medical_cost_averted=2579.0,
        intervention_cost=500.0,
        net_cash=_NET_CASH,
        monetized_qaly_value=_QALY_VALUE,
        canonical_expected_nmb=_CANONICAL,
        health_economic_value=_CANONICAL,
        is_monetized=True,
    )
    kw.update(over)
    return FindingEconomics(**kw)


def _fired(p: EconomicsReportPayload) -> list[dict]:
    return [f for f in validate_payload(p) if f["check"] == CHECK]


# ── (a) the identity holds ────────────────────────────────────────────────────

def test_consistent_parametric_finding_passes():
    """2,079 + 193 = 2,272 against a published 2,273. Correct arithmetic that
    a strict equality test would reject; the rounding tolerance absorbs it."""
    p = _payload(_parametric())
    assert _fired(p) == []
    assert errors_in(validate_payload(p)) == []


def test_tolerance_is_not_a_licence_to_drift():
    """The tolerance is a rounding budget, not slack. A $5 gap is larger than
    every rounding in the chain combined and must still fail — otherwise the
    justification for ~$2 is unenforced and the number could be anything."""
    p = _payload(_parametric(monetized_qaly_value=_QALY_VALUE - 5.0))
    assert len(_fired(p)) == 1


# ── (b) the defect this check exists for ──────────────────────────────────────

def test_zeroed_monetized_qaly_value_with_a_real_qaly_gain_fails():
    """THE PUBLISHED DEFECT. monetized_qaly_value is never assigned on the
    parametric path, so the finding carries 0.00193 QALYs of real health and
    reports $0 of monetized health beside a value that contains it."""
    f = _parametric(monetized_qaly_value=0.0)
    p = _payload(f)
    fired = _fired(p)
    assert len(fired) == 1

    finding = fired[0]
    assert finding["severity"] == Severity.ERROR
    assert finding in errors_in(validate_payload(p))
    assert finding["field"] == (
        "findings[carrier:f2:venous_thromboembolism_vte_susce]"
        ".monetized_qaly_value")

    # Actionable: names the finding, shows all three numbers and the shortfall.
    detail = finding["detail"]
    assert "Factor V Leiden" in detail
    assert "$2,079" in detail and "$0" in detail and "$2,273" in detail
    assert "$194" in detail                      # the shortfall
    assert "0.00193" in detail and "$193" in detail   # the evidence


def test_the_old_any_check_would_not_have_caught_this():
    """Pinned so the gap cannot be reopened. The neighboring check asks
    whether ANY value field is populated; on this finding four of them are, so
    it passes the payload that publishes the contradiction."""
    p = _payload(_parametric(monetized_qaly_value=0.0))
    assert [f for f in validate_payload(p)
            if f["check"] == "Monetized flag without a value"] == []
    assert len(_fired(p)) == 1


def test_it_fires_when_the_components_exceed_the_published_value_too():
    """An identity, not a floor. Double-counting health breaks the report the
    same way omitting it does, and the message must not read as a shortfall."""
    p = _payload(_parametric(monetized_qaly_value=_QALY_VALUE * 2))
    fired = _fired(p)
    assert len(fired) == 1
    assert "in excess of" in fired[0]["detail"]


def test_a_cost_to_act_that_does_not_reconcile_also_fails():
    """The same identity breaks through net_cash when the cost-to-act shown
    is not the cost the model charged — the $0-to-act failure this file
    already records. The check must not be specific to one component."""
    p = _payload(_parametric(intervention_cost=0.0,
                             net_cash=_NET_CASH + 500.0))
    assert len(_fired(p)) == 1


# ── (c) and (d): states with no such identity ─────────────────────────────────

def test_curated_finding_without_a_standardized_value_does_not_fire():
    """A curated pathway has no parametric decomposition, so it has no
    identity to break. canonical_expected_nmb is None and the finding renders
    'not yet standardized' — measuring that against an arithmetic sum would
    raise an ERROR on every unstandardized finding in the report."""
    p = _payload(FindingEconomics(
        display_name="1 actionable wellness variant(s)",
        economic_pathway_id="curated:wellness:actionable",
        pricing_path=PricingPath.CURATED_TABLE,
        economic_value_basis="not_yet_standardized",
        expected_qaly_gain=0.004,
        medical_cost_averted=1867.0,
        intervention_cost=100.0,
        net_cash=1767.0,
        monetized_qaly_value=0.0,
        canonical_expected_nmb=None,
        legacy_curated_value=1767.0,
        legacy_curated_value_basis="curated_prevalence_weighted_mixture",
        health_economic_value=1767.0,
        is_monetized=True))
    assert _fired(p) == []


def test_not_monetized_finding_does_not_fire():
    """No figure was published, so there is nothing for components to sum to."""
    p = _payload(FindingEconomics(
        display_name="Reproductive genetics",
        economic_pathway_id="carrier:hfe:partner_testing",
        pricing_path=PricingPath.VOI_PARAMETRIC,
        economic_value_basis="not_monetized",
        canonical_expected_nmb=None,
        is_monetized=False,
        is_hypothetical_or_awareness=True,
        reason_not_monetized="no proven intervention"))
    assert _fired(p) == []


def test_value_withheld_by_policy_does_not_fire():
    """The model REFUSED to price this. A finding withheld by policy that is
    somehow still carrying figures is the withheld-findings check's business,
    and it reports it as such; this check must not pile a second, differently
    worded ERROR on top of the same record."""
    p = _payload(FindingEconomics(
        display_name="HFE C282Y — partner testing",
        economic_pathway_id="carrier:hfe:partner_testing",
        pricing_path=PricingPath.VOI_PARAMETRIC,
        economic_value_basis="not_monetized",
        canonical_expected_nmb=None,
        net_cash=2079.0,
        monetized_qaly_value=0.0,
        is_monetized=False,
        value_withheld_by_policy=True,
        reason_not_monetized="reproductive outcomes are not monetized"))
    assert _fired(p) == []


def test_a_voi_finding_that_never_reached_pricing_does_not_fire():
    """The VOI layer's own unvalued findings share the parametric pricing path
    but carry economic_value_basis 'not_monetized'. Guarding on the path alone
    would raise an ERROR on each of the eleven of them in the real run."""
    p = _payload(FindingEconomics(
        display_name="predicted-pathogenic variants (rollup)",
        pricing_path=PricingPath.VOI_PARAMETRIC,
        economic_value_basis="not_monetized",
        canonical_expected_nmb=None,
        is_monetized=False,
        is_wgs_only=True,
        wgs_only_variants=180,
        reason_not_monetized="no cost-of-illness anchor registered"))
    assert _fired(p) == []


def test_a_record_with_no_decomposition_at_all_does_not_fire():
    """A canonical figure with none of the inputs that produce one has nothing
    to add up. That is a record this check cannot see into, not a broken
    identity, and an ERROR on it would block the PDF over an absence."""
    p = _payload(FindingEconomics(
        display_name="PTPN22 R620W carrier",
        economic_pathway_id="pgx:ptpn22:screening:autoimmune",
        pathway_id_is_legacy=False,
        pricing_path=PricingPath.VOI_PARAMETRIC,
        economic_value_basis="parametric_expected_nmb",
        canonical_expected_nmb=2509.0,
        legacy_curated_value=5800.0,
        legacy_curated_value_basis="curated_prevalence_weighted_mixture"))
    assert _fired(p) == []


def test_the_escape_hatch_cannot_be_opened_by_dropping_the_components():
    """The guard above reads the INPUTS, not the components. Losing both
    net_cash and monetized_qaly_value — a strictly worse version of the defect
    this check exists for — must still fail, because the averted cost and the
    QALY gain are read off the same parametric row and are still there."""
    p = _payload(_parametric(net_cash=0.0, monetized_qaly_value=0.0))
    assert len(_fired(p)) == 1


# ── the check is registered, not merely defined ───────────────────────────────

def test_the_check_blocks_the_pdf():
    """An ERROR that does not reach validate_payload protects nothing. This
    asserts the wiring as well as the predicate the pipeline branches on."""
    from report.validate import pdf_is_blocked
    assert pdf_is_blocked(validate_payload(
        _payload(_parametric(monetized_qaly_value=0.0))))
    assert not pdf_is_blocked(validate_payload(_payload(_parametric())))


@pytest.mark.parametrize("wtp,expected", [(100_000.0, 2.0), (500_000.0, 4.0)])
def test_tolerance_tracks_the_threshold(wtp, expected):
    """The five-decimal QALY rounding is worth more at a higher threshold, so
    the budget scales with it rather than sitting at a constant that was only
    ever correct for $100,000."""
    from report.validate import _component_tolerance
    assert _component_tolerance(wtp) == pytest.approx(max(3.0, expected))
