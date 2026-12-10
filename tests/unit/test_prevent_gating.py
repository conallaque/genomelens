# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Risk validity and economic validity are separate questions.

`wellness/bloodwork.py` holds 40 AHA PREVENT 2023 coefficients that no
provenance mechanism in this repository can see. They were transcribed from a
third-party package encoding rather than from the paper they cite, so they
cannot be checked against their own citation -- and the test that claims to
validate them was written against that same non-primary source, which makes
it circular.

Two measured behaviors reached the dollars. Age is protective on 5.2% of a
15,360-profile clinically plausible covariate grid. Being on a statin RAISES
the estimate above roughly 163 mg/dL non-HDL-C, and the economic layer then
booked a LARGER statin benefit for the treated patient.

Neither is necessarily a transcription error: PREVENT genuinely carries
negative age interactions, and an observationally-estimated statin term
genuinely marks a treated high-baseline person rather than a treatment
effect. The defect is that this repository cannot tell the two apart, and
booked money either way.

See docs/evidence/PREVENT-AUDIT.md.
"""
from __future__ import annotations

import pytest

from econ import health_economics as he
from report.pages.economics import personal_sheet as ps

_BW = {"clinical": {"advanced": {
    "indices": [{"id": "prevent_ascvd", "value": 9.2}],
    "biological_age": {"accel": 2.0, "inputs": {"glucose": 108}}},
    "flags": []}}


def _econ(**kw):
    return he.analyze_personal_economics(bloodwork_result=_BW, **kw)


# ── the risk survives; the money does not ────────────────────────────────

def test_the_risk_percentage_is_still_reported() -> None:
    """Option B, not A. The estimate is the most clinically useful thing on
    the bloodwork page and it is unaffected."""
    cv = next(i for i in _econ()["not_monetized"]
              if i["category"] == "Cardiovascular")
    assert "9.2%" in cv["finding"]
    assert cv["decision"], "and it still carries a decision"


def test_prevent_books_no_dollars_or_qalys() -> None:
    items = _econ()["items"]
    assert not any(i["category"] == "Cardiovascular" for i in items)


def test_the_refusal_is_policy_not_a_missing_input() -> None:
    """`withheld_by_policy` distinguishes 'we decline to price this' from
    'an input was absent'. Only the first is a statement about evidence."""
    cv = next(i for i in _econ()["not_monetized"]
              if i["category"] == "Cardiovascular")
    assert cv["withheld_by_policy"] is True
    assert cv["evidence_state"] == "RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"


def test_the_reason_names_the_verification_that_would_lift_the_gate() -> None:
    """The reason must track what is ACTUALLY blocking, not what used to.

    This assertion previously required the phrase "third-party package",
    because the coefficients were unverifiable. They have since been
    verified against the primary source, so a reason still saying that
    would be telling a reader to go do work that is already done — and
    would imply that doing it lifts the gate, which it does not.
    """
    cv = next(i for i in _econ()["not_monetized"]
              if i["category"] == "Cardiovascular")
    r = cv["reason"]
    assert "Khan" in r, "the primary source is still named"
    assert "verified" in r, "the equation's settled status is stated"
    assert "third-party package" not in r, "the superseded reason is gone"
    for blocker in ("reclassification", "threshold", "assumption"):
        assert blocker in r, f"the live blocker {blocker!r} is named"
    assert "PREVENT-PRIMARY-SOURCE" in r and "prevent_chain" in r


def test_prevent_cannot_be_evidence_qualified_while_unverified() -> None:
    assert he.PREVENT_EVIDENCE_STATE == "RISK_VERIFIED_ECONOMIC_LINKAGE_UNVERIFIED"
    cv = next(i for i in _econ()["not_monetized"]
              if i["category"] == "Cardiovascular")
    assert cv["evidence_state"] != "EVIDENCE_QUALIFIED"


# ── risk validity != economic validity ───────────────────────────────────

def test_a_working_risk_equation_does_not_validate_the_economic_chain(
) -> None:
    """Even a perfectly transcribed equation would not license the chain
    hanging off it: that the RRR applies at this risk level, that the cost
    is incremental rather than total, that the horizons match."""
    from wellness.bloodwork import prevent_ascvd_10yr
    assert callable(prevent_ascvd_10yr), "the risk side still works"
    assert not any(i["category"] == "Cardiovascular"
                   for i in _econ()["items"]), "the economic side does not"


def test_other_economic_rows_are_unaffected_by_the_gate() -> None:
    """Gating one pathway must not suppress the rest."""
    econ = _econ(economics_result={"findings_with_economics": [
        {"clinical_benefit": "Avoid warfarin bleed", "outcome_value": 15000,
         "prevalence": 0.35, "qaly_gain": 0.3, "cost": 300,
         "confidence": "high"}]})
    assert econ["available"] and econ["items"]
    assert "Metabolic" in {i["category"] for i in econ["items"]}


# ── the registry twins are now actually read ─────────────────────────────

def test_the_cost_constants_come_from_the_registry_not_a_literal() -> None:
    """Measured before the fix: zeroing `statin_rrr_primary` in the registry
    left the booked avoided cost unchanged at $3,895.76, so the PSA and the
    tornado were structurally blind to this pathway."""
    import econ.params as ep
    assert he._mace_cost() == ep.restated("coi_mace")      # the engine's reading: restated if it carries a price year (D-039)
    assert he._mace_qaly() == ep.value("qaly_loss_mace")
    assert he._statin_rrr() == ep.value("statin_rrr_primary")


def test_a_registry_change_now_propagates() -> None:
    import econ.params as ep
    entry = next(e for e in ep._REGISTRY
                 if getattr(e, "key", None) == "statin_rrr_primary")
    original = entry.value
    try:
        object.__setattr__(entry, "value", 0.0)
        assert he._statin_rrr() == 0.0, "a snapshot would have frozen 0.27"
    finally:
        object.__setattr__(entry, "value", original)
    assert he._statin_rrr() == original


def test_no_unregistered_copy_of_a_registered_parameter_remains() -> None:
    """The copies were numerically identical, which is why it went
    unnoticed -- a copy only diverges once someone corrects one of them."""
    import pathlib
    src = pathlib.Path("econ/totals/health_economics.py").read_text()
    for literal in ("_MACE_COST = 85_000", "_MACE_QALY = 1.5",
                    "_STATIN_RRR = 0.27"):
        assert literal not in src, f"unregistered copy is back: {literal}"


# ── the rendered page survives the absent row ────────────────────────────

def test_the_report_renders_without_the_cardiovascular_row() -> None:
    """The row was ALREADY absent in production whenever eGFR could not be
    derived, so every consumer already survives this."""
    econ = _econ()
    html = ps.render_economic_analysis_html(econ, "t")
    assert "Economic-Impact Analysis" in html


def test_the_withheld_row_is_counted_not_dropped() -> None:
    econ = _econ()
    assert econ["n_not_monetized"] >= 1
