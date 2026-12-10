# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The markdown summary must not crash on, or advertise, a refused finding.

NOT A PRODUCTION PATH. `generate_economics_summary` has no caller in the
pipeline -- the HTML comes from `report.renderers.build_economics_html` -- so
nothing here is evidence of production coverage, and the first test asserts
that fact so a future reader cannot mistake it for one. The defects are fixed
anyway: a crash left inside an unwired function is a crash waiting for the
day somebody wires it up.

TWO DEFECTS. Every refusal branch in `health_economics` sets `roi`,
`npv_3year` and `payback_months` to None on purpose. The summary then (1)
formatted them with `f"${None:,.0f}"`, raising TypeError and taking the whole
summary down -- the same shape as the non-numeric lab value that aborted the
clinical panel -- and (2) ranked refused rows among "top interventions by
ROI", because with no high-confidence findings the fallback ranked every
finding and refusals sorted in at `roi or 0`. On a profile where most rows
are refused, the report's headline interventions were the findings it had
declined to price.
"""
from __future__ import annotations

from econ import health_economics as he

_REFUSED = {"finding": "Refused finding", "category": "Cardiometabolic",
            "prevalence": 0.5, "outcome_value": 0, "qaly_gain": 0.0,
            "intervention_cost": 1400.0, "registry_basis": "no-declared-anchor",
            "clinical_benefit": "awareness", "cost_basis": "curated",
            "roi": None, "npv_3year": None, "payback_months": None,
            "confidence": "moderate"}
_PRICED = {"finding": "Priced finding", "category": "Cardiometabolic",
           "prevalence": 0.5, "outcome_value": 100_000, "qaly_gain": 0.4,
           "intervention_cost": 1400.0, "clinical_benefit": "screening",
           "cost_basis": "curated", "roi": 12.0, "npv_3year": 40_000.0,
           "payback_months": 6, "confidence": "moderate"}


def test_this_function_has_no_production_consumer():
    """Guards the docstring's claim, so the claim cannot go stale silently.

    If someone wires it into the pipeline, this fails and they must decide
    deliberately whether the tests below now count as production coverage.
    """
    import pathlib
    root = pathlib.Path(__file__).resolve().parents[2]
    callers = []
    for path in root.rglob("*.py"):
        parts = set(path.parts)
        if parts & {"tests", "tools", ".claude", "validation"}:
            continue
        if path.resolve() == pathlib.Path(he.__file__).resolve():
            continue
        if "generate_economics_summary" in path.read_text(encoding="utf-8"):
            callers.append(str(path.relative_to(root)))
    assert not callers, (
        f"generate_economics_summary now has consumers: {callers}. Its "
        f"docstring and this suite's standing both need revisiting.")


def test_a_refused_row_does_not_crash_the_summary():
    md = he.generate_economics_summary(
        {"findings_with_economics": [dict(_REFUSED)]})
    assert md, "the summary must survive a document of refusals"
    assert "not computed" not in md or "$None" not in md


def test_an_all_refused_profile_claims_no_intervention():
    md = he.generate_economics_summary(
        {"findings_with_economics": [dict(_REFUSED), dict(_REFUSED)]})
    assert "No intervention can be ranked" in md
    assert "Refused finding" not in md, (
        "a finding this report declines to price was advertised as one of "
        "its top interventions")


def test_a_refused_row_never_displaces_a_priced_one():
    md = he.generate_economics_summary(
        {"findings_with_economics": [dict(_REFUSED), dict(_PRICED)]})
    assert "Priced finding" in md
    assert "Refused finding" not in md


def test_a_priced_row_with_an_uncomputed_field_still_renders():
    """The None-guard is not refusal-specific; a priced row can carry one."""
    md = he.generate_economics_summary({"findings_with_economics": [
        dict(_PRICED, npv_3year=None, payback_months=None)]})
    assert "Priced finding" in md
    assert "not computed" in md
    assert "None" not in md, "a missing figure must be named, not printed raw"
