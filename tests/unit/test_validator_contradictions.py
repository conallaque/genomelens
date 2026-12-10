# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§51: the validator blocks contradictions, never honest uncertainty.

Two more contradictions are checked on the assembled payload: an unvalued
result stating 0, and a value-of-information quantity inside the headline.
The reference scenario -- unresolved, refused and unvalued throughout --
raises neither, and raises no reconciliation error either.
"""
from __future__ import annotations

import copy

import pytest

from report.validate import errors_in, validate_payload


@pytest.fixture(scope="module")
def payload():
    from tools.econ_reference_scenario import build
    return build()["payload"]


def _checks(p):
    return [e["check"] for e in errors_in(validate_payload(p))]


def test_honest_uncertainty_passes(payload):
    got = _checks(payload)
    for c in ("Unvalued result carries a zero",
              "Information value booked as action value",
              "Headline reconciliation", "Monetized flag without a value"):
        assert c not in got, c


def test_an_unvalued_zero_blocks(payload):
    p = copy.deepcopy(payload)
    r = next(x for x in p.qualified_economics["results"]
             if x["economic_state"] == "ACTIONABLE_BUT_UNVALUED")
    r["value"] = 0
    assert "Unvalued result carries a zero" in _checks(p)


def test_a_refused_zero_blocks(payload):
    p = copy.deepcopy(payload)
    r = next(x for x in p.qualified_economics["results"]
             if x["economic_state"] == "REFUSED")
    r["value"] = 0.0
    assert "Unvalued result carries a zero" in _checks(p)


def test_information_value_in_the_headline_blocks(payload):
    p = copy.deepcopy(payload)
    p.qualified_economics["reconciliation"]["contributions"] = [
        {"quantity": "VOI", "benefit_id": "benefit:meta:value_of_information",
         "pathway_id": "x", "value": 1.0}]
    assert "Information value booked as action value" in _checks(p)
