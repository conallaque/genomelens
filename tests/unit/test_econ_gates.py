# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""§88–§96: the final economic gates hold, as measured by tools/econ_gates."""
from __future__ import annotations

import pytest


@pytest.fixture(scope="module")
def gates():
    from tools.econ_gates import measure
    return measure()


ZERO = ("HEADLINE_WITHOUT_RECONCILED_PATHWAY",
        "BOOKED_QUANTITY_WITHOUT_BENEFIT_ID",
        "BOOKED_QUANTITY_WITHOUT_COMPARATOR",
        "HEADLINE_RECONCILIATION_RESIDUAL",
        "CROSS_BENEFICIARY_DOUBLE_COUNT",
        "INFORMATION_VALUE_BOOKED_AS_ACTION_VALUE",
        "COMPONENT_PARENT_DOUBLE_COUNT")


@pytest.mark.parametrize("part", ["scenario", "qualified_fixture"])
def test_the_headline_gates_are_zero(gates, part):
    for k in ZERO:
        assert gates[part][k] == 0, (part, k)


def test_the_scenario_gates(gates):
    g = gates["scenario"]
    assert g["ECONOMIC_SINGLE_SOURCE_OF_TRUTH"] == "PASS"
    for k in ("UNMATCHED_RENDERED_FIGURES", "CANONICAL_RESULTS_NOT_RENDERED",
              "UNVALUED_RENDERED_AS_ZERO", "MONETIZED_WITHOUT_CANONICAL_VALUE",
              "VALIDATOR_ERRORS"):
        assert g[k] == 0, k
    # the decision-model rows whose every input is sourced, and nothing else
    # (2026-09-27; before they reached the ledger the headline was None)
    from tools.econ_reference_scenario import build
    mt = build()["voi_result"]["modeled_total"]
    assert g["HEADLINE_VALUE"] == pytest.approx(
        mt["evidence_supported_value"], abs=0.01)
    assert g["VISIBLE_NON_HEADLINE_RESULTS"] > 0


def test_the_qualified_fixture_books_only_its_own_arm(gates):
    """800 = 500 + 300. The assumption-tier row, the reproductive and payer
    values and the VOI figure are all excluded."""
    assert gates["qualified_fixture"]["HEADLINE_VALUE"] == 800.0
