# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A refusal is a semantic state, not a string some consumer remembered.

The economics extractor says "do not price this" by writing a
``registry_basis`` and zeroing ``outcome_value`` and ``qaly_gain``. There are
five such bases. ``value_of_information`` tested exactly one of them, and it
never reads the zeroed fields at all -- it recomputes averted cost from a
cost-of-illness anchor and a relative-risk fallback. So four refusals
contributed net monetary benefit built on parameters their own producer had
declined to stand behind.

These tests pin the SEMANTIC predicate. The round-trip test is the one that
matters: it reads the extractor's own source for every basis it assigns, so
a sixth basis added without classifying it fails here rather than leaking.
"""
from __future__ import annotations

import pathlib
import re

import pytest

from econ.pathway import (ACTIVE_ECON_STATUSES, NOT_PRICED_BASES,
                          EconStatus, economic_refusal,
                          is_economically_eligible)

#: Bases that DO carry a value. Kept explicit so the round-trip test can
#: partition the extractor's assignments into priced and not-priced.
PRICED_BASES = {"curated", "registry", "eligible-declared"}


@pytest.mark.parametrize("basis", sorted(NOT_PRICED_BASES))
def test_every_refusal_is_ineligible(basis) -> None:
    finding = {"finding": "x", "registry_basis": basis}
    assert not is_economically_eligible(finding), f"{basis} was priced"
    assert economic_refusal(finding), f"{basis} gave no reason"


@pytest.mark.parametrize("basis", sorted(PRICED_BASES))
def test_priced_bases_stay_eligible(basis) -> None:
    """The gate must not suppress findings that are supposed to carry value."""
    assert is_economically_eligible({"finding": "x", "registry_basis": basis})


def test_registry_basis_round_trip_against_the_extractor() -> None:
    """Every basis the extractor assigns is classified, priced or refused.

    This is the ratchet. Adding a sixth refusal basis without adding it to
    ``NOT_PRICED_BASES`` fails here, which is the whole point -- the original
    defect was a consumer that knew about one basis out of five.
    """
    source = (pathlib.Path(__file__).resolve().parents[2]
              / "econ" / "totals" / "health_economics.py").read_text(encoding="utf-8")
    assigned = set(re.findall(r'\["registry_basis"\]\s*=\s*"([a-z-]+)"', source))
    assert assigned, "found no registry_basis assignments -- test is stale"
    unclassified = assigned - set(NOT_PRICED_BASES) - PRICED_BASES
    assert not unclassified, (
        "registry_basis value(s) the eligibility predicate does not "
        f"classify: {sorted(unclassified)}. Add each to NOT_PRICED_BASES "
        "(with its EconStatus) or to PRICED_BASES."
    )


def test_econ_status_is_honoured_independently_of_basis() -> None:
    """A finding may express refusal through econ_status instead."""
    for status in EconStatus:
        finding = {"finding": "x", "econ_status": status.value}
        expected = status in ACTIVE_ECON_STATUSES
        assert is_economically_eligible(finding) is expected, (
            f"{status.name} eligibility = {not expected}, expected {expected}"
        )


def test_an_explicit_reason_always_wins() -> None:
    assert not is_economically_eligible(
        {"registry_basis": "curated", "not_valued_reason": "held back"})


def test_refusal_does_not_read_display_prose() -> None:
    """Semantic state only. A finding whose text mentions a refusal, but
    whose state says priced, is priced -- and the converse."""
    assert is_economically_eligible(
        {"registry_basis": "curated",
         "finding": "signal-only hypothetical not valued by policy"})
