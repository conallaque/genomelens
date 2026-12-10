# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Finding-level economics provenance.

Run 03 shipped 34 economics findings with `provenance_tier` empty on all 34,
while the public README states "Each parameter carries a provenance tier".
The field was declared in report/payload.py and never set by anything.

These tests pin the two properties that matter: a tier is assigned only from
evidence actually present, and output cannot claim completeness it lacks.
"""
from __future__ import annotations

import pytest

from econ.finding_provenance import (ASSUMPTION, DERIVED, PUBLISHED,
                                     ProvenanceClaimError, UNRESOLVED, audit,
                                     enforce_no_overclaim, resolve_tier)


def _tier(**kw):
    return resolve_tier(**kw)[0]


# ── tiers come from real signals ─────────────────────────────────────────

def test_a_cited_source_is_published() -> None:
    assert _tier(source="Johnson et al. (2017) Clin Pharmacol Ther — CPIC "
                        "warfarin guideline") == PUBLISHED


@pytest.mark.parametrize("src", [
    "Kazi et al. (2014) Ann Intern Med", "WHO G6PD testing guideline (2018)",
    "CPIC rasburicase", "CMS CLFS 2024",
])
def test_citation_shapes_are_recognised(src) -> None:
    assert _tier(source=src) == PUBLISHED


def test_a_module_name_is_not_provenance() -> None:
    """`source` carries both citations and module names. A module name is
    not evidence, and must not be promoted to `published`."""
    assert _tier(source="Metal/Oxidative") == UNRESOLVED
    assert _tier(source="PGx") == UNRESOLVED


def test_a_registered_fallback_is_an_assumption() -> None:
    assert _tier(pgx_basis="generic_fallback") == ASSUMPTION
    assert _tier(intervention_cost_basis="registered_default") == ASSUMPTION


def test_a_citation_plus_a_fallback_is_derived_not_published() -> None:
    """Mixing a real source with a default is not a published estimate."""
    assert _tier(source="Hicks et al. (2015) CPIC codeine",
                 pgx_basis="generic_fallback") == DERIVED


def test_a_parametric_path_is_derived() -> None:
    assert _tier(pricing_path="voi_parametric") == DERIVED


def test_a_curated_row_without_a_citation_refuses_to_claim_one() -> None:
    t, basis = resolve_tier(pricing_path="curated_per_finding_table")
    assert t == UNRESOLVED
    assert "no citation" in basis


def test_a_not_valued_finding_has_no_pricing_provenance() -> None:
    t, basis = resolve_tier(not_valued_reason="phase unresolved")
    assert t == UNRESOLVED
    assert "not valued" in basis


def test_nothing_known_is_unresolved_not_assumption() -> None:
    """`assumption` implies a number was assumed. Silence is not that."""
    assert _tier() == UNRESOLVED


def test_every_tier_carries_an_auditable_basis() -> None:
    for kw in ({"source": "Smith et al. (2020)"}, {"pgx_basis": "generic_fallback"},
               {"pricing_path": "voi_parametric"}, {}):
        tier, basis = resolve_tier(**kw)
        assert basis.strip(), f"{tier} gave no basis"


# ── the completeness gate ────────────────────────────────────────────────

def test_audit_counts_unset_fields() -> None:
    a = audit([{"provenance_tier": PUBLISHED}, {"provenance_tier": ""},
               {"display_name": "x"}])
    assert a["total"] == 3 and a["unset"] == 2
    assert a["complete"] is False


def test_run03_shape_fails_the_completeness_claim() -> None:
    """34 findings, every tier empty -- the exact Run-03 payload."""
    findings = [{"display_name": f"f{i}", "provenance_tier": ""}
                for i in range(34)]
    a = audit(findings)
    assert a["unset"] == 34 and not a["complete"]
    with pytest.raises(ProvenanceClaimError) as e:
        enforce_no_overclaim(findings, claims_complete=True)
    assert "34 of 34" in str(e.value)


def test_a_fully_tiered_set_passes() -> None:
    findings = [{"provenance_tier": PUBLISHED}, {"provenance_tier": DERIVED}]
    enforce_no_overclaim(findings, claims_complete=True)   # must not raise
    assert audit(findings)["fully_sourced"] is True


def test_unresolved_counts_as_set_but_not_as_sourced() -> None:
    """Saying "unresolved" is honest and passes the completeness gate; it is
    not the same as being sourced, and the audit keeps them apart."""
    findings = [{"provenance_tier": UNRESOLVED}]
    enforce_no_overclaim(findings, claims_complete=True)
    a = audit(findings)
    assert a["complete"] is True
    assert a["fully_sourced"] is False
