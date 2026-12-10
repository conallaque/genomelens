# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Sign stability is a statement about a decision, so a refusal has none.

THE DEFECT. `analyze_evpi` reported `sign_stable_pathways` as
`len(findings) - len(unstable)`. `_finding_nmb` returns all zeros for an
`econ_inert` row -- correctly, since the report declines to price it -- so
both interval corners evaluate to 0.0, the sign never flips, and the row fell
out of `unstable` and into the stable count by construction.

Measured before the fix: a document whose ONLY finding was refused reported
`sign_stable_pathways = 1`, claiming that one pathway's recommendation holds
everywhere the cited evidence licenses. There was no recommendation and no
evidence. The count rose with the number of findings the report had declined
to price, which is the exact opposite of what a robustness figure should do.
"""
from __future__ import annotations

from econ.value_of_information import analyze_evpi

_PRICED = {"kind": "coi", "coi_key": "Pathogenic", "label": "Priced pathway",
           "p_event": 0.2, "rrr": 0.3, "qaly": 0.5,
           "confidence": "moderate", "horizon": 25, "intervention": 500.0}
_REFUSED = dict(_PRICED, label="Refused pathway", econ_inert=True)


def _evpi(findings):
    return analyze_evpi(findings, test_cost=0.0, n=400, seed=5)


def test_positive_control_a_priced_pathway_is_still_counted():
    r = _evpi([dict(_PRICED)])
    assert r["sign_stable_pathways"] == 1
    assert r["sign_stability_pathways_assessed"] == 1
    assert r["sign_stability_pathways_refused"] == 0


def test_a_refused_pathway_is_not_a_stable_one():
    r = _evpi([dict(_REFUSED)])
    assert r["sign_stable_pathways"] == 0, (
        "a robustness result was manufactured out of a refusal")
    assert r["sign_stability_pathways_assessed"] == 0
    assert r["sign_stability_pathways_refused"] == 1


def test_adding_a_refused_pathway_does_not_raise_the_stable_count():
    alone = _evpi([dict(_PRICED)])["sign_stable_pathways"]
    mixed = _evpi([dict(_PRICED), dict(_REFUSED)])["sign_stable_pathways"]
    assert alone == mixed == 1


def test_the_basis_string_states_what_was_counted():
    """A count whose denominator is unstated cannot be checked."""
    r = _evpi([dict(_PRICED), dict(_REFUSED), dict(_REFUSED)])
    basis = r["sign_stability_basis"]
    assert "1 pathway(s) this report prices" in basis
    assert "2 it declines to price are excluded" in basis
