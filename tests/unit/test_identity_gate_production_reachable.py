# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The identity gate that RUNS must be the one that was hardened.

WHAT THE REACHABILITY AUDIT FOUND. `econ.pathway.gate_on_identity` was
converted from a denylist to `IDENTITY_PERMITS_VALUE`, tested, and its
mutation killed. A `sys.setprofile` trace of a real `analyze.py` run then
showed it is never called: neither `econ.gateway.resolve_economic_pathway`
nor `econ.pathway.compute` executes on a production chip run -- in
`econ/gateway.py` only class bodies ran.

The gate production DOES reach is `EconEligibility.resolve`, and it was
still a denylist. Measured against `_IDENTITY_BLOCKS_VALUE`, eleven
statuses booked full economic value, including `'identity_conflict '` --
the denied value with one trailing space, the identical whitespace hole
the other fix was written to close.

A guard is not implemented because a correct function exists. It is
implemented when the path production takes calls it.
"""
from __future__ import annotations

import pandas as pd
import pytest

from core.clinical_state import Actionability, ClinicalState, ParameterFit
from econ.pathway import (IDENTITY_PERMITS_VALUE, EconEligibility, EconStatus,
                          identity_permits_value)

#: Statuses that booked value before the flip. Every one is either a real
#: vocabulary a producer could plausibly emit, a whitespace/case variant of
#: a DENIED value, or a typo -- and a denylist cannot see any of them.
LEAKED_BEFORE = (
    "identity_unverified", "identity_failed", "identity_ambiguous",
    "identity_provisional", "not_verified", "verified", "",
    "identity_conflict ", "IDENTITY_CONFLICT ", "typo_status", "nonsense",
)


def _resolve(identity_status):
    """An otherwise maximally eligible finding. Identity is the only gate
    under test, so everything else must pass or the assertions are vacuous."""
    return EconEligibility(
        finding_id="t", identity_status=identity_status,
        clinical_state=ClinicalState.DOMINANT_PATHOGENIC_HET,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.GENOTYPE_SPECIFIC,
        clinically_actionable=True).resolve()


def test_the_fixture_is_eligible_but_for_identity():
    """Guards every assertion below: if the finding were ineligible for
    another reason, refusing it would prove nothing about identity."""
    eligible, status, _why = _resolve("identity_verified")
    assert eligible and status is EconStatus.ECON_MODELED


@pytest.mark.parametrize("status", LEAKED_BEFORE)
def test_no_unenumerated_status_books_value_on_the_live_path(status):
    eligible, st, why = _resolve(status)
    assert not eligible, f"{status!r} booked economic value"
    assert st is EconStatus.ECON_IDENTITY_NOT_VERIFIED
    assert why, "a refusal must state its reason"


def test_whitespace_and_case_cannot_launder_a_denied_status():
    """The specific mechanism: `identity_conflict` was denied and
    `'identity_conflict '` was not, because a denylist tests membership of
    the raw string."""
    for spelling in ("identity_conflict", "identity_conflict ",
                     " identity_conflict", "IDENTITY_CONFLICT",
                     "Identity_Conflict "):
        assert not _resolve(spelling)[0], f"{spelling!r} passed"


def test_whitespace_and_case_do_not_break_a_permitted_status():
    """Normalization must work in both directions, or the flip trades a
    false positive for a false negative."""
    for spelling in ("identity_verified", "identity_verified ",
                     " identity_verified", "IDENTITY_VERIFIED",
                     "Identity_Verified"):
        assert _resolve(spelling)[0], f"{spelling!r} was refused"


def test_the_default_identity_status_is_refused():
    """Producers that never declare one must not get value by omission.
    Twenty of the twenty-one finding producers in `health_economics` do not
    construct an `EconEligibility` at all; the one that does defaults to
    `identity_unknown`."""
    assert EconEligibility.__dataclass_fields__[
        "identity_status"].default == "identity_unknown"
    assert not _resolve("identity_unknown")[0]


def test_both_identity_gates_now_agree():
    """Two gates for one policy is how this drifted. They must not disagree.

    `gate_on_identity` is currently unreachable from production, so this is
    the check that stops the reachable one regressing back to a separate
    answer while the unreachable one stays correct.
    """
    for status in (*LEAKED_BEFORE, "identity_verified", "identity_unknown",
                   "identity_conflict", "identity_partial"):
        live = _resolve(status)[0]
        canonical = identity_permits_value(status)
        assert live == canonical, (
            f"{status!r}: live gate says {live}, "
            f"canonical predicate says {canonical}")


def test_the_allowlist_is_still_one_value():
    assert IDENTITY_PERMITS_VALUE == frozenset({"identity_verified"}), (
        "widening this is how an unverified variant comes to carry a price")


# ── through the real orchestrator, not the dataclass ──────────────────────
def test_a_production_run_refuses_an_unidentified_carrier_finding():
    """Drives `analyze_health_economics`, which is what `analyze.py` calls.

    A production trace showed `EconEligibility.resolve` is invoked exactly
    once per run, from `_carrier_context_record` -- so this is the path
    that matters, and testing the dataclass alone would not prove it is
    connected to anything.
    """
    from econ.health_economics import analyze_health_economics
    from risk.carrier import CARRIER_VARIANTS, analyze_carriers

    gt = {}
    for row in CARRIER_VARIANTS:
        alt = str(row["pathogenic_allele"])
        if len(alt) == 1:
            gt[row["rsid"]] = alt + "ACGT".replace(alt.upper(), "")[0]
    df = pd.DataFrame({"genotype": list(gt.values())}, index=list(gt.keys()))
    df.attrs["build"] = "grch38"

    res = analyze_health_economics({}, df, carrier_result=analyze_carriers(df))
    rows = [f for f in res["findings_with_economics"]
            if f.get("category") == "Carrier Screening"]
    assert rows, "vacuous: the production path booked no carrier rows"

    for f in rows:
        if "identity_status" not in f:
            continue
        if identity_permits_value(f["identity_status"]):
            continue
        assert not f.get("econ_eligible"), (
            f"{f.get('finding')!r} carries identity "
            f"{f['identity_status']!r} and was marked eligible")
        assert not f.get("outcome_value"), (
            f"{f.get('finding')!r} booked an outcome value without a "
            f"verified identity")
        assert not f.get("qaly_gain")
