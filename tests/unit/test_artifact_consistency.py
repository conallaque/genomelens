# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The cross-artifact gate, driven by the exact Run 02 contradiction.

Run 02 shipped, from one genome in one run:

    report     : APOE "not determined"
    FHIR       : APOE=no, no Observation emitted
    economics  : "APOE e4 carrier", 0.01773 QALY / $1,419 booked

Every artifact validated on its own. These tests pin the comparison that
nothing was doing.
"""
from __future__ import annotations

import pytest

from core.apoe_state import APOEState, DETERMINED, UNRESOLVED
from core.artifact_consistency import (ABSENT, APOE_KEY, ASSERT_ABSENT,
                                       ASSERT_MONETIZED,
                                       ASSERT_NOT_DETERMINED, ASSERT_PRESENT,
                                       ASSERT_SILENT, ArtifactAssertion,
                                       ArtifactContradiction, CanonicalClaim,
                                       PRESENT, UNRESOLVED as C_UNRESOLVED,
                                       apoe_canonical, apoe_assertions,
                                       check_consistency, enforce)


def _canon(state, capable=True):
    return {APOE_KEY: CanonicalClaim(APOE_KEY, state, assay_capable=capable)}


def test_run02_contradiction_is_caught() -> None:
    """The exact shipped bundle must now fail generation."""
    canonical = _canon(C_UNRESOLVED)          # report said "not determined"
    assertions = [
        ArtifactAssertion("report", APOE_KEY, ASSERT_NOT_DETERMINED),
        ArtifactAssertion("economics", APOE_KEY, ASSERT_MONETIZED,
                          "APOE e4 carrier, $1,419"),
    ]
    violations = check_consistency(canonical, assertions)
    assert violations, "run 02's bundle must not validate"
    rules = {v.rule for v in violations}
    assert "mutually_exclusive_assertions" in rules
    assert "artifact_contradicts_canonical" in rules
    with pytest.raises(ArtifactContradiction):
        enforce(canonical, assertions)


def test_present_cannot_coexist_with_absent() -> None:
    v = check_consistency(_canon(PRESENT), [
        ArtifactAssertion("report", APOE_KEY, ASSERT_PRESENT),
        ArtifactAssertion("fhir", APOE_KEY, ASSERT_ABSENT)])
    assert any(x.rule == "mutually_exclusive_assertions" for x in v)


def test_present_cannot_coexist_with_not_determined() -> None:
    v = check_consistency(_canon(PRESENT), [
        ArtifactAssertion("economics", APOE_KEY, ASSERT_PRESENT),
        ArtifactAssertion("report", APOE_KEY, ASSERT_NOT_DETERMINED)])
    assert any(x.rule == "mutually_exclusive_assertions" for x in v)


def test_economics_may_not_monetize_what_canonical_calls_absent() -> None:
    v = check_consistency(_canon(ABSENT), [
        ArtifactAssertion("economics", APOE_KEY, ASSERT_MONETIZED)])
    assert any(x.rule == "artifact_contradicts_canonical" for x in v)


def test_economics_may_not_monetize_an_unresolved_claim() -> None:
    """Precisely the Run 02 failure-open path."""
    v = check_consistency(_canon(C_UNRESOLVED), [
        ArtifactAssertion("economics", APOE_KEY, ASSERT_MONETIZED)])
    assert any(x.rule == "artifact_contradicts_canonical" for x in v)


def test_fhir_may_not_emit_negative_when_canonical_is_present() -> None:
    v = check_consistency(_canon(PRESENT), [
        ArtifactAssertion("fhir", APOE_KEY, ASSERT_ABSENT)])
    assert any(x.rule == "artifact_contradicts_canonical" for x in v)


def test_absence_requires_assay_capability() -> None:
    """An ABSENT canonical state on a locus we cannot interrogate is a
    coverage gap wearing a negative's clothes."""
    v = check_consistency(_canon(ABSENT, capable=False), [
        ArtifactAssertion("report", APOE_KEY, ASSERT_ABSENT)])
    assert any(x.rule == "absence_without_capability" for x in v)


def test_claim_with_no_canonical_state_is_a_violation() -> None:
    v = check_consistency({}, [
        ArtifactAssertion("economics", APOE_KEY, ASSERT_MONETIZED)])
    assert any(x.rule == "no_canonical_state" for x in v)


def test_consistent_bundle_passes() -> None:
    canonical = _canon(PRESENT)
    assertions = [
        ArtifactAssertion("report", APOE_KEY, ASSERT_PRESENT),
        ArtifactAssertion("economics", APOE_KEY, ASSERT_MONETIZED),
        ArtifactAssertion("fhir", APOE_KEY, ASSERT_PRESENT),
    ]
    assert check_consistency(canonical, assertions) == []
    enforce(canonical, assertions)  # must not raise


def test_silence_is_never_a_contradiction() -> None:
    canonical = _canon(C_UNRESOLVED)
    assertions = [ArtifactAssertion("economics", APOE_KEY, ASSERT_SILENT),
                  ArtifactAssertion("fhir", APOE_KEY, ASSERT_SILENT)]
    assert check_consistency(canonical, assertions) == []


# ── adapter: canonical APOEState -> claim ────────────────────────────────

def test_apoe_canonical_maps_e4_carrier_to_present() -> None:
    st = APOEState(status=DETERMINED, genotype="E3/E4", e4_count=1)
    assert apoe_canonical(st).state == PRESENT


def test_apoe_canonical_maps_e3_e3_to_absent() -> None:
    st = APOEState(status=DETERMINED, genotype="E3/E3", e4_count=0)
    assert apoe_canonical(st).state == ABSENT


def test_apoe_canonical_maps_unresolved() -> None:
    st = APOEState(status=UNRESOLVED, reason="rs7412 missing")
    c = apoe_canonical(st)
    assert c.state == C_UNRESOLVED and "rs7412" in c.detail


def test_apoe_assertions_detect_economics_booking() -> None:
    a = apoe_assertions(economics_findings=[
        {"gene": "APOE", "display_name": "APOE ε4 carrier"}])
    assert any(x.artifact == "economics" and x.asserts == ASSERT_MONETIZED
               for x in a)


def test_apoe_assertions_detect_economics_silence() -> None:
    a = apoe_assertions(economics_findings=[{"gene": "HFE"}])
    assert any(x.artifact == "economics" and x.asserts == ASSERT_SILENT
               for x in a)


def test_end_to_end_unresolved_plus_booking_raises() -> None:
    st = APOEState(status=UNRESOLVED, reason="rs7412 insufficient_coverage")
    canonical = {APOE_KEY: apoe_canonical(st)}
    assertions = apoe_assertions(economics_findings=[
        {"gene": "APOE", "display_name": "APOE ε4 carrier"}])
    with pytest.raises(ArtifactContradiction):
        enforce(canonical, assertions)


def test_stage_reads_the_contract_rows_key() -> None:
    """The stage hands the gate `findings_with_economics`, the key the producer writes (it once read "findings")."""
    from econ.contracts import EconomicsResult
    from pipeline.stages.health_economics import economics_rows

    assert "findings_with_economics" in EconomicsResult.__annotations__
    assert "findings" not in EconomicsResult.__annotations__
    row = {"gene": "APOE", "display_name": "APOE ε4 carrier"}
    rows = economics_rows({"status": "success", "findings_with_economics": [row]})
    assert rows == [row]
    assert economics_rows(None) == [] and economics_rows({"findings": [row]}) == []
    st = APOEState(status=UNRESOLVED, reason="rs7412 insufficient_coverage")
    with pytest.raises(ArtifactContradiction):
        enforce({APOE_KEY: apoe_canonical(st)}, apoe_assertions(economics_findings=rows))
