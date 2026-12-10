# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Cross-artifact consistency gate.

WHY THIS EXISTS. WGS benchmark run 02 shipped three mutually exclusive APOE
claims from one genome in one run -- "not determined" in the report, silence in
FHIR, and a monetized e4 carrier in economics. Every single-artifact validator
passed, because every artifact was internally consistent. Nothing compared
them.

A validator that inspects one artifact cannot see that class of defect by
construction. This module is the missing comparison: artifacts register what
they are about to assert, the gate checks those assertions against the
canonical state and against each other, and generation FAILS rather than
shipping a bundle that contradicts itself.

Deliberately generic. APOE is the first claim wired in; HLA, PGx phenotype,
carrier state and CFTR phase are the obvious next ones, and need no change here
-- only a canonical state object and the assertions to compare.
"""
from __future__ import annotations

from dataclasses import dataclass, field

# ── canonical states a claim may hold ────────────────────────────────────
PRESENT = "present"
ABSENT = "absent"
UNRESOLVED = "unresolved"

# ── what an artifact can assert about a claim ────────────────────────────
ASSERT_PRESENT = "asserts_present"
ASSERT_ABSENT = "asserts_absent"
ASSERT_NOT_DETERMINED = "asserts_not_determined"
ASSERT_MONETIZED = "monetizes"
ASSERT_SILENT = "silent"


class ArtifactContradiction(Exception):
    """Raised to fail generation. Never caught and downgraded to a warning:
    the whole point is that a contradictory bundle must not reach a reader."""


@dataclass(frozen=True)
class CanonicalClaim:
    """The one authoritative statement about a biological fact."""

    key: str
    state: str
    detail: str = ""
    assay_capable: bool = True
    """False when the pipeline cannot interrogate this locus at all. An ABSENT
    canonical state is only legitimate when this is True -- otherwise the
    absence is a coverage gap wearing a negative's clothes."""


@dataclass(frozen=True)
class ArtifactAssertion:
    artifact: str
    claim_key: str
    asserts: str
    detail: str = ""


@dataclass(frozen=True)
class Violation:
    rule: str
    claim_key: str
    message: str
    artifacts: tuple[str, ...] = ()

    def __str__(self) -> str:  # pragma: no cover - display only
        who = f" [{', '.join(self.artifacts)}]" if self.artifacts else ""
        return f"{self.rule}: {self.claim_key}: {self.message}{who}"


_CONTRADICTORY_PAIRS = {
    (ASSERT_PRESENT, ASSERT_ABSENT),
    (ASSERT_PRESENT, ASSERT_NOT_DETERMINED),
    (ASSERT_ABSENT, ASSERT_MONETIZED),
    (ASSERT_NOT_DETERMINED, ASSERT_MONETIZED),
}


def check_consistency(canonical: dict[str, CanonicalClaim],
                      assertions: list[ArtifactAssertion]) -> list[Violation]:
    """Return every contradiction found. Empty list means safe to ship."""
    out: list[Violation] = []
    by_claim: dict[str, list[ArtifactAssertion]] = {}
    for a in assertions:
        by_claim.setdefault(a.claim_key, []).append(a)

    for key, group in by_claim.items():
        claim = canonical.get(key)
        kinds = {a.asserts: a.artifact for a in group
                 if a.asserts != ASSERT_SILENT}

        # ── rule 1/2: artifacts contradicting EACH OTHER ────────────────
        for x, y in _CONTRADICTORY_PAIRS:
            if x in kinds and y in kinds:
                out.append(Violation(
                    rule="mutually_exclusive_assertions", claim_key=key,
                    message=f"{x} and {y} asserted for the same claim",
                    artifacts=(kinds[x], kinds[y])))

        if claim is None:
            out.append(Violation(
                rule="no_canonical_state", claim_key=key,
                message="artifacts assert a claim with no canonical state",
                artifacts=tuple(sorted({a.artifact for a in group}))))
            continue

        # ── rule 3: ABSENT requires demonstrated assay capability ───────
        if claim.state == ABSENT and not claim.assay_capable:
            out.append(Violation(
                rule="absence_without_capability", claim_key=key,
                message=("canonical state is ABSENT but the pipeline cannot "
                         "interrogate this locus; that is a coverage gap, "
                         "not a negative result")))

        # ── rules 4/5: artifacts contradicting the CANONICAL state ──────
        for a in group:
            if a.asserts == ASSERT_SILENT:
                continue
            bad = (
                (claim.state == PRESENT and a.asserts in
                 (ASSERT_ABSENT, ASSERT_NOT_DETERMINED)) or
                (claim.state == ABSENT and a.asserts in
                 (ASSERT_PRESENT, ASSERT_MONETIZED)) or
                (claim.state == UNRESOLVED and a.asserts in
                 (ASSERT_PRESENT, ASSERT_ABSENT, ASSERT_MONETIZED))
            )
            if bad:
                out.append(Violation(
                    rule="artifact_contradicts_canonical", claim_key=key,
                    message=(f"canonical state is {claim.state.upper()} but "
                             f"{a.artifact} {a.asserts.replace('_', ' ')}"
                             + (f" ({a.detail})" if a.detail else "")),
                    artifacts=(a.artifact,)))
    return out


def enforce(canonical: dict[str, CanonicalClaim],
            assertions: list[ArtifactAssertion], *, log=None) -> None:
    """Fail closed. Raises ArtifactContradiction on any violation."""
    violations = check_consistency(canonical, assertions)
    if not violations:
        if log:
            log(f"  Cross-artifact consistency: OK "
                f"({len(canonical)} canonical claim(s), "
                f"{len(assertions)} assertion(s))")
        return
    lines = "\n".join(f"    - {v}" for v in violations)
    if log:
        log(f"  Cross-artifact consistency: {len(violations)} VIOLATION(S)")
        for v in violations:
            log(f"    - {v}")
    raise ArtifactContradiction(
        f"{len(violations)} cross-artifact contradiction(s); refusing to "
        f"generate artifacts:\n{lines}")


# ── APOE adapter: the first claim wired in ───────────────────────────────
APOE_KEY = "APOE"


def apoe_canonical(apoe_state) -> CanonicalClaim:
    """Map the canonical APOEState onto a claim the gate understands."""
    if apoe_state is None:
        return CanonicalClaim(APOE_KEY, UNRESOLVED, "no state computed")
    if not getattr(apoe_state, "determined", False):
        return CanonicalClaim(APOE_KEY, UNRESOLVED,
                              getattr(apoe_state, "reason", "") or "unresolved")
    state = PRESENT if apoe_state.is_e4_carrier else ABSENT
    return CanonicalClaim(APOE_KEY, state, apoe_state.genotype or "")


def apoe_assertions(*, report_text: str | None = None,
                    economics_findings: list | None = None,
                    fhir_bundle: dict | None = None) -> list[ArtifactAssertion]:
    """Read back what each artifact is ABOUT to say about APOE."""
    out: list[ArtifactAssertion] = []

    if economics_findings is not None:
        booked = [f for f in economics_findings
                  if str(f.get("gene", "")).upper() == "APOE"
                  or "APOE" in str(f.get("display_name", "")).upper()]
        out.append(ArtifactAssertion(
            "economics", APOE_KEY,
            ASSERT_MONETIZED if booked else ASSERT_SILENT,
            detail=(booked[0].get("display_name", "") if booked else "")))

    if fhir_bundle is not None:
        txt = str(fhir_bundle)
        emitted = "APOE" in txt.upper()
        out.append(ArtifactAssertion(
            "fhir", APOE_KEY,
            ASSERT_PRESENT if emitted else ASSERT_SILENT))

    if report_text is not None:
        low = report_text.lower()
        if "apoe" in low:
            if "not determined" in low or "not called" in low:
                out.append(ArtifactAssertion("report", APOE_KEY,
                                             ASSERT_NOT_DETERMINED))
            else:
                out.append(ArtifactAssertion("report", APOE_KEY,
                                             ASSERT_PRESENT))
    return out
