# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Result-level qualification: derived, unforgeable, and always present.

The defect measured before this existed: the live economics payload carried
`identity_qualification` per row and nothing at the result level.
`[k for k in result if "qualif" in k]` returned `[]`, so a consumer could see
a row's IDENTITY was sound and still have no way to ask how defensible the
dollar figure was.
"""
from __future__ import annotations

import dataclasses

import pytest

from econ.economic_result import (ALWAYS_REQUIRED, DISPLAY_LABEL, Dimension,
                                  DimensionStatus, EconomicResult,
                                  EconomicResultGateway,
                                  EconomicResultQualification,
                                  QualificationForged, SURVIVAL_QUANTITIES,
                                  Unestablished, UnqualifiedResult, derive,
                                  display_label)
from econ.result_qualification import ResultQualification as R


def _dims(tier="published", established=True, quantity="ΔCost", **over):
    out = []
    for d in EconomicResultGateway.required_dimensions(quantity):
        spec = over.get(d.value, {})
        est = spec.get("established", established)
        out.append(DimensionStatus(
            d, established=est,
            tier=spec.get("tier", tier), detail=spec.get("detail", ""),
            blocked_reason=spec.get("blocked_reason", ""),
            unestablished_reason=(
                None if est else spec.get("reason", Unestablished.MISSING))))
    return out


# ── the derivation ───────────────────────────────────────────────────────

def test_all_published_dimensions_are_evidence_qualified() -> None:
    r = EconomicResultGateway.build("ΔCost", 1234.0, "USD",
                                    dimensions=_dims())
    assert r.qualification.status is R.EVIDENCE_QUALIFIED
    assert r.bookable is True


def test_the_weakest_dimension_decides() -> None:
    r = EconomicResultGateway.build(
        "ΔCost", 1.0, "USD",
        dimensions=_dims(provenance={"tier": "assumption"}))
    assert r.qualification.status is R.ASSUMPTION_DRIVEN
    assert r.qualification.weakest_dimensions == ("provenance",)
    assert not r.bookable


def test_a_non_null_value_does_not_confer_qualification() -> None:
    """The rule the whole module exists for."""
    r = EconomicResultGateway.build(
        "NMB", 99_999.0, "USD",
        dimensions=_dims(attribution={"established": False}))
    assert r.value == 99_999.0
    assert r.qualification.status is R.UNRESOLVED
    assert r.bookable is False


def test_no_dimensions_is_unresolved_not_clean() -> None:
    assert derive(()).status is R.UNRESOLVED


def test_synthetic_caps_an_otherwise_perfect_result() -> None:
    r = EconomicResultGateway.build("ΔQALY", 2.0, "QALY",
                                    dimensions=_dims(), synthetic=True)
    assert r.qualification.status is R.SYNTHETIC
    assert r.qualification.synthetic is True
    assert not r.bookable, "a fabricated number that can be summed will be"


def test_unestablished_is_distinguished_from_a_weak_tier() -> None:
    """Different actions. "Nobody modeled usual care" means go model it;
    "usual care is a guess" means go source it. Telling a reader to collect
    data they already have is the error this separation prevents."""
    absent = EconomicResultGateway.build(
        "ΔCost", 1.0, "USD",
        dimensions=_dims(comparator={"established": False}))
    guessed = EconomicResultGateway.build(
        "ΔCost", 1.0, "USD",
        dimensions=_dims(comparator={"tier": "assumption"}))
    assert absent.qualification.comparator_status is R.UNRESOLVED
    assert guessed.qualification.comparator_status is R.ASSUMPTION_DRIVEN
    assert "comparator:missing" in absent.qualification.unresolved_inputs
    assert not [u for u in guessed.qualification.unresolved_inputs
                if u.startswith("comparator")]


def test_a_blocked_dimension_is_refused_not_merely_unresolved() -> None:
    r = EconomicResultGateway.refused(
        "NMB", "USD", reason="economic linkage unverified")
    assert r.qualification.status is R.REFUSED
    assert r.qualification.blocked_by
    assert "economic linkage unverified" in r.reason


# ── a caller cannot forge a status ───────────────────────────────────────

def test_the_constructor_rejects_an_asserted_status() -> None:
    weak = _dims(provenance={"established": False})
    with pytest.raises(QualificationForged, match="weakest"):
        EconomicResultQualification(status=R.EVIDENCE_QUALIFIED,
                                    dimensions=tuple(weak))


def test_dataclasses_replace_cannot_forge_a_status() -> None:
    """The route a frozen dataclass would otherwise leave open."""
    q = derive(_dims(provenance={"established": False}))
    with pytest.raises(QualificationForged):
        dataclasses.replace(q, status=R.EVIDENCE_QUALIFIED)


def test_there_is_no_qualification_keyword_on_the_gateway() -> None:
    """A caller who could pass one would pass one."""
    import inspect
    sig = inspect.signature(EconomicResultGateway.build)
    assert "qualification" not in sig.parameters
    assert "status" not in sig.parameters


def test_synthetic_cannot_be_laundered_by_replace() -> None:
    q = derive(_dims(), synthetic=True)
    assert q.status is R.SYNTHETIC
    with pytest.raises(QualificationForged):
        dataclasses.replace(q, synthetic=False)


# ── every result carries one, including a null result ────────────────────

def test_an_unresolved_result_still_carries_a_qualification() -> None:
    """The shape §3 specifies."""
    r = EconomicResultGateway.unresolved(
        "ΔLY", "life-years",
        missing="intervention effect on mortality not established")
    d = r.as_dict()
    assert d["value"] is None
    assert d["qualification"] == "unresolved"
    assert d["reason"] == ("intervention effect on mortality "
                           "not established")
    assert d["bookable"] is False


def test_a_result_missing_a_dimension_is_refused_at_construction() -> None:
    """An omitted dimension must not read as a satisfied one."""
    with pytest.raises(UnqualifiedResult, match="no status declared"):
        EconomicResultGateway.build(
            "NMB", 5.0, "USD",
            dimensions=[DimensionStatus(Dimension.IDENTITY, True,
                                        "published")])


def test_every_required_dimension_is_reported_when_missing() -> None:
    with pytest.raises(UnqualifiedResult) as e:
        EconomicResultGateway.build("ΔCost", 1.0, "USD", dimensions=[])
    msg = str(e.value)
    for d in ALWAYS_REQUIRED:
        assert d.value in msg


def test_survival_evidence_is_required_only_for_survival_claims() -> None:
    """Demanding it of a cost-only result would report a false gap."""
    assert Dimension.SURVIVAL_EVIDENCE in \
        EconomicResultGateway.required_dimensions("ΔLY")
    assert Dimension.SURVIVAL_EVIDENCE not in \
        EconomicResultGateway.required_dimensions("ΔCost")
    for q in SURVIVAL_QUANTITIES:
        assert Dimension.SURVIVAL_EVIDENCE in \
            EconomicResultGateway.required_dimensions(q), q


def test_a_survival_result_without_the_mortality_chain_is_unresolved() -> None:
    dims = _dims(quantity="ΔLY",
                 survival_evidence={"established": False})
    r = EconomicResultGateway.build("ΔLY", 0.32, "life-years",
                                    dimensions=dims)
    assert r.qualification.survival_evidence_status is R.UNRESOLVED
    assert r.qualification.status is R.UNRESOLVED
    assert not r.bookable, "the 0.3218 figure's exact failure mode"


# ── the eight dimensions are individually addressable ────────────────────

def test_each_dimension_is_separately_readable() -> None:
    """Collapsing them loses the actionable part: which claim to go fix."""
    r = EconomicResultGateway.build(
        "NMB", 1.0, "USD",
        dimensions=_dims(identity={"tier": "legacy_display_identity"},
                         attribution={"tier": "assumption"}))
    q = r.qualification
    assert q.identity_status is R.LEGACY_UNQUALIFIED
    assert q.attribution_status is R.ASSUMPTION_DRIVEN
    assert q.provenance_status is R.EVIDENCE_QUALIFIED
    assert q.status is R.LEGACY_UNQUALIFIED, "weakest of the three"


def test_duplicate_dimensions_are_refused() -> None:
    d = DimensionStatus(Dimension.IDENTITY, True, "published")
    with pytest.raises(ValueError, match="duplicate"):
        derive([d, d])


def test_the_payload_exposes_all_eight_statuses() -> None:
    d = EconomicResultGateway.build("ΔCost", 1.0, "USD",
                                    dimensions=_dims()).as_dict()
    detail = d["qualification_detail"]
    for dim in Dimension:
        assert f"{dim.value}_status" in detail, dim.value


# ── rendering cannot infer status ────────────────────────────────────────

def test_every_qualification_has_a_display_label() -> None:
    """§19: the renderer looks the phrase up rather than inferring one from
    a field name or the presence of a value."""
    for q in R:
        assert q in DISPLAY_LABEL, q
        assert DISPLAY_LABEL[q].strip()


def test_an_unqualified_result_cannot_render_as_evidence_qualified() -> None:
    r = EconomicResultGateway.build(
        "ΔCost", 500.0, "USD",
        dimensions=_dims(health_effect={"established": False}))
    assert display_label(r) == "UNRESOLVED"
    assert display_label(r) != DISPLAY_LABEL[R.EVIDENCE_QUALIFIED]


def test_the_labels_are_visibly_different_per_status() -> None:
    """A distinction only a machine can see is not a disclosure."""
    labels = [DISPLAY_LABEL[q] for q in R]
    assert len(set(labels)) == len(labels)


# ── payload completeness §13 ─────────────────────────────────────────────

def test_the_payload_carries_every_field_the_tranche_requires() -> None:
    r = EconomicResultGateway.build(
        "NMB", 42.0, "USD", dimensions=_dims(),
        benefit_id="benefit:pgx:clopidogrel", mechanism="pharmacogenomic",
        arm="individual_health", beneficiary="individual",
        comparator="usual care without genotyping",
        provenance=("econ.params.statin_rrr_primary",),
        uncertainty="95% CI not propagated")
    d = r.as_dict()
    for key in ("value", "unit", "qualification", "reason", "provenance",
                "uncertainty", "comparator", "beneficiary", "arm",
                "mechanism", "benefit_id"):
        assert key in d, key
    assert d["benefit_id"] == "benefit:pgx:clopidogrel"


# ── typed unestablished reasons §8 ───────────────────────────────────────

def test_established_false_requires_a_typed_reason() -> None:
    """Free text in `detail` is not machine-readable. A consumer wanting to
    branch on "absent or rejected?" must not have to parse English."""
    with pytest.raises(ValueError, match="machine-readable"):
        DimensionStatus(Dimension.COMPARATOR, established=False,
                        detail="usual care not modeled")


def test_established_true_cannot_carry_an_unestablished_reason() -> None:
    with pytest.raises(ValueError, match="cannot carry"):
        DimensionStatus(Dimension.COMPARATOR, established=True,
                        tier="published",
                        unestablished_reason=Unestablished.MISSING)


def test_the_five_mandated_reasons_stay_separate() -> None:
    """§8: missing, unknown, out-of-domain, invalid type and biologically
    impossible must not collapse into one generic failure."""
    for name in ("MISSING", "UNKNOWN", "OUT_OF_DOMAIN", "INVALID_TYPE",
                 "BIOLOGICALLY_IMPOSSIBLE"):
        assert hasattr(Unestablished, name), name
    assert len({u.value for u in Unestablished}) == len(list(Unestablished))


def test_out_of_domain_is_not_a_data_gap() -> None:
    """The distinction that changes what a user is told. A supplied,
    correct SBP of 225 is not a missing measurement -- the MODEL is what
    does not apply, and asking the user to re-measure would be wrong."""
    assert Unestablished.OUT_OF_DOMAIN.is_a_data_gap is False
    assert Unestablished.INVALID_TYPE.is_a_data_gap is False
    assert Unestablished.BIOLOGICALLY_IMPOSSIBLE.is_a_data_gap is False
    assert Unestablished.MISSING.is_a_data_gap is True
    assert Unestablished.UNKNOWN.is_a_data_gap is True


def test_the_reason_and_offending_field_reach_the_payload() -> None:
    d = DimensionStatus(Dimension.HEALTH_EFFECT, established=False,
                        unestablished_reason=Unestablished.OUT_OF_DOMAIN,
                        offending_field="sbp", offending_value="225",
                        detail="supported range 90-200 mmHg").as_dict()
    assert d["unestablished_reason"] == "out_of_domain"
    assert d["is_a_data_gap"] is False
    assert d["offending_field"] == "sbp" and d["offending_value"] == "225"


def test_a_policy_refusal_is_refused_not_unresolved() -> None:
    """"We decline to price this" is a statement about evidence; "an input
    is missing" is a gap in the data. They must not read alike."""
    policy = DimensionStatus(
        Dimension.HEALTH_EFFECT, established=False,
        unestablished_reason=Unestablished.POLICY_REFUSAL)
    gap = DimensionStatus(Dimension.HEALTH_EFFECT, established=False,
                          unestablished_reason=Unestablished.MISSING)
    assert policy.ceiling is R.REFUSED
    assert gap.ceiling is R.UNRESOLVED
