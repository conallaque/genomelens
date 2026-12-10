# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No two states that must differ may be indistinguishable by predicate.

An enum can hold two distinct members and still collapse them in practice:
if every boolean property puts them in the same bucket, a consumer asking
the natural questions cannot tell them apart, and the distinction survives
only as long as someone remembers to read `status` directly.

FOUND BY THIS AUDIT. `MedicationStatus.NOT_RECORDED` and `NEVER_TAKEN` were
exactly that. `in_play` False, `ever_exposed` False, `is_current` False —
identical on all three. "Nobody asked" and "asked, and no" are the two
states this repository's whole unknown-is-not-negative invariant rests on.
"""
from __future__ import annotations

import pytest

from core.clinical_state_context import (DiagnosisStatus,
                                         FamilyHistoryStrength,
                                         MedicationStatus,
                                         PartnerTestingStatus,
                                         ReproductivePlanning)
from econ.expression_state import ExpressionState

#: Pairs that must be separable by at least one predicate, with the reason
#: they matter. Add a row whenever a new multistate enum lands.
MUST_SEPARATE = [
    (MedicationStatus.NOT_RECORDED, MedicationStatus.NEVER_TAKEN,
     "nobody asked vs asked and no"),
    (MedicationStatus.ACTIVE, MedicationStatus.HISTORICAL,
     "taking it now vs took it once"),
    (MedicationStatus.CONTEMPLATED, MedicationStatus.ACTIVE,
     "a pending decision vs a live prescription"),
    (DiagnosisStatus.UNKNOWN, DiagnosisStatus.RULED_OUT,
     "unrecorded vs excluded"),
    (DiagnosisStatus.SUSPECTED, DiagnosisStatus.ACTIVE,
     "a workup is open vs the disease is established"),
    (DiagnosisStatus.RESOLVED, DiagnosisStatus.ACTIVE,
     "it happened vs it is happening"),
    (FamilyHistoryStrength.NOT_RECORDED,
     FamilyHistoryStrength.CONFIRMED_ABSENT,
     "no history taken vs a negative history"),
    (PartnerTestingStatus.NOT_RECORDED, PartnerTestingStatus.NOT_TESTED,
     "unrecorded vs recorded as untested"),
    (PartnerTestingStatus.DECLINED, PartnerTestingStatus.PENDING,
     "refused vs in progress"),
    (ReproductivePlanning.NOT_RECORDED, ReproductivePlanning.NOT_PLANNING,
     "unasked vs asked and not planning"),
    (ExpressionState.GENOTYPE_ONLY_UNRESOLVED,
     ExpressionState.NOT_CURRENTLY_EXPRESSING,
     "nobody measured vs measured and normal"),
]


def _predicates(member):
    """Every public boolean property on the member's class.

    Walks the MRO's `__dict__`, not `dir()`: `EnumMeta.__dir__` returns only
    the member names, so a `dir()`-based scan finds zero properties on an
    Enum and this whole audit would pass vacuously.
    """
    out = {}
    for cls in type(member).__mro__:
        for name, attr in vars(cls).items():
            if name.startswith("_") or not isinstance(attr, property):
                continue
            val = getattr(member, name)
            if isinstance(val, bool):
                out.setdefault(name, val)
    return out


def test_the_helper_actually_finds_properties() -> None:
    """Guards the audit against passing vacuously. `dir()` on an Enum
    returns only member names, so an earlier version of `_predicates`
    found nothing and every pair looked separable."""
    assert len(_predicates(DiagnosisStatus.ACTIVE)) >= 3
    assert len(_predicates(MedicationStatus.ACTIVE)) >= 4


@pytest.mark.parametrize("a,b,why", MUST_SEPARATE,
                         ids=[f"{a.name}~{b.name}" for a, b, _ in
                              MUST_SEPARATE])
def test_a_predicate_separates_every_pair_that_must_differ(a, b, why) -> None:
    assert a is not b and a.value != b.value, why
    pa, pb = _predicates(a), _predicates(b)
    differing = [k for k in pa if pa[k] != pb.get(k)]
    assert differing, (
        f"{a.name} and {b.name} are indistinguishable by every boolean "
        f"predicate on {type(a).__name__} — {why}. A consumer asking the "
        f"natural questions cannot tell them apart, so the distinction "
        f"survives only while someone remembers to read `status` directly.")


def test_the_medication_gap_this_audit_found_is_closed() -> None:
    assert MedicationStatus.NOT_RECORDED.is_recorded is False
    assert MedicationStatus.NEVER_TAKEN.is_recorded is True
    assert MedicationStatus.NOT_RECORDED.absence_is_verified is False
    assert MedicationStatus.NEVER_TAKEN.absence_is_verified is True


def test_only_a_recorded_absence_supports_a_negative() -> None:
    """`absence_is_verified` must not be true for a drug nobody asked about,
    nor for one being taken."""
    verified = {m for m in MedicationStatus if m.absence_is_verified}
    assert MedicationStatus.NOT_RECORDED not in verified
    assert MedicationStatus.ACTIVE not in verified
    assert MedicationStatus.NEVER_TAKEN in verified


def test_every_multistate_enum_keeps_an_unknown_member() -> None:
    """Dropping the unknown member is how absence becomes a negative."""
    for enum, unknown in ((MedicationStatus, "NOT_RECORDED"),
                          (DiagnosisStatus, "UNKNOWN"),
                          (FamilyHistoryStrength, "NOT_RECORDED"),
                          (PartnerTestingStatus, "NOT_RECORDED"),
                          (ReproductivePlanning, "NOT_RECORDED")):
        assert unknown in enum.__members__, enum.__name__
