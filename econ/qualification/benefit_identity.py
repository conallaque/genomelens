# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One benefit id, one arm, one beneficiary — enforced where they are built.

WHY THIS EXISTS, and it is not hypothetical twice over. This repository
deduplicates economic benefits on tuples of FREE-FORM STRINGS, in four
places:

    econ/cross_modal.py:57    (benefit_id, analysis_arm, beneficiary)
    econ/value_ledger.py:124  benefit_id AND beneficiary AND mechanism
    econ/value_mechanism.py   (benefit_id, beneficiary)
    econ/gateway.py:609,772   (benefit_id, arm.value, mechanism.beneficiary)

Two spellings of one beneficiary therefore land in different buckets and BOTH
SURVIVE. Two live instances were found and fixed before this module existed:

  * `benefit:hfe:iron_overload` against `benefit:hfe_hh1_management` — two
    ids for one clinical action, the failure `econ/cross_modal.py` documents
    costing $1,560;
  * `ValueMechanism.REPRODUCTIVE.beneficiary` returning
    `prospective_offspring_and_couple` while `econ/reproductive_value.py`
    emitted `prospective_child`, so one `LedgerRow` contradicted its own
    mechanism.

Fixing spellings one at a time does not converge. The defect is that three
fields which must agree were three independent strings.

THE CONTRACT, and the reason it is small. Measured across every benefit id
reachable from the spec constructors and the live ledger, `benefit_id` is
already a function of `(arm, beneficiary, mechanism)` — the data was fine
once the two bugs above were fixed. So nothing here changes the data model;
it makes the existing invariant unbreakable. And rather than declare all
three fields per id, which is a table someone must keep correct, only ONE is
declared:

    benefit_id  ->  mechanism        declared, once, by its producer
    mechanism   ->  (arm, beneficiary)   DERIVED from the typed enum

Arm and beneficiary can therefore never drift: there is no string to get
wrong, only an enum member. The single remaining way to contradict yourself
is to declare one benefit id under two mechanisms, and that raises with BOTH
declaring sites named — deliberately, because a first-writer-wins registry is
order-dependent and parallel agents have already demonstrated that order is
not stable in this repository.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.benefit_identity` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.benefit_identity"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "benefit_identity", _sys.modules[__name__])

from dataclasses import dataclass

from econ.pathways.pathway import EconArm
from econ.qualification.value_mechanism import ValueMechanism


class BenefitIdentityError(Exception):
    """A benefit whose identity fields contradict one another."""


class BenefitIdentityConflict(BenefitIdentityError):
    """One benefit id declared under two different mechanisms."""


#: The one mapping that is not already on an enum. Total over ValueMechanism
#: by construction -- `_arm_for` raises on an unmapped member rather than
#: defaulting, so adding a mechanism without deciding its arm fails loudly
#: instead of silently booking into individual health.
MECHANISM_ARM: dict[ValueMechanism, EconArm] = {
    ValueMechanism.INDIVIDUAL_HEALTH: EconArm.INDIVIDUAL_HEALTH,
    ValueMechanism.PHARMACOGENOMIC: EconArm.INDIVIDUAL_HEALTH,
    ValueMechanism.DIAGNOSTIC_ODYSSEY: EconArm.INDIVIDUAL_HEALTH,
    ValueMechanism.FUTURE_OPTION: EconArm.INDIVIDUAL_HEALTH,
    ValueMechanism.REPLACEMENT_TESTING: EconArm.REPLACEMENT_TESTING,
    ValueMechanism.REPRODUCTIVE: EconArm.REPRODUCTIVE,
    ValueMechanism.FAMILY_CASCADE: EconArm.FAMILY_CASCADE,
}


def _arm_for(mechanism: ValueMechanism) -> EconArm:
    try:
        return MECHANISM_ARM[mechanism]
    except KeyError:
        raise BenefitIdentityError(
            f"{mechanism!r} has no declared arm. Add it to MECHANISM_ARM: a "
            f"mechanism without an arm would default into individual health "
            f"and be summed into the reference case.") from None


@dataclass(frozen=True)
class EconomicBenefitIdentity:
    """The canonical identity of one economic benefit.

    `canonical_arm` and `canonical_beneficiary` are PROPERTIES, not fields.
    A field could be constructed with a value contradicting the mechanism,
    which is precisely the bug this module exists to make unrepresentable.
    """

    benefit_id: str
    mechanism: ValueMechanism
    pathway_owner: str = ""
    declared_by: str = ""
    """Where this declaration came from. Carried so that a conflict can name
    BOTH sites rather than only the one that lost the race."""

    def __post_init__(self) -> None:
        if not self.benefit_id.strip():
            raise BenefitIdentityError("benefit_id may not be blank")
        if not isinstance(self.mechanism, ValueMechanism):
            raise BenefitIdentityError(
                f"{self.benefit_id}: mechanism must be a ValueMechanism, "
                f"got {type(self.mechanism).__name__}")
        _arm_for(self.mechanism)

    @property
    def canonical_arm(self) -> EconArm:
        return _arm_for(self.mechanism)

    @property
    def canonical_beneficiary(self) -> str:
        return self.mechanism.beneficiary

    @property
    def aggregates_into_individual_health(self) -> bool:
        return self.mechanism.aggregates_into_individual_health

    @property
    def dedup_key(self) -> tuple[str, str, str]:
        """The shape every dedup site uses, built from one source."""
        return (self.benefit_id, self.canonical_arm.value,
                self.canonical_beneficiary)

    def as_dict(self) -> dict:
        return {"benefit_id": self.benefit_id,
                "mechanism": self.mechanism.value,
                "canonical_arm": self.canonical_arm.value,
                "canonical_beneficiary": self.canonical_beneficiary,
                "pathway_owner": self.pathway_owner,
                "aggregates_into_individual_health":
                    self.aggregates_into_individual_health,
                "declared_by": self.declared_by}


# ── the registry ─────────────────────────────────────────────────────────
_REGISTRY: dict[str, EconomicBenefitIdentity] = {}


def declare(benefit_id: str, mechanism: ValueMechanism, *,
            pathway_owner: str = "",
            declared_by: str = "") -> EconomicBenefitIdentity:
    """Declare a benefit's identity. Idempotent; contradiction raises.

    Re-declaring the SAME mechanism is fine and common -- several producers
    legitimately build the same id. Re-declaring a DIFFERENT mechanism means
    two modules disagree about what kind of value this is, and the error
    names both so neither has to be guessed at.
    """
    ident = EconomicBenefitIdentity(benefit_id, mechanism, pathway_owner,
                                    declared_by)
    prior = _REGISTRY.get(benefit_id)
    if prior is not None and prior.mechanism is not mechanism:
        raise BenefitIdentityConflict(
            f"{benefit_id!r} is already declared as "
            f"{prior.mechanism.value!r} (by {prior.declared_by or 'unknown'}) "
            f"and is now being declared as {mechanism.value!r} (by "
            f"{declared_by or 'unknown'}). One benefit id is one clinical "
            f"action; two mechanisms would give it two arms "
            f"({prior.canonical_arm.value} and {ident.canonical_arm.value}) "
            f"and two beneficiaries ({prior.canonical_beneficiary} and "
            f"{ident.canonical_beneficiary}), so it would survive "
            f"deduplication twice.")
    if prior is None:
        _REGISTRY[benefit_id] = ident
    return _REGISTRY[benefit_id]


def resolve(benefit_id: str) -> EconomicBenefitIdentity | None:
    return _REGISTRY.get(benefit_id)


def registry_size() -> int:
    return len(_REGISTRY)


def all_identities() -> tuple[EconomicBenefitIdentity, ...]:
    return tuple(_REGISTRY[k] for k in sorted(_REGISTRY))


def assert_consistent(benefit_id: str, *,
                      mechanism: ValueMechanism | None = None,
                      arm: str | EconArm | None = None,
                      beneficiary: str | None = None,
                      source: str = "") -> EconomicBenefitIdentity:
    """The construction-time gate. Call it from every producer's __post_init__.

    Validating at report time was the old arrangement and it is too late: by
    then the contradictory object exists, has been passed around, and the
    site that built it is out of scope. Raising here names the producer.
    """
    if mechanism is not None:
        ident = declare(benefit_id, mechanism, declared_by=source)
    else:
        ident = resolve(benefit_id)
        if ident is None:
            # Nothing declared and no mechanism offered: there is nothing to
            # check against. Silence rather than a guess -- inventing an
            # identity here would be the same class of error as the drift.
            return EconomicBenefitIdentity(
                benefit_id, ValueMechanism.INDIVIDUAL_HEALTH,
                declared_by=f"UNDECLARED (checked from {source or '?'})")

    if arm is not None:
        got = arm.value if isinstance(arm, EconArm) else str(arm)
        if got != ident.canonical_arm.value:
            raise BenefitIdentityError(
                f"{benefit_id!r} (from {source or 'unknown'}): arm {got!r} "
                f"contradicts its mechanism {ident.mechanism.value!r}, whose "
                f"arm is {ident.canonical_arm.value!r}. Two arms for one "
                f"benefit id survive deduplication separately.")
    if beneficiary is not None and beneficiary != ident.canonical_beneficiary:
        raise BenefitIdentityError(
            f"{benefit_id!r} (from {source or 'unknown'}): beneficiary "
            f"{beneficiary!r} contradicts its mechanism "
            f"{ident.mechanism.value!r}, whose beneficiary is "
            f"{ident.canonical_beneficiary!r}. This is the defect that let "
            f"one reproductive benefit book twice.")
    return ident


def audit_identities(rows) -> dict:
    """Repo-wide check over anything carrying the three fields.

    Takes any iterable of objects with `economic_benefit_id`, `beneficiary`
    and `mechanism`; duck-typed because `LedgerRow`, `BenefitClaim` and
    `MechanismClaim` are three unrelated dataclasses with the same fields.
    """
    by_id: dict[str, set] = {}
    contradictions: list[dict] = []
    for r in rows:
        bid = getattr(r, "economic_benefit_id", None)
        if not bid:
            continue
        mech = getattr(r, "mechanism", None)
        ben = getattr(r, "beneficiary", None)
        arm = getattr(r, "analysis_arm", None)
        by_id.setdefault(bid, set()).add((ben, getattr(mech, "value", mech)))
        if isinstance(mech, ValueMechanism) and ben is not None \
                and ben != mech.beneficiary:
            contradictions.append(
                {"benefit_id": bid, "row_beneficiary": ben,
                 "mechanism": mech.value,
                 "mechanism_beneficiary": mech.beneficiary,
                 "problem": "row contradicts its own mechanism"})
        if isinstance(mech, ValueMechanism) and arm is not None:
            want = _arm_for(mech).value
            if str(arm) != want:
                contradictions.append(
                    {"benefit_id": bid, "row_arm": str(arm),
                     "mechanism": mech.value, "mechanism_arm": want,
                     "problem": "arm contradicts its own mechanism"})
    split = {k: sorted(map(str, v)) for k, v in by_id.items() if len(v) > 1}
    return {"n_rows_checked": sum(1 for _ in by_id),
            "n_benefit_ids": len(by_id),
            "split_identities": split,
            "contradictions": contradictions,
            "clean": not split and not contradictions}


def reset_registry() -> None:
    """Clear the registry. FOR TESTS ONLY.

    The registry accumulates for the life of the process, which is what
    makes it catch drift between two modules that never call each other. The
    cost is that a test suite is one process: two tests legitimately reusing
    a throwaway id like `"b:r"` under different mechanisms collide, which
    says nothing about production. `tests/conftest.py` resets between tests.

    Production never calls this, so the guarantee there is unchanged — and
    `test_benefit_identity.py` enumerates every production producer into one
    fresh registry, which is the check that actually matters.
    """
    _REGISTRY.clear()


# ══════════════════════════════════════════════════════════════════════════
# Known aliases: several ids that describe ONE clinical decision
# ══════════════════════════════════════════════════════════════════════════
# MEASURED, not hypothetical. Four PGx decisions carry nine ids across three
# surfaces, because three modules each built an id from what they had:
#
#   econ/pgx_pathways.py     keys on the DRUG      benefit:pgx:clopidogrel
#   tools/coverage_frontier  keys on the PATHWAY   benefit:pgx:cyp2c19_clopidogrel
#   core/hla_state.py        keys on ALLELE:DRUG   benefit:hla:HLA-B*57:01:abacavir
#
# This is NOT currently a double-book: the surfaces share no dedup bucket
# and their totals are computed separately, verified by intersecting the
# live ledger ids with the live health-economics ids (empty). But nothing
# STOPS a future consumer summing them, and that consumer would have no way
# to know these were one decision.
#
# Renaming is not the fix here: the ledger ids are already persisted in
# frontier tooling and test assertions. Declaring the aliases is, because it
# turns an invisible equivalence into a checkable one.

DECISION_ALIASES: dict[str, tuple[str, ...]] = {
    "decision:pgx:clopidogrel": (
        "benefit:pgx:clopidogrel",
        "benefit:pgx:cyp2c19_clopidogrel"),
    "decision:pgx:abacavir": (
        "benefit:pgx:abacavir",
        "benefit:pgx:hla_b_5701_abacavir",
        "benefit:hla:HLA-B*57:01:abacavir"),
    "decision:pgx:fluoropyrimidines": (
        "benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine",
        "benefit:pgx:dpyd_fluoropyrimidine"),
    "decision:pgx:thiopurines": (
        "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine",
        "benefit:pgx:tpmt_nudt15_thiopurine"),
}

#: Reverse index: benefit id -> the decision it belongs to.
ALIAS_OF: dict[str, str] = {
    bid: decision
    for decision, bids in DECISION_ALIASES.items() for bid in bids}


def decision_for(benefit_id: str) -> str:
    """The clinical decision a benefit id describes.

    Falls back to the id itself, so an id with no declared alias is its own
    decision — which is the common and correct case.
    """
    return ALIAS_OF.get(benefit_id, benefit_id)


def audit_decision_double_booking(rows) -> dict:
    """Would summing these rows book one decision more than once?

    Takes anything with `economic_benefit_id` and a monetary attribute.
    Duck-typed for the same reason `audit_identities` is: the three row
    types are unrelated dataclasses and a dict is a fourth shape.
    """
    def _amount(r):
        # `outcome_value` IS THE KEY THE PRODUCER WRITES, and its absence here
        # made this whole audit vacuous for pharmacogenomic rows.
        # `health_economics._econ_record` stores the figure as
        # `outcome_value`; none of the other four names ever appears on those
        # dicts, so `_amount` returned None, the loop below `continue`d, and
        # every PGx row was skipped. A TPMT + NUDT15 carrier -- the exact
        # double-book this module's producer comment cites as its reason for
        # keying benefit ids on the drug rather than the gene -- passed a
        # check that had examined nothing.
        #
        # Listed last so a row carrying both a present value and an
        # outcome_value still prefers the present value.
        for attr in ("expected_present_value", "genomic_incremental_value",
                     "amount", "net", "outcome_value"):
            v = getattr(r, attr, None)
            if v is None and isinstance(r, dict):
                v = r.get(attr)
            if v is not None:
                return v
        return None

    by_decision: dict[str, list[str]] = {}
    for r in rows:
        bid = (getattr(r, "economic_benefit_id", None)
               or (r.get("canonical_benefit_id") if isinstance(r, dict)
                   else None))
        if not bid or _amount(r) is None:
            continue
        by_decision.setdefault(decision_for(bid), []).append(bid)

    # TWO WAYS TO BOOK ONE DECISION TWICE, AND THIS ONLY CAUGHT ONE.
    #
    # `len(set(b)) > 1` flags two DIFFERENT aliases mapping to one decision.
    # It cannot flag the same id appearing twice, because a set collapses it --
    # yet two rows carrying `benefit:pgx:thiopurines...` summed together book
    # that decision twice just as surely. The docstring above asks "would
    # summing these rows book one decision more than once?"; the code answered
    # a narrower question and returned clean for the broader one.
    #
    # Upstream dedup in `health_economics` normally collapses same-id rows
    # before they arrive, so this is a backstop rather than a live leak. A
    # backstop that cannot see half its failure mode is not one.
    doubled = {d: sorted(set(b)) for d, b in by_decision.items()
               if len(set(b)) > 1}
    repeated = {d: len(b) for d, b in by_decision.items()
                if len(b) > len(set(b))}
    return {"n_valued_rows": sum(len(v) for v in by_decision.values()),
            "n_decisions": len(by_decision),
            "repeated_decisions": repeated,
            "double_booked_decisions": doubled,
            "clean": not doubled and not repeated,
            "note": ("Two ways to book one decision twice: two aliases "
                     "mapping to it, or one id appearing twice. Both are "
                     "reported; `clean` requires neither. Declared aliases "
                     "make the first checkable; renaming would break "
                     "persisted ledger ids and test assertions.")}
