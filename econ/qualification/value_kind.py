# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What *kind* of quantity a dollar figure is, and which kinds may be summed.

The failure this exists to prevent
----------------------------------
An intervention yields $10,000 of incremental net monetary benefit, and the
genome is what caused that intervention to be chosen. It is then very easy to
report

    $10,000 action value  +  $10,000 genomic information value  =  $20,000

and every term in that sum is individually defensible. The total is not. The
$10,000 is the health-economic consequence of *acting*; the information value is
the expected gain from *choosing better because you knew something*, and it is
bounded above by what the choice could have cost you had you chosen wrong. They
describe the same dollars from two directions.

Orthogonal to ``ValueMechanism``, deliberately
----------------------------------------------
``econ.value_mechanism.ValueMechanism`` answers "where does this value come
from" -- individual health, pharmacogenomic, family cascade. ``ValueKind``
answers a different question about the same row: "is this the value of the
action, or the value of the information that selected it?" A pharmacogenomic
decision has both, and they are not two mechanisms. Adding an information-value
member to ``ValueMechanism`` would have collapsed two axes into one enum and
given every consumer that iterates it -- ``report_payload`` builds its mechanism
map that way -- a row that looks like a seventh mechanism.

The rule
--------
Two kinds may be summed only if they cannot describe the same dollars. Action
value and information value *for the same decision* always can, so that pair is
refused. The same two kinds arising from **different** decisions are fine: two
decisions may each contribute action value.

Aggregation fails closed. An unknown kind, or a pair with no recorded ruling,
raises rather than defaulting to "probably additive"; decision ids are trimmed
and an empty one is refused. Note what is NOT checked: ids are compared as
strings and nothing validates that a given id names a real decision, so two
*differently misspelled* ids still read as two decisions and sum. That is
correct for genuinely distinct decisions and wrong for one decision named
twice, and only a producer can tell those apart -- `Decision.claims()` emits
both kinds under a single id, so the gap is latent until a second producer
exists.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.value_kind` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.value_kind"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "value_kind", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class ValueKind(Enum):
    """The kind of quantity a figure represents."""

    ACTION_VALUE = "action_value"
    """Incremental net monetary benefit of doing something rather than the
    comparator. The health-economic consequence itself."""

    INFORMATION_VALUE = "information_value"
    """Expected gain from deciding with a piece of information rather than
    without it. Bounded above by the action value at risk in that decision,
    because information can only be worth what choosing wrongly would cost."""

    FUTURE_OPTION_VALUE = "future_option_value"
    """Probability-weighted value of a decision not yet live. Never additive
    with a current-action total: the option and its exercise are the same
    dollars at two points in time."""

    FAMILY_VALUE = "family_value"
    """Accrues to a relative. A different beneficiary, so it is reported in its
    own arm and never folded into an individual headline."""

    REPRODUCTIVE_VALUE = "reproductive_value"
    """Accrues to a prospective child. Also a different beneficiary."""

    REPLACEMENT_COST = "replacement_cost"
    """Avoided spend on a test that would otherwise have been ordered. Not a
    health gain, and it double-counts against action value whenever the avoided
    test is the one that would have selected the same action."""


class Additivity(Enum):
    """Whether two kinds may enter one total."""

    ADDITIVE = "additive"
    SAME_DOLLARS = "same_dollars"
    """Refused: the two quantities describe the same money."""
    DIFFERENT_BENEFICIARY = "different_beneficiary"
    """Refused for a person-level total: real value, but not this person's."""
    NOT_YET_REALISED = "not_yet_realised"
    """Refused for a current-action total: a future option is not a present
    action, and adding them reports a decision that has not been made."""


#: Rulings for every unordered pair of kinds, including each kind with itself.
#: Exhaustive by construction -- `test_value_kind` asserts no pair is missing,
#: so a new kind cannot be added without deciding how it combines with all the
#: others. A missing ruling raises rather than defaulting to additive.
_PAIR_RULING: dict[frozenset, Additivity] = {}


def _rule(a: ValueKind, b: ValueKind, ruling: Additivity) -> None:
    _PAIR_RULING[frozenset((a, b))] = ruling


_INDIVIDUAL = (ValueKind.ACTION_VALUE, ValueKind.INFORMATION_VALUE,
               ValueKind.REPLACEMENT_COST)
_SEPARATE_ARM = (ValueKind.FAMILY_VALUE, ValueKind.REPRODUCTIVE_VALUE)

for _k in ValueKind:
    _rule(_k, _k, Additivity.ADDITIVE)      # two distinct decisions, same kind

_rule(ValueKind.ACTION_VALUE, ValueKind.INFORMATION_VALUE, Additivity.SAME_DOLLARS)
_rule(ValueKind.ACTION_VALUE, ValueKind.REPLACEMENT_COST, Additivity.ADDITIVE)
# ADDITIVE, BUT ONLY UNDER A PRECONDITION THAT IS TESTED, NOT ASSUMED.
# Avoided spend on a test and the decision benefit of holding its result are
# different dollars -- avoided test fee versus avoided adverse event -- so they
# add. They stop adding the moment an information-value model *internalises*
# the test fee: if V(G) is computed net of paying for the genotyping, then
# booking the avoided fee again restores money the model already spent.
#
# In this repository the premise holds: no `PGX_CEA` entry carries a `cost` or
# `intervention`, so `conditional_pgx_model` builds its genotype-guided arm with
# `testing_cost = 0.0` and never charges for the test that
# `replacement_testing` books as avoided. That is the correct treatment for an
# already-sequenced person, whose marginal genotyping cost really is zero.
#
# `test_value_kind.test_the_additivity_precondition_for_replacement_cost_holds`
# asserts the premise against the live table, so if a test cost is ever added
# the false additivity is caught rather than silently double-counted.
_rule(ValueKind.INFORMATION_VALUE, ValueKind.REPLACEMENT_COST, Additivity.ADDITIVE)
for _k in _INDIVIDUAL:
    _rule(_k, ValueKind.FUTURE_OPTION_VALUE, Additivity.NOT_YET_REALISED)
    for _s in _SEPARATE_ARM:
        _rule(_k, _s, Additivity.DIFFERENT_BENEFICIARY)
for _s in _SEPARATE_ARM:
    _rule(_s, ValueKind.FUTURE_OPTION_VALUE, Additivity.NOT_YET_REALISED)
_rule(ValueKind.FAMILY_VALUE, ValueKind.REPRODUCTIVE_VALUE,
      Additivity.DIFFERENT_BENEFICIARY)


class NonAdditiveError(ValueError):
    """Raised when a total would combine quantities that cannot be combined."""


@dataclass(frozen=True)
class ValueClaim:
    """One dollar figure, with enough context to know what it may be added to.

    ``amount`` of ``None`` is not zero. Zero asserts the value was computed and
    came out at nothing; ``None`` with a ``status`` says it was not computable,
    and the two must never print or sum the same.
    """

    decision_id: str
    kind: ValueKind
    amount: float | None
    status: str = "MODELED"
    reason: str = ""
    source_ids: tuple[str, ...] = ()

    def __post_init__(self):
        # NORMALIZE THE KEY THE GUARD COMPARES ON. `check_additive` decides
        # "same decision" by string equality, so "hfe" and "hfe " were two
        # decisions and the action-plus-information total went through -- the
        # exact $10,000 + $10,000 = $20,000 error this module exists to stop,
        # reachable by one stray space.
        object.__setattr__(self, "decision_id", str(self.decision_id).strip())
        if not self.decision_id:
            raise ValueError(
                "a claim needs a decision_id; without one the additivity "
                "guard cannot tell whether two figures describe one decision")
        if self.amount is not None and self.amount != self.amount:
            raise ValueError(
                f"{self.decision_id}: amount is NaN. A missing value must be "
                "None with a reason, and NaN propagates silently through "
                "every subtotal instead of failing closed.")
        if self.amount is not None and self.amount in (float("inf"),
                                                       float("-inf")):
            raise ValueError(f"{self.decision_id}: amount is infinite")
        if self.amount is None and not (self.status and self.reason):
            raise ValueError(
                f"{self.decision_id}: a claim with no amount must carry a "
                "status and a reason, otherwise it is indistinguishable from "
                "a value of zero downstream")
        if self.amount is not None and self.status != "MODELED":
            raise ValueError(
                f"{self.decision_id}: amount {self.amount} carries status "
                f"{self.status!r}; a figure that is present must be modeled")

    @property
    def is_estimated(self) -> bool:
        return self.amount is not None


def ruling(a: ValueKind, b: ValueKind) -> Additivity:
    """How two kinds combine. Raises if no ruling is recorded."""
    try:
        return _PAIR_RULING[frozenset((a, b))]
    except KeyError:                                     # pragma: no cover
        raise NonAdditiveError(
            f"no additivity ruling recorded for {a.name} + {b.name}. A new "
            "ValueKind must declare how it combines with every existing kind "
            "before it can be aggregated.") from None


def check_additive(claims) -> None:
    """Raise unless every pair of claims may share one total.

    Keyed on ``(decision_id, kind)``, not on kind alone: two *different*
    decisions may both contribute action value, and refusing that would make
    the guard useless. What is refused is one decision contributing both its
    action value and the information value of the same decision.
    """
    estimated = [c for c in claims if c.is_estimated]
    for i, first in enumerate(estimated):
        for second in estimated[i + 1:]:
            verdict = ruling(first.kind, second.kind)
            if verdict is Additivity.ADDITIVE:
                continue
            if (verdict is Additivity.SAME_DOLLARS
                    and first.decision_id != second.decision_id):
                # Different decisions, so not the same dollars.
                continue
            raise NonAdditiveError(
                f"cannot sum {first.kind.name} ({first.decision_id}) with "
                f"{second.kind.name} ({second.decision_id}): {verdict.value}. "
                + ("These describe the same dollars -- the action's benefit "
                   "and the value of having chosen it. Report them side by "
                   "side, never in one total."
                   if verdict is Additivity.SAME_DOLLARS else
                   "Report this in its own arm."))


def total(claims) -> float | None:
    """Sum, or raise. There is no partial or best-effort total.

    ``None`` when nothing is estimable, matching ``by_kind``. Returning ``0``
    would assert that the quantity was computed and came to nothing, which is
    the distinction this module spends its whole docstring defending -- and
    the two functions disagreed on it.
    """
    check_additive(claims)
    estimated = [c for c in claims if c.is_estimated]
    if not estimated:
        return None
    return round(sum(c.amount for c in estimated), 2)


def by_kind(claims) -> dict[str, dict]:
    """Per-kind subtotals, each internally additive, never summed across kinds.

    This is the shape a report should use: several named quantities that are
    each meaningful, rather than one number that required an illegal addition.
    """
    out: dict[str, dict] = {}
    for kind in ValueKind:
        rows = [c for c in claims if c.kind is kind]
        estimated = [c for c in rows if c.is_estimated]
        out[kind.value] = {
            "total": round(sum(c.amount for c in estimated), 2) if estimated else None,
            "n_estimated": len(estimated),
            "n_not_estimable": len(rows) - len(estimated),
            "statuses": sorted({c.status for c in rows if not c.is_estimated}),
        }
    return out
