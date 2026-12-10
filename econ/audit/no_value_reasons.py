# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Why a pathway carries no bookable value, as a TYPE rather than a sentence.

The prose reasons are already specific -- eight distinct blockers across nine
frontier rows in the reference case, and the one repeat is a pair that
genuinely shares a blocker. Prose is not the problem. The problem is that a
consumer wanting to answer "how much of this report is blocked on EVIDENCE
versus blocked on MODELING versus deliberately unpriced?" has to pattern-match
English, and any such grouping silently misclassifies the sentence it has not
seen before.

These categories are NOT severity ranks and must not be ordered as if they
were. An evidence gap and a deliberate non-monetization are equally "no
number", and treating the second as a lesser form of the first is how a
principled refusal turns into a backlog item.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.no_value_reasons` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.no_value_reasons"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "no_value_reasons", _sys.modules[__name__])

from enum import Enum


class NoValueReason(Enum):
    """One reason a pathway is not monetized."""

    CONDITIONAL_ON_EXPOSURE = "conditional_on_exposure"
    """Real value, contingent on a circumstance that has not occurred -- a
    medication not taken, a pregnancy not planned. Not a gap."""

    EVIDENCE_GAP = "evidence_gap"
    """A named parameter is unsourced. Research could close it."""

    MODEL_GAP = "model_gap"
    """The parameter exists but no defensible model connects it to a value."""

    IDENTITY_NOT_VALID = "identity_not_valid"
    """The claimed substitution or equivalence does not hold -- a tag proxy
    standing in for a required direct test, or a panel not truly replaced.
    Research cannot fix this; only a different capability can."""

    NO_PERSONAL_HEALTH_PATHWAY = "no_personal_health_pathway"
    """The finding is real and creates no action for this person -- an
    asymptomatic incidental with no workup to avoid."""

    REPRODUCTIVE_ONLY = "reproductive_only"
    """Value accrues to a prospective child, reported in its own arm."""

    ATTRIBUTION_UNDECLARED = "attribution_undeclared"
    """A value IS booked; what is missing is how much of it the genome added
    over usual care. Distinct from having no value at all."""

    NOT_PERSON_SPECIFIABLE = "not_person_specifiable"
    """The missing input is a fact about one person or family that no
    population parameter can supply. Research cannot close this."""

    DUPLICATE_OR_SUPERSEDED = "duplicate_or_superseded"
    """The value is real and credited elsewhere; counting it here would
    monetize one clinical event twice."""

    @property
    def closable_by_research(self) -> bool:
        """Whether more evidence could, in principle, produce a number.

        The three that cannot are the ones worth separating: an invalid
        identity needs a different capability, a person-specific input needs
        the person, and a deliberate non-monetization is a decision rather
        than a deficit.
        """
        return self in (NoValueReason.EVIDENCE_GAP,
                        NoValueReason.MODEL_GAP,
                        NoValueReason.ATTRIBUTION_UNDECLARED)


#: Ordered most-specific first. The first match wins, so a row whose reason
#: mentions both a proxy and an unsourced parameter is classified by the
#: structural problem rather than the parameter -- sourcing the parameter
#: would not make the proxy valid.
_RULES: tuple[tuple[str, NoValueReason], ...] = (
    ("not a valid substitute", NoValueReason.IDENTITY_NOT_VALID),
    ("tag proxy", NoValueReason.IDENTITY_NOT_VALID),
    ("attribution not declared", NoValueReason.ATTRIBUTION_UNDECLARED),
    ("no attribution declared", NoValueReason.ATTRIBUTION_UNDECLARED),
    ("may not be invented", NoValueReason.NOT_PERSON_SPECIFIABLE),
    ("family size", NoValueReason.NOT_PERSON_SPECIFIABLE),
    ("asymptomatic", NoValueReason.NO_PERSONAL_HEALTH_PATHWAY),
    ("no diagnostic workup", NoValueReason.NO_PERSONAL_HEALTH_PATHWAY),
    ("reported there and not double-counted", NoValueReason.DUPLICATE_OR_SUPERSEDED),
    ("prospective child", NoValueReason.REPRODUCTIVE_ONLY),
    ("unsourced", NoValueReason.EVIDENCE_GAP),
    ("not sourced", NoValueReason.EVIDENCE_GAP),
    ("cost", NoValueReason.EVIDENCE_GAP),
    ("penetrance", NoValueReason.EVIDENCE_GAP),
    ("conditional on", NoValueReason.CONDITIONAL_ON_EXPOSURE),
    # THE CASCADE LINKS, NAMED INDIVIDUALLY.
    #
    # `econ/cascade_value.py` reports its open links by name, and the FH row
    # used to be classified only because one of them read "family size may
    # not be invented" and matched the rule above. Kerr 2017 (PMID 28387827)
    # sourced that link, and the row immediately fell through every rule and
    # became UNCLASSIFIED -- `classify` returns None by design rather than
    # guessing, so the gap surfaced as a test failure instead of a silent
    # miscategorisation. That is the module working as intended.
    #
    # Each remaining link is a quantity somebody could measure -- an uptake
    # study, a penetrance-of-actionability study, a cost study -- so they are
    # EVIDENCE_GAP and `closable_by_research` is true of them. That is a
    # different claim from "not person-specifiable", which said the number
    # could never be known for one individual.
    ("cascade-testing uptake", NoValueReason.EVIDENCE_GAP),
    ("p(actionable state", NoValueReason.EVIDENCE_GAP),
    ("value per actionable relative", NoValueReason.EVIDENCE_GAP),
    # THE REASONS A RUN'S EXCLUSIONS AND FINDING ROWS ACTUALLY CARRY (Q-09, 2026-12-02: "36 no-value reasons in this run, 36 of them unclassified"), typed
    # from the three public smoke genomes' own stems. The order above still decides a reason that matches both.
    ("one verdict per finding", NoValueReason.DUPLICATE_OR_SUPERSEDED),
    ("duplicate of a finding already counted", NoValueReason.DUPLICATE_OR_SUPERSEDED),
    ("priced by the clinical decision it changes", NoValueReason.DUPLICATE_OR_SUPERSEDED),
    ("modifies another finding rather than carrying its own", NoValueReason.DUPLICATE_OR_SUPERSEDED),
    ("copy number not assessed", NoValueReason.NOT_PERSON_SPECIFIABLE),
    ("phenotype not resolved by this input", NoValueReason.NOT_PERSON_SPECIFIABLE),
    ("valued at zero", NoValueReason.NO_PERSONAL_HEALTH_PATHWAY),
    ("valued at no change in care", NoValueReason.NO_PERSONAL_HEALTH_PATHWAY),
    ("recommends against ordering this test", NoValueReason.NO_PERSONAL_HEALTH_PATHWAY),
    ("no economic anchor", NoValueReason.MODEL_GAP),
    ("person-level value not quantified", NoValueReason.MODEL_GAP),
    ("no disease model of its own yet", NoValueReason.MODEL_GAP),
)


def classify(blocked_reason: str) -> NoValueReason | None:
    """Type a blocker, or None when no rule matches.

    None is deliberate. A reason this module does not recognize must NOT be
    silently bucketed into the nearest category -- an unclassified blocker is
    a visible gap in this table, and a misclassified one is invisible.
    """
    if not blocked_reason:
        return None
    low = blocked_reason.lower()
    for needle, reason in _RULES:
        if needle in low:
            return reason
    return None
