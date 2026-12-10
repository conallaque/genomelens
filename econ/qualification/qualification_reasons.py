# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Typed blockers for economic results, so a refusal can be counted.

EVERY RESULT ALREADY CARRIES PROSE. What none of the unresolved ones carried
was a TYPE, so "why is this not a number?" could only be answered by reading
nine sentences and grouping them by eye. That is the same defect
`econ/no_value_reasons.py` fixed for ledger rows, one layer up.

THE DISTINCTION THAT MATTERS MOST is between a gap someone could close and a
state that is correct and permanent. Both render as "no number", and
treating the second as the first turns a principled refusal into a backlog
item that never clears. `is_closable` is that line.

NOT A SEVERITY SCALE. A result excluded because it belongs to another
beneficiary is not a worse result than one missing a parameter; it is a
different kind of statement. Ordering them would invite a reader to treat
the list as a queue.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.qualification_reasons` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.qualification_reasons"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "qualification_reasons", _sys.modules[__name__])

from enum import Enum


class QualificationBlocker(Enum):
    """Why one economic result is not a booked number."""

    NO_USUAL_CARE_COMPARATOR = "no_usual_care_comparator"
    """No comparator arm is modeled, so there is no incremental quantity to
    compute -- only a gross one wearing an incremental label. A MODEL gap,
    not a data gap: the datum that would fix it is a comparator arm."""

    COMPARATOR_IDENTIFIED_NOT_TRANSFERABLE = "comparator_identified_not_transferable"
    """A published costed comparator arm EXISTS and has been located, and it
    cannot be used as published.

    Strictly better than NO_USUAL_CARE_COMPARATOR and strictly worse than a
    booked number, and the distinction is worth a state of its own: the
    first says nobody has looked, this says somebody looked, found it, and
    can say exactly what stands between the published figure and this
    model. For CYP2C19 that is a Dutch analysis in euros at an unstated
    price year discounted 4%/1.5% against this engine's 3%/3%.

    Rebasing it silently would trade one unsupported number for another,
    which is why this is a state rather than a conversion."""

    QUANTITY_NOT_PRODUCED = "quantity_not_produced"
    """The producer on this path emits no such field at all.

    Distinct from every evidence state, and the distinction is practical:
    an evidence gap sends someone to find data, and this sends them to the
    producer. The pooled CEA has no life-year field, so reading one from it
    returned None in every run while the attached reason blamed an empty
    survival registry -- separately true, and not the cause.

    A converter reading a key its producer never writes is a defect wearing
    a refusal's clothes, and it is invisible precisely because the refusal
    looks reasonable."""

    NO_SURVIVAL_EVIDENCE = "no_survival_evidence"
    """No registered survival evidence on any contributing pathway, so a
    life-year difference cannot be formed."""

    INHERITED_FROM_COMPONENT = "inherited_from_component"
    """This quantity is unresolved only because an input quantity is. It has
    no defect of its own and will resolve when its component does --
    reporting it as an independent gap would triple-count one problem."""

    PRICE_SUBSTITUTION_ONLY = "price_substitution_only"
    """A fee-schedule price set against a callset cost. Real, and carrying
    no health effect BY CONSTRUCTION -- there is no clinical outcome in a
    price comparison. NOT_MODELLED rather than missing."""

    SEPARATE_BENEFICIARY_ARM = "separate_beneficiary_arm"
    """Reported in full under a different beneficiary. Nothing is missing;
    adding it to the personal medical total would be a category error. The
    single most misleading thing to call UNRESOLVED, because it reads as a
    failure when it is the design working."""

    LOAD_BEARING_ASSUMPTION = "load_bearing_assumption"
    """Computed, and a decisive input is a stated guess. Distinct from a
    missing input: the number exists and should not be trusted, which is a
    stronger and more useful claim than 'unknown'."""

    IDENTITY_NOT_VERIFIED = "identity_not_verified"
    """The implementation has not been checked against the source it cites.
    Inputs may be fine; the transcription is unaudited."""

    POLICY_WITHHELD = "policy_withheld"
    """Deliberately not computed. A statement about evidence standards."""

    NOT_PERSON_SPECIFIABLE = "not_person_specifiable"
    """The missing input is a fact about one person or family that no
    population parameter supplies. Research cannot close it."""

    PARAMETER_UNSOURCED = "parameter_unsourced"
    """A named parameter has no source. The ordinary, closable case."""

    ANALYSIS_BASIS_NOT_QUALIFICATION = "analysis_basis_not_qualification"
    """The block reports WHICH POPULATION a number describes, which is a
    different question from how defensible the number is.

    Not a gap in the data and not a gap in the model: the quantity answers
    a different question than qualification asks. Classifying it as a
    missing input would send someone to collect a datum that would not
    change it, and classifying it as a comparator gap would be simply
    wrong -- the VOI block has no comparator to be missing."""

    @property
    def is_closable(self) -> bool:
        """Whether more evidence or modeling could produce a number.

        The four that cannot are the point of the enum: a price
        substitution has no health effect to find, a separate arm is not
        missing anything, a person-specific input needs the person, and a
        policy refusal is a decision rather than a deficit.
        """
        return self not in (
            QualificationBlocker.PRICE_SUBSTITUTION_ONLY,
            QualificationBlocker.SEPARATE_BENEFICIARY_ARM,
            QualificationBlocker.NOT_PERSON_SPECIFIABLE,
            QualificationBlocker.POLICY_WITHHELD,
            QualificationBlocker.ANALYSIS_BASIS_NOT_QUALIFICATION,
        )

    @property
    def is_a_data_gap(self) -> bool:
        """Whether supplying a DATUM fixes it, as opposed to a model.

        NO_USUAL_CARE_COMPARATOR is deliberately excluded: no measurement
        closes it, only a modeled arm.
        """
        return self in (QualificationBlocker.PARAMETER_UNSOURCED,
                        QualificationBlocker.NO_SURVIVAL_EVIDENCE)


#: Ordered most specific first; first match wins. A structural blocker beats
#: a parameter blocker, because sourcing a parameter leaves the structure
#: exactly as it was.
_RULES: tuple[tuple[str, QualificationBlocker], ...] = (
    ("accrues to a different beneficiary",
     QualificationBlocker.SEPARATE_BENEFICIARY_ARM),
    ("cost substitution against a fee schedule",
     QualificationBlocker.PRICE_SUBSTITUTION_ONLY),
    ("identity:", QualificationBlocker.IDENTITY_NOT_VERIFIED),
    ("is verified against no", QualificationBlocker.IDENTITY_NOT_VERIFIED),
    ("inherits the unresolved", QualificationBlocker.INHERITED_FROM_COMPONENT),
    ("carries no such field", QualificationBlocker.QUANTITY_NOT_PRODUCED),
    ("does not produce", QualificationBlocker.QUANTITY_NOT_PRODUCED),
    ("life_years_evidence_qualified=false",
     QualificationBlocker.NO_SURVIVAL_EVIDENCE),
    ("no registered survival evidence",
     QualificationBlocker.NO_SURVIVAL_EVIDENCE),
    ("no survival evidence is registered",
     QualificationBlocker.NO_SURVIVAL_EVIDENCE),
    ("comparator identified", 
     QualificationBlocker.COMPARATOR_IDENTIFIED_NOT_TRANSFERABLE),
    ("no usual-care comparator", QualificationBlocker.NO_USUAL_CARE_COMPARATOR),
    ("comparator is unresolved", QualificationBlocker.NO_USUAL_CARE_COMPARATOR),
    ("may not be invented", QualificationBlocker.NOT_PERSON_SPECIFIABLE),
    # THE POOL RULE'S REASONS (econ.pool_inputs.refusal_reason, round 8).
    # A missing age or sex is a fact about the person; a missing age window
    # is a source nobody has supplied; the other three are deliberate.
    ("no age was observed", QualificationBlocker.NOT_PERSON_SPECIFIABLE),
    ("no sex was observed", QualificationBlocker.NOT_PERSON_SPECIFIABLE),
    ("no verified age window", QualificationBlocker.PARAMETER_UNSOURCED),
    ("no published value for men", QualificationBlocker.POLICY_WITHHELD),
    ("past the age the penetrance is quoted to",
     QualificationBlocker.POLICY_WITHHELD),
    ("protocol does not run", QualificationBlocker.POLICY_WITHHELD),
    ("family size", QualificationBlocker.NOT_PERSON_SPECIFIABLE),
    ("policy", QualificationBlocker.POLICY_WITHHELD),
    ("reports which population",
     QualificationBlocker.ANALYSIS_BASIS_NOT_QUALIFICATION),
    ("analysis basis", QualificationBlocker.ANALYSIS_BASIS_NOT_QUALIFICATION),
    ("assumption", QualificationBlocker.LOAD_BEARING_ASSUMPTION),
    # A HEALTH EFFECT PRICED FROM AN UNCITED ROW IS AN UNSOURCED
    # PARAMETER, and needed its own rule because the prose says "carries
    # no citation" rather than "unsourced". This surfaced only after the
    # comparator dimension was closed: comparator was previously the
    # binding constraint on these rows and masked it. Closing one
    # dimension exposing an untyped one underneath is the pattern to
    # expect, not an anomaly.
    ("carries no citation", QualificationBlocker.PARAMETER_UNSOURCED),
    ("unsourced", QualificationBlocker.PARAMETER_UNSOURCED),
    ("not sourced", QualificationBlocker.PARAMETER_UNSOURCED),
)


def classify(reason: str) -> QualificationBlocker | None:
    """Type a prose reason, or None when no rule matches.

    None is deliberate and is the useful answer when it happens: an
    unclassified result is visible in a count, and a misclassified one is
    not.
    """
    if not reason:
        return None
    low = reason.lower()
    for needle, blocker in _RULES:
        if needle in low:
            return blocker
    return None
