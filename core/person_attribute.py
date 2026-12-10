# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Where a person-attribute value came from, carried with the value.

WHY THIS EXISTS. A report printed "chronological 35" and "Ancestry used here:
European" for a genome that supplied neither. Both were engine fallbacks --
`_resolve_age(default=35.0)` and a function-signature default -- and once they
reached a rendered page nothing distinguished them from something the person
had actually told us. Age is also the dominant economic lever: it sets the
horizon of every discounted quantity, so a defaulted age silently conditions
every dollar figure in the report.

The rule this module enforces:

    a value the model chose may be USED, but it may not be DISPLAYED as a
    fact about the person.

## Why this is not `InputAvailability`

`econ/absolute_risk_bridge.py` already has an availability enum, and it is the
right shape for clinical measurements. It is deliberately NOT reused here.

Its `supplies_value` property gates whether a risk equation may consume an
input. A model default has to be usable by the value-of-information path (it
needs a number) and simultaneously unusable by a risk equation (feeding a
population mean into a risk model "returns someone else's risk under this
person's name", in that module's own words). One boolean cannot express both
policies, so folding MODEL_DEFAULT into that enum would either let defaults
into risk equations or break the paths that legitimately use them.

Two questions, two types: `InputAvailability` answers "may this input be
consumed here?", and `AttributeProvenance` answers "where did this value come
from?". They compose; neither subsumes the other.
"""

from __future__ import annotations

from dataclasses import dataclass
from enum import Enum
from typing import Any


class AttributeProvenance(Enum):
    """Where a person-attribute value came from. Ordered strongest first."""

    OBSERVED = "observed"
    """Measured or read from the person's own data."""

    USER_SUPPLIED = "user_supplied"
    """Stated by the user, e.g. an `--age` flag."""

    PUBLIC_SOURCE = "public_source"
    """Taken from a public record about this specific subject -- a benchmark
    sample's published metadata, not a population figure."""

    DERIVED = "derived"
    """Computed from other attributes of this person."""

    MODEL_DEFAULT = "model_default"
    """A value the MODEL chose because the person supplied none. Usable as a
    modeling assumption; never a statement about the person."""

    STATED_ASSUMPTION = "stated_assumption"
    """A value STATED FOR THE RUN in place of an observation -- one
    demonstration age applied to every sample, declared with `--age-source`.
    The operator chose it, not the model and not the person, so it is not
    MODEL_DEFAULT; and it describes nobody, so it is not USER_SUPPLIED.
    Usable as a modeling assumption; never a statement about the person."""

    UNKNOWN = "unknown"
    """No value, and no defensible default."""

    @property
    def is_observation(self) -> bool:
        """Whether this describes the person rather than the model."""
        return self in (AttributeProvenance.OBSERVED,
                        AttributeProvenance.USER_SUPPLIED,
                        AttributeProvenance.PUBLIC_SOURCE,
                        AttributeProvenance.DERIVED)

    @property
    def may_render_as_fact(self) -> bool:
        """Whether a renderer may print this as an attribute of the person."""
        return self.is_observation


@dataclass(frozen=True)
class PersonAttribute:
    """One person-attribute value and its provenance, traveling together.

    The pairing is the point. Every previous attempt stored the number and
    recorded its provenance somewhere else, and the two parted company before
    reaching the renderer.
    """

    name: str
    value: Any
    provenance: AttributeProvenance
    note: str = ""

    def __post_init__(self) -> None:
        if not isinstance(self.provenance, AttributeProvenance):
            raise TypeError(
                f"{self.name}: provenance must be an AttributeProvenance, "
                f"not {type(self.provenance).__name__} -- a bare string would "
                f"let any caller invent a provenance level")
        if self.provenance in (AttributeProvenance.MODEL_DEFAULT,
                               AttributeProvenance.STATED_ASSUMPTION) \
                and not self.note:
            raise ValueError(
                f"{self.name}: a {self.provenance.name} must carry a note "
                f"saying what was assumed and why, or the disclosure is "
                f"unreadable")

    @property
    def is_observation(self) -> bool:
        return self.provenance.is_observation and self.value is not None

    @property
    def may_render_as_fact(self) -> bool:
        return self.provenance.may_render_as_fact and self.value is not None

    def display(self) -> str:
        """A rendering that cannot be mistaken for an observation.

        A model default never appears as a bare value. This is the method a
        renderer should reach for; printing `.value` directly is how the
        disclosure gets lost.
        """
        if self.value is None:
            return "not established"
        if self.may_render_as_fact:
            return str(self.value)
        if self.provenance is AttributeProvenance.STATED_ASSUMPTION:
            return (f"{self.value} (stated for this run, assumed — not this "
                    f"person's observed {self.name})")
        return f"{self.value} (model default — not this person's {self.name})"

    def as_dict(self) -> dict:
        return {"value": self.value, "provenance": self.provenance.value,
                "is_observation": self.is_observation, "note": self.note}


def observed(name: str, value: Any, note: str = "") -> PersonAttribute:
    return PersonAttribute(name, value, AttributeProvenance.OBSERVED, note)


def model_default(name: str, value: Any, note: str) -> PersonAttribute:
    return PersonAttribute(name, value, AttributeProvenance.MODEL_DEFAULT, note)


def unknown(name: str, note: str = "") -> PersonAttribute:
    return PersonAttribute(name, None, AttributeProvenance.UNKNOWN, note)


def user_supplied(name: str, value: Any, note: str = "") -> PersonAttribute:
    return PersonAttribute(name, value, AttributeProvenance.USER_SUPPLIED, note)


def stated_assumption(name: str, value: Any, note: str) -> PersonAttribute:
    return PersonAttribute(name, value,
                           AttributeProvenance.STATED_ASSUMPTION, note)


__all__ = ["AttributeProvenance", "PersonAttribute", "observed",
           "model_default", "unknown", "user_supplied", "stated_assumption"]
