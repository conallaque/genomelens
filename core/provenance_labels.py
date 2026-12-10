# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The four provenance labels a surfaced value carries, in one place, so every lane says the same words.

Layer: L0 foundation. No imports. The project's rule of 2026-11-29 ("ideally all of this would be visible but marked as computed but not based on
published data if that's the case; the whole point of the calculations was to show it"): a value the program calculates is shown, beside its
caveat, with exactly ONE of these labels and, in small text next to it, its source or basis. A label says where the number comes from, not how
far to trust it; the evidence tier, the state badge and the "not in any total" notes say the rest.

  Published                              the number is printed in the cited source (an estimate, an interval, a count); basis: the citation
  Derived from published                 published inputs plus a stated step (a unit conversion, a scaling, a sum); basis: the inputs and the step
  Calculated from published data         published inputs combined by the program's own model or assumption; basis: what the model assumed
  Estimated                              a probability-weighted value standing in for a call the data could not settle; basis: the weights

`report/components/provenance_label.py` renders a label with its basis. A new surface uses these constants and never types the words again.
"""
from __future__ import annotations

PUBLISHED = "Published"
DERIVED_FROM_PUBLISHED = "Derived from published"
#: The author (2026-11-29): "i mean we use published data to calculate it... find a more elegant way of stating this" (it was "Computed, not based on published data").
CALCULATED_FROM_PUBLISHED = "Calculated from published data"
COMPUTED_NOT_PUBLISHED = CALCULATED_FROM_PUBLISHED      # the first name, kept so code written against it still imports
ESTIMATED = "Estimated"

#: Every label, in the order a reader should trust them (most to least anchored in a source).
LABELS: tuple[str, ...] = (PUBLISHED, DERIVED_FROM_PUBLISHED, COMPUTED_NOT_PUBLISHED, ESTIMATED)

#: One sentence each, for a legend or a glossary. Plain words; no figure.
MEANING: dict[str, str] = {
    PUBLISHED: "The number is printed in the source named beside it.",
    DERIVED_FROM_PUBLISHED: "Published numbers combined by the step named beside it; the step is the program's, not the source's.",
    COMPUTED_NOT_PUBLISHED: "Published data combined by the program's own model or assumption; no published figure states the result.",
    ESTIMATED: "A probability-weighted value standing in for a call the data could not settle; the weights are named beside it.",
}

#: A short machine name for each label (an HTML data attribute, a test key); never shown to a reader.
SLUG: dict[str, str] = {
    PUBLISHED: "published",
    DERIVED_FROM_PUBLISHED: "derived",
    COMPUTED_NOT_PUBLISHED: "computed",
    ESTIMATED: "estimated",
}


def is_label(text: object) -> bool:
    """Whether `text` is exactly one of the four labels."""
    return text in LABELS


def slug(label: str) -> str:
    """The machine name of a label; a text that is not a label is an error, not a fifth label."""
    try:
        return SLUG[label]
    except KeyError:
        raise ValueError(f"{label!r} is not a provenance label; use one of {LABELS}") from None
