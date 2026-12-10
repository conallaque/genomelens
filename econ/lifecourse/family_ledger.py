# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Relatives' value, kept apart from the index person's.

A finding in one person makes relatives testable. Whatever that is worth
belongs to the relatives, so it lives in its own ledger: it is never added to
the index person's net monetary benefit, and it is quantified only for a
group whose every link is supplied -- how many relatives, the chance each
carries the variant, the chance each is tested, and the value of finding a
carrier. A group missing any link is listed descriptively, not priced.

Two accounting rules are enforced rather than trusted:
  * every group key is unique (a relative is counted once);
  * members of an EXCLUSIVE group (e.g. "the transmitting parent": mother or
    father, not both) cannot have carrier probabilities summing above 1.
Relatives of relatives are separate groups with their own carrier
probability; nothing recurses.
"""
from __future__ import annotations

import math
from dataclasses import dataclass


@dataclass(frozen=True)
class RelativeGroup:
    key: str
    relation: str
    n: float | None
    p_carrier: float
    p_tested: float | None
    value_per_identified: float | None
    value_status: str
    years_to_testing: float = 0.0
    exclusive_group: str = ""
    source: str = ""
    note: str = ""

    def __post_init__(self):
        if not (0.0 <= self.p_carrier <= 1.0):
            raise ValueError(f"{self.key}: p_carrier must be a probability")
        if self.p_tested is not None and not (0.0 <= self.p_tested <= 1.0):
            raise ValueError(f"{self.key}: p_tested must be a probability")
        if self.n is not None and (self.n < 0 or not math.isfinite(self.n)):
            raise ValueError(f"{self.key}: n must be a non-negative count")
        if self.years_to_testing < 0:
            raise ValueError(f"{self.key}: testing cannot precede the index result")


def family_ledger(index_label: str, groups: list[RelativeGroup], *,
                  rate: float) -> dict:
    keys = [g.key for g in groups]
    if len(keys) != len(set(keys)):
        raise ValueError("a relative group appears twice: it would be counted twice")
    excl: dict[str, float] = {}
    for g in groups:
        if g.exclusive_group:
            excl[g.exclusive_group] = excl.get(g.exclusive_group, 0.0) + g.p_carrier
    for name, tot in excl.items():
        if tot > 1.0 + 1e-9:
            raise ValueError(f"exclusive group {name!r}: carrier probabilities sum to "
                             f"{tot:.3f} > 1")
    rows, quantified, descriptive = [], 0.0, []
    for g in groups:
        exp_ident = (None if g.n is None or g.p_tested is None
                     else g.n * g.p_carrier * g.p_tested)
        value = None
        if exp_ident is not None and g.value_per_identified is not None:
            value = exp_ident * g.value_per_identified * (1.0 + rate) ** -g.years_to_testing
            quantified += value
        else:
            descriptive.append(g.key)
        rows.append({"key": g.key, "relation": g.relation, "n": g.n,
                     "p_carrier": g.p_carrier, "p_tested": g.p_tested,
                     "expected_identified": exp_ident,
                     "value_per_identified": g.value_per_identified,
                     "expected_value": value, "value_status": g.value_status,
                     "years_to_testing": g.years_to_testing,
                     "exclusive_group": g.exclusive_group, "source": g.source,
                     "note": g.note})
    return {"index": index_label, "beneficiary": "relatives (not the index person)",
            "groups": rows, "quantified_total": quantified,
            "groups_quantified": [r["key"] for r in rows if r["expected_value"] is not None],
            "groups_descriptive_only": descriptive,
            "added_to_index_nmb": False}
