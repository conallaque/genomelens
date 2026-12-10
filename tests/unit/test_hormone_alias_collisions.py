# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""No hormone alias may capture a different analyte.

Three real collisions reached real data before this existed: bioavailable
testosterone resolving to total, "free t" capturing Free Thyroxine Index,
and the substring matcher underneath both. Matching is now token-aware and
a thyroid label can never become a sex hormone.
"""
from __future__ import annotations

import pytest

from wellness.hormone_markers import HORMONE_MARKERS, resolve_marker

#: Labels from real laboratory panels that must NOT resolve to a sex hormone.
FOREIGN = [
    "Free Thyroxine Index", "Thyroxine (T4)", "Free T4", "Free T3",
    "T3 Uptake", "Reverse T3", "TSH", "Thyroid Peroxidase Ab",
    "Thyroglobulin", "Total Protein", "Total Urine Volume",
    "Total Bilirubin", "Free Light Chains", "T4, Total",
]

#: Labels that must resolve, and to exactly this analyte.
EXACT = [
    ("Testosterone, Serum", "testosterone_total"),
    ("Testosterone Total", "testosterone_total"),
    ("Free Testosterone(Direct)", "testosterone_free"),
    ("Testosterone, Free", "testosterone_free"),
    ("TESTOSTERONE,BIOAVAIL", "testosterone_bioavailable"),
    ("Bioavailable Testosterone", "testosterone_bioavailable"),
    ("Estradiol", "estradiol"),
    ("DHEA-Sulfate", "dhea_s"),
    ("Sex Hormone Binding Globulin", "shbg"),
    ("Prolactin", "prolactin"),
]


@pytest.mark.parametrize("label", FOREIGN)
def test_a_foreign_analyte_never_resolves_to_a_sex_hormone(label) -> None:
    got = resolve_marker(label)
    assert got is None or got == "albumin", (
        f"{label!r} resolved to {got!r}; reference intervals for these "
        f"analytes differ by several fold and a collision turns a normal "
        f"value into a gross abnormality"
    )


@pytest.mark.parametrize("label,expected", EXACT)
def test_a_real_label_resolves_to_exactly_one_analyte(label, expected) -> None:
    assert resolve_marker(label) == expected


def test_every_alias_collision_is_resolved_by_longest_match() -> None:
    """The audit that matters.

    Token-runs of one alias inside another are unavoidable: "testosterone"
    sits inside "bioavailable testosterone" and always will. Longest-first
    matching is what makes that safe, and it is safe only while the LONGER
    alias exists in the table. Bioavailable testosterone had no entry, so
    the shorter alias captured it and a 121 ng/dL bioavailable result was
    scored against a total-testosterone interval.

    So this does not forbid collisions. It requires that every one of them
    resolves to the more specific analyte.
    """
    alias_owner: dict[tuple, str] = {}
    for cid, (_name, _unit, aliases) in HORMONE_MARKERS.items():
        for a in aliases:
            alias_owner[tuple(a.lower().split())] = cid

    unresolved = []
    for short, short_owner in alias_owner.items():
        for long, long_owner in alias_owner.items():
            if short_owner == long_owner or len(short) >= len(long):
                continue
            if not any(long[i:i + len(short)] == short
                       for i in range(len(long) - len(short) + 1)):
                continue
            got = resolve_marker(" ".join(long))
            if got != long_owner:
                unresolved.append(
                    f"{' '.join(long)!r} should resolve to {long_owner} "
                    f"but gave {got} (captured by {' '.join(short)!r})")
    assert not unresolved, "\n  ".join([""] + unresolved)


def test_bare_free_t_is_not_an_alias() -> None:
    """Explicitly prohibited: it cannot distinguish two endocrine axes."""
    for _cid, (_n, _u, aliases) in HORMONE_MARKERS.items():
        assert "free t" not in [a.lower() for a in aliases]
