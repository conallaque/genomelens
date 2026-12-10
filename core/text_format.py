# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Small presentation helpers shared by the report and economics text (final audit, 2026-10-22: a 3rd percentile printed "3th")."""
from __future__ import annotations


def ordinal_suffix(shown) -> str:
    """The suffix for a number AS PRINTED: "1"->"st", "2"->"nd", "3"->"rd", "11"/"12"/"13"->"th", "21"->"st"; a non-integer ("80.5") -> "th"."""
    s = str(shown).strip()
    try:
        k = int(s)
    except ValueError:
        try:
            f = float(s)
        except ValueError:
            return "th"
        if f != int(f):
            return "th"
        k = int(f)
    k = abs(k)
    return "th" if 10 <= k % 100 <= 20 else {1: "st", 2: "nd", 3: "rd"}.get(k % 10, "th")


def ordinal(n, fmt: str = ".0f") -> str:
    """`n` formatted with `fmt`, plus its suffix: ordinal(2.6) -> "3rd", ordinal(80.5, "g") -> "80.5th"."""
    shown = format(float(n), fmt) if fmt else str(n)
    return f"{shown}{ordinal_suffix(shown)}"
