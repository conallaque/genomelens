# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Money as the engine prints it: the one number formatter the engine needs, with no dependency on the product.

`core/format.py` is the product's one place where numbers become strings, and `core.format.money` is what every report prints:
the sign leads, whole dollars, half rounds up, a missing value prints the word the caller chose, and an amount that whole dollars
would print as `$0` is never printed as `$0`. The engine cannot import `core` (it has to stand alone:
`tests/structure/test_engine_boundary.py`), so this module carries the same function.

It is a copy by necessity, so it is pinned to the original instead of trusted: `tests/unit/test_engine_boundary_a13.py` compares the
two over a grid that includes every case the original's own history is about, and the money-formatter ratchet
(`tests/structure/test_money_formatters.py`) names this module as the one sanctioned second home.
"""
from __future__ import annotations

from decimal import ROUND_HALF_UP, Decimal, InvalidOperation

#: The dash shown when a quantity is genuinely absent (the product's default; a caller passes its own word).
MISSING = "—"

__all__ = ["MISSING", "money"]


def _dec(v) -> Decimal | None:
    """Coerce to Decimal, or None when the value is not a finite number."""
    if v is None or isinstance(v, bool):
        return None
    try:
        d = Decimal(str(v))
    except (InvalidOperation, ValueError, TypeError):
        return None
    return d if d.is_finite() else None


def _round(d: Decimal, places: int = 0) -> Decimal:
    return d.quantize(Decimal(1).scaleb(-places), rounding=ROUND_HALF_UP)


def _nonzero_small(v) -> str:
    """A non-zero amount that whole dollars would print as `$0`: cents from one cent up, and below that the first two
    significant digits."""
    d = v if isinstance(v, Decimal) else _dec(v)
    a = abs(d)
    places = 2 if a >= Decimal("0.005") else max(2, -a.adjusted() + 1)
    q = _round(a, places)
    return ("-" if d < 0 else "") + f"${q:,.{places}f}"


def money(v, *, missing: str = MISSING) -> str:
    """`$1,234` / `-$1,234`. The sign leads; the currency symbol follows it. Whole dollars: cents are noise at the magnitudes a
    modeled estimate deals in, and showing them invites the reader to believe it is precise to the penny."""
    d = _dec(v)
    if d is None:
        return missing
    n = _round(d)
    if n == 0 and d != 0:
        return _nonzero_small(d)
    return f"-${abs(n):,}" if n < 0 else f"${n:,}"
