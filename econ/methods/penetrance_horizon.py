# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Convert a lifetime penetrance to the horizon a model actually prices.

THE DEFECT THIS EXISTS TO FIX. Gene anchors carry cumulative risk to a
stated age -- PALB2 35% by 70, Lynch MLH1 52% by 70 -- and the economics fed
that number in as `p_event`, documented elsewhere as "the baseline
probability of the condition OVER THE HORIZON". Those are different
quantities. Crediting a risk that accrues over four decades to a ten- or
thirty-year window claims events that cannot happen in it, and the horizon
then changes only the discount factor: cases averted stayed invariant while
the horizon moved, which is the signature of the bug.

Both errors run the same way, so the overstatement compounds: too many
events, and each discounted as though it arrived at the horizon midpoint
rather than decades out.

THE CONVERSION (audit round 6) spreads the quoted from-birth cumulative risk
as a constant hazard over the at-risk span [ONSET_AGE, to_age] and prices the
part the horizon covers from the person's age:

    p_T = 1 - (1 - p_q)^(years of the span inside the horizon / span)

It never exceeds the quoted risk. Real cancer hazards rise with age, so a
constant hazard overstates the window risk of a young carrier and understates
an older one's; both are stated as a modeling convention.

WHAT THIS MODULE REFUSES. Without BOTH the window and the person's actual
age there is no conversion, and it returns None rather than falling back to
the unconverted lifetime figure. A model default age must not produce a
person-specific risk -- the same rule `core.person_attribute` enforces --
and silently returning the lifetime number is exactly the behavior being
removed.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.penetrance_horizon` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.penetrance_horizon"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "penetrance_horizon", _sys.modules[__name__])

from dataclasses import dataclass

from econ.parameters import penetrance_table as _pt


@dataclass(frozen=True)
class PenetranceWindow:
    """The age a cumulative-risk figure is quoted to, and where that is from."""

    to_age: int | None
    source: str
    verified: bool = False


def _window_source(e) -> str:
    """The window's evidence line, from the chosen estimate: who, what, to which age, how carriers were found, how much was read."""
    pct = ", ".join(f"{k} {v:.1%}".replace(".0%", "%") for k, v in e.by_sex)
    return (f"{e.citation} (PMID {e.pmid}): {e.outcome}{f" to age {e.to_age}" if e.to_age is not None else " (no age window printed)"}, {pct} ({e.printed_interval}); {e.basis.value}. "
            f"Carriers: {e.how_carriers_were_found}. Read: {e.read}.")


#: THE WINDOWS ARE THE CHOSEN ESTIMATES' (A18, 2026-11-24). They were typed here, beside a second table of quotes, beside the
#: anchors' own figures, beside a constant in the VOI module; now one table (`econ/parameters/penetrance_table.py`) holds each
#: gene's estimate, its age and its basis, and these are read from it. A gene absent from the table, or present with
#: `to_age=None`, is NOT converted -- see `to_horizon`; the anchored genes whose penetrance no source prints are listed there with
#: the reason, and refuse here rather than assume a conventional 70 or 80.
PENETRANCE_WINDOWS: dict[str, PenetranceWindow] = {
    **{e.gene: PenetranceWindow(e.to_age, _window_source(e), verified=e.to_age is not None) for e in (_pt.chosen(g) for g in _pt.tabled_genes())},
    **{g: PenetranceWindow(None, why) for g, why in _pt.UNTABLED_REASON.items()},
}

UNCONVERTED_REASON = "PENETRANCE_WINDOW_UNKNOWN"
NO_AGE_REASON = "PERSON_AGE_NOT_OBSERVED"


def to_horizon(gene: str, penetrance: float, horizon_years: float,
               current_age: float | None) -> tuple[float | None, str]:
    """Cumulative risk over `horizon_years`, or (None, reason).

    Returns the UNCONVERTED penetrance only never: a caller that cannot
    convert gets None and must decide what to do, because substituting the
    lifetime figure is the defect.
    """
    w = PENETRANCE_WINDOWS.get(gene)
    if w is None or w.to_age is None:
        return None, UNCONVERTED_REASON
    if current_age is None:
        return None, NO_AGE_REASON
    age = float(current_age)
    if age >= float(w.to_age):
        # Past the age the figure is quoted to. The risk it describes has
        # already been run; this model has nothing to say about the years
        # beyond it, and pretending otherwise would extrapolate a curve the
        # source never published.
        return None, "PAST_PENETRANCE_WINDOW"
    # CONDITIONAL WINDOW RISK (audit round 6, 2026-09-26). The quote is a
    # cumulative risk FROM BIRTH to `to_age`. Spread it as a constant hazard
    # over the at-risk span [ONSET_AGE, to_age] and price only the part of
    # that span the horizon covers from the person's age. The previous form
    # spread the whole from-birth risk over the years left, so at 60-69 it
    # priced the full lifetime risk in ten years. This form never exceeds
    # the quoted cumulative risk.
    import math
    pts = CURVES.get(gene) or ((ONSET_AGE, 0.0), (float(w.to_age), None))
    top = pts[-1][1]
    # the curve's shape (cumulative hazard between printed points), scaled so
    # it reaches `penetrance` at to_age
    base = [(a, 0.0 if f is None and a == ONSET_AGE else
             (-math.log(1.0 - f) if f is not None else None)) for a, f in pts]
    if top is None:                       # only the quote age is printed
        base = [(ONSET_AGE, 0.0), (float(w.to_age), 1.0)]
    k = -math.log(1.0 - float(penetrance)) / base[-1][1]

    def H(x):                             # scaled cumulative hazard at age x
        x = min(max(x, base[0][0]), base[-1][0])
        for (a0, h0), (a1, h1) in zip(base, base[1:]):
            if a0 <= x <= a1:
                return k * (h0 + (h1 - h0) * (x - a0) / (a1 - a0))
        return k * base[-1][1]
    end = min(age + float(horizon_years), float(w.to_age))
    p = 1.0 - math.exp(-(H(end) - H(age)))
    return round(p, 6), w.source


#: The age the at-risk span starts (a stated modeling convention: the
#: quoted cancers are rare before 20). Earlier onset would spread the risk
#: wider and lower the window risk.
ONSET_AGE = 20.0


def quoted_penetrance(gene: str, sex: str | None) -> float | None:
    """The cumulative risk the gene's chosen estimate states, by sex where it gives one (audit round 6, F3: convert the quoted figure,
    not a different anchor number). With sex unknown, the lower of the figures it gives; None where it gives none for this sex."""
    e = _pt.chosen(gene)
    return None if e is None else e.value_for(sex)


#: Printed cumulative-risk points, (age, risk), where a source prints more
#: than the quote age; constant hazard between points. Antoniou 2014 PALB2:
#: 14% by 50, 35% by 70 (women, breast).
CURVES: dict[str, tuple] = {
    "PALB2": ((ONSET_AGE, 0.0), (50.0, 0.14), (70.0, 0.35)),
}


#: The figures the windows above quote, by sex ("both" where the source gives none), derived from the chosen estimates.
QUOTED: dict[str, dict[str, float]] = {g: dict(_pt.chosen(g).by_sex) for g in _pt.tabled_genes()}


#: Genes whose chosen figure is on a basis that already allows for how carriers were found (genotype-first or ascertainment-
#: adjusted), so no second correction may be applied to it: PALB2's was corrected twice in audit round 7 (A4). Every tabled gene is
#: on such a basis today; a gene whose chosen figure were clinic ascertained would not be in this set, and `resolve` would apply
#: the registered multiplier to it.
QUOTE_IS_UNASCERTAINED: frozenset = frozenset(g for g in _pt.tabled_genes() if _pt.chosen(g).basis.needs_no_further_correction)
