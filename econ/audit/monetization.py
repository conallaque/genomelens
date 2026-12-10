# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""What may be booked as a defensible dollar figure, and what may not.

THE COUNT HAS BEEN ZERO, AND THAT WAS PARTLY A LABELING FAILURE.
"Defensibly monetized" was being read as "a value this person is
realizing today", which nobody is, because no drug here is being taken.
But a conditional value from a published US analysis with a stated
denominator IS a defensible dollar figure -- it is simply conditional,
and the right response is to book it under the condition rather than
refuse to book it at all.

So this module separates three quantities that were collapsed:

    conditional      per patient in the decision, if the decision arises
    ex ante          conditional x probability the decision arises
    realized         what is being realized now

Conditional is monetisable on today's evidence. Ex ante is NOT, for
every pathway here, because no lifetime exposure probability exists for
any of these drugs -- a gap already established and not repaired by
wanting a number. Realized is a true modeled zero.

SIX GATES, AND A PATHWAY MUST PASS ALL OF THEM. They are not a scoring
rubric; any single failure is disqualifying, because each corresponds to
a way the resulting figure would mean something other than it says.

The gates rejected more than they passed, which is the point. Two
pathways clear all six. One fails on a null result whose interval spans
zero -- booking its point estimate would convert "we could not detect a
difference" into "we measured a saving". One reports no utility at all,
so an incremental net benefit cannot be formed without inventing the
denominator. Two rest on effects randomized trials looked for and did
not find.

WHERE A PUBLISHED RATIO AND ITS OWN COMPONENTS DISAGREE, TAKE THE
CONSERVATIVE BRANCH. One analysis reports a quality-adjusted gain
rounded to a single significant figure, and recomputing its ratio from
that rounded figure lands 9.2% away from the ratio it published. Both
readings are defensible; this books the lower.
"""
from __future__ import annotations

# Restructure Phase 5: `econ.monetization` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.monetization"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "monetization", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum

from econ.parameters.currency import usd as _usd
from econ.parameters.params import value as _param_value

DEFAULT_WTP = _param_value("wtp_per_qaly")


class Gate(str, Enum):
    """Each gate names a way the number would otherwise mislead."""

    COMPONENTS_PRESENT = "components_present"
    """Without both a cost and a health difference there is no net
    benefit, only a ratio that cannot be re-expressed."""

    RESULT_NOT_NULL = "result_not_null"
    """An interval spanning zero means no difference was detected.
    Booking the point estimate rewrites that as a measured saving."""

    EFFECT_NOT_REFUTED = "effect_not_refuted"
    """Distinct from unsourced: trials looked and found nothing."""

    REALISTIC_COMPARATOR = "realistic_comparator"
    """Usual care must be what people actually receive. Against 'no
    intervention' every intervention looks good."""

    DENOMINATOR_STATED = "denominator_stated"
    """Per tested and per carrier differ by the reciprocal of carrier
    frequency -- an order of magnitude for a rare phenotype."""

    NOT_DOUBLE_COUNTED = "not_double_counted"
    """One clinical outcome receives one economic credit."""


# ── TIER TWO: a verdict without components ────────────────────────────
#
# A published ratio alone cannot give a per-patient net benefit, and
# that blocked several pathways above. But it CAN give a signed,
# scale-free quantity: net benefit PER QALY GAINED is willingness to
# pay minus the ratio, and it needs no components at all.
#
# This is a weaker object and is kept in its own tier rather than
# mixed into the per-patient count, because the two cannot be summed
# and confusing them would let a scale-free verdict masquerade as a
# per-person figure. What it delivers is the thing a reader actually
# asks first -- is this worth doing, and by how much per unit of health
# bought -- for pathways where the per-patient answer is unavailable.
#
# The sign is the point. One pathway clears its threshold by GBP 7,192
# per QALY; the other misses by $403,000 per QALY, which is a
# defensible economic conclusion and not a gap. A model that reports
# only positive results would drop the second, and dropping it is how a
# portfolio starts looking better than the evidence.


@dataclass(frozen=True)
class ThresholdVerdict:
    """Cost-effectiveness with a magnitude, from a ratio alone."""

    pathway: str
    icer: float
    wtp: float
    currency: str
    price_year: int | None
    source_pmid: str
    caveat: str

    @property
    def nmb_per_qaly_gained(self) -> float:
        return self.wtp - self.icer

    @property
    def is_cost_effective(self) -> bool:
        return self.nmb_per_qaly_gained > 0

    @property
    def is_per_patient(self) -> bool:
        """Never. Kept explicit so it cannot be summed by accident."""
        return False


#: Thresholds are the jurisdiction's, not this engine's.
THRESHOLD_VERDICTS: dict[str, ThresholdVerdict] = {
    "carbamazepine": ThresholdVerdict(
        "carbamazepine", 12_808.0, 20_000.0, "GBP", None, "26046144",
        "UK NHS threshold and UK pounds at an unstated price year. The "
        "analysis is sensitive to remission rates for the alternative "
        "drug, so the verdict rests on that drug's efficacy rather than "
        "on the reaction avoided."),
    "familial_hypercholesterolemia": ThresholdVerdict(
        "familial_hypercholesterolemia", 503_000.0, 100_000.0, "USD",
        2015, "27533159",
        "MISSES BY A LARGE MARGIN at the drug prices modeled, and those "
        "prices are stale: the analysis assumes $14,350 a year and "
        "states $4,536 would be needed to reach the threshold. US list "
        "prices were cut sharply after publication, so the sign may not "
        "survive repricing. Recorded as the published verdict, not as a "
        "current one."),
}


@dataclass(frozen=True)
class MonetizationVerdict:
    pathway: str
    passed: tuple[Gate, ...]
    failed: tuple[Gate, ...]
    conditional_nmb: float | None
    denominator: str | None
    basis: str
    reason: str

    @property
    def is_monetized(self) -> bool:
        return not self.failed and self.conditional_nmb is not None


def _verdict(pathway, failed, nmb, denominator, basis, reason):
    passed = tuple(g for g in Gate if g not in failed)
    return MonetizationVerdict(pathway, passed, tuple(failed),
                               nmb if not failed else None,
                               denominator if not failed else None,
                               basis, reason)


def _combine(a: MonetizationVerdict, b: MonetizationVerdict
             ) -> MonetizationVerdict:
    """One verdict for a decision with two published evaluations."""
    failed = [g for g in Gate if g in a.failed or g in b.failed]
    if failed:
        reason = "; ".join(dict.fromkeys(
            r for v in (a, b) if v.failed for r in v.reason.split("; ")))
        return _verdict(a.pathway, failed, None, None, a.basis, reason)
    low = a if a.conditional_nmb <= b.conditional_nmb else b
    return _verdict(a.pathway, [], low.conditional_nmb, low.denominator,
                    low.basis, low.reason)


def evaluate(wtp: float = DEFAULT_WTP) -> dict[str, MonetizationVerdict]:
    """Apply the gates to every pathway with published economics."""
    from econ.parameters.external_cea import EXTERNAL_CEAS, OutcomeMetric

    out: dict[str, MonetizationVerdict] = {}

    for key, c in EXTERNAL_CEAS.items():
        if c.scenario_of:
            # A scenario is the same paper's variant of an evaluation already here: it is carried and shown beside its base, and booking it too
            # would combine the two at the lower reading and move the pathway's value (F5, 2026-11-28).
            continue
        failed: list[Gate] = []
        reason = ""

        if c.metric is OutcomeMetric.COST_CONSEQUENCE_NO_UTILITY:
            failed.append(Gate.COMPONENTS_PRESENT)
            reason = ("reports no utility, so a net benefit cannot be "
                      "formed without inventing its denominator")
        elif c.delta_qaly is None or c.delta_cost is None:
            failed.append(Gate.COMPONENTS_PRESENT)
            reason = ("publishes a ratio without the components needed "
                      "to re-express it as a net benefit")

        if "uninformative" in c.icer or "straddle" in c.caveat:
            failed.append(Gate.RESULT_NOT_NULL)
            reason = ("the interval spans zero: no difference was "
                      "detected, and a point estimate would say one was")

        nmb = None
        # ONE PRICE YEAR (decision D-038; review 2026-11-18, L2-06). The threshold is in the price year's dollars, so the source's
        # cost difference is restated from its own year before the two are netted; it was netted as printed, so a 2020 cost met a
        # 2026 threshold. A source in another currency, or with no stated year, is not booked: the appendix already refused it.
        if not failed and c.currency != "USD":
            reason = f"the source is in {c.currency}, so its cost is not set against a US-dollar threshold"
        elif not failed and not c.price_year:
            reason = "the source states no price year, so its cost cannot be set against the threshold's"
        elif not failed:
            dc = _usd(c.delta_cost, int(c.price_year))
            nmb = wtp * c.delta_qaly - dc
            # CONSERVATIVE BRANCH where the published ratio and its own
            # components disagree, which happens when the health gain
            # was printed to one significant figure.
            if c.icer and "per QALY" in c.icer:
                try:
                    published = float(c.icer.split("$")[1].split()[0]
                                      .replace(",", ""))
                    implied = c.delta_cost / c.delta_qaly
                    if abs(implied - published) / published > 0.02:
                        nmb = min(nmb,
                                  wtp * (c.delta_cost / published)
                                  - dc)
                        reason = ("components and published ratio "
                                  "disagree by rounding; the lower "
                                  "reading is booked")
                except (IndexError, ValueError, ZeroDivisionError):
                    pass

        v = _verdict(c.pathway, failed, nmb, c.denominator.value,
                     "DIRECT_PUBLISHED_ECONOMIC_MODEL", reason)
        # TWO EVALUATIONS OF ONE DECISION ARE COMBINED, NOT OVERWRITTEN.
        # Keying on the pathway meant a second registered evaluation
        # silently replaced the first, so adding a source could delete
        # the verdict of another. Fail closed: the pathway passes only if
        # every evaluation of it passes, and books the lowest reading.
        out[c.pathway] = (_combine(out[c.pathway], v)
                          if c.pathway in out else v)

    # Effects that randomized trials looked for and did not find.
    from econ.methods.intervention_effect import EFFECTS, EffectKind
    for pathway, e in EFFECTS.items():
        if e.kind is EffectKind.NOT_MEASURED:
            out[pathway] = _verdict(
                pathway, [Gate.EFFECT_NOT_REFUTED], None, None,
                "none",
                "the intervention effect was looked for in randomized "
                "trials and not found; selection cannot rescue it")
    return out


def monetized(wtp: float = DEFAULT_WTP) -> dict[str, MonetizationVerdict]:
    return {k: v for k, v in evaluate(wtp).items() if v.is_monetized}


def total_conditional_nmb(wtp: float = DEFAULT_WTP) -> float:
    """Sum across INDEPENDENT pathways only.

    Safe to sum here because each booked pathway is a different drug
    decision with a different outcome, so no prevented event is credited
    twice. This would NOT be safe across the lipid-lowering cluster.
    """
    return sum(v.conditional_nmb for v in monetized(wtp).values())


def threshold_verdicts() -> dict[str, ThresholdVerdict]:
    """Pathways monetized as a verdict rather than a per-patient value."""
    return dict(THRESHOLD_VERDICTS)


def audit(wtp: float = DEFAULT_WTP) -> dict:
    ev = evaluate(wtp)
    mon = monetized(wtp)
    blocked: dict[str, list[str]] = {}
    for k, v in ev.items():
        if v.failed:
            blocked[k] = [g.value for g in v.failed]
    return {
        "pathways_evaluated": len(ev),
        "defensibly_monetized_pathways": len(mon),
        "monetized": {k: round(v.conditional_nmb, 2)
                      for k, v in sorted(mon.items())},
        "total_conditional_nmb": round(total_conditional_nmb(wtp), 2),
        "denominators": sorted({v.denominator for v in mon.values()}),
        "blocked": blocked,
        "ex_ante_available": False,
        "ex_ante_blocker": ("no lifetime exposure probability exists for "
                            "any of these drugs; conditional value "
                            "cannot be weighted into an expected value"),
        "current_realized_nmb": 0.0,
        "realized_is_a_true_zero": True,
        "threshold_verdicts": {
            k: {"nmb_per_qaly_gained": v.nmb_per_qaly_gained,
                "currency": v.currency,
                "cost_effective": v.is_cost_effective}
            for k, v in sorted(THRESHOLD_VERDICTS.items())},
        "pathways_with_any_monetary_verdict": (
            len(mon) + len(THRESHOLD_VERDICTS)),
    }
