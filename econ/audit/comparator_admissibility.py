# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Whether a published comparator may certify THIS model's number.

A REGISTRY HIT IS NOT ADMISSIBILITY. The previous rule matched a
published arm to a pathway and let it qualify whatever the pathway
reported. One branch of that lookup had a genre check and the other had
none, so a null trial and a societal-perspective twenty-week study were
both sitting ready to certify positive figures.

TWELVE DIMENSIONS, AND THEY FAIL DIFFERENTLY. Some are rebasable: a
price year, a currency, a fee schedule. Some are structural: a different
comparator, a different denominator, a different outcome definition.
Calling the second kind a rebasing is how a different model gets
presented as the same model in other units.

THE NULL CASE DESERVES ITS OWN STATUS. A study whose interval straddles
zero has not measured a difference, and it cannot certify one. It is not
weak evidence for a positive figure; it is evidence that no difference
was detected, and reporting it as support inverts what it found.

A SIGN THAT FLIPS WITH PERSPECTIVE IS NOT ONE RESULT. Where a study is
cost-saving from a healthcare perspective and cost-increasing from a
societal one, neither number can be presented as the result. Which one
is quoted is a choice, and the choice must be visible.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.comparator_admissibility` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.comparator_admissibility"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "comparator_admissibility", _sys.modules[__name__])

from dataclasses import dataclass
from enum import Enum


class Admissibility(str, Enum):
    DIRECTLY_COMPARABLE = "DIRECTLY_COMPARABLE"
    COMPARABLE_AFTER_REBASING = "COMPARABLE_AFTER_REBASING"
    PARTIALLY_COMPARABLE = "PARTIALLY_COMPARABLE"
    DIFFERENT_COMPARATOR = "DIFFERENT_COMPARATOR"
    DIFFERENT_DENOMINATOR = "DIFFERENT_DENOMINATOR"
    DIFFERENT_POPULATION = "DIFFERENT_POPULATION"
    DIFFERENT_PERSPECTIVE = "DIFFERENT_PERSPECTIVE"
    DIFFERENT_HORIZON = "DIFFERENT_HORIZON"
    NON_TRANSFERABLE = "NON_TRANSFERABLE"
    NULL_RESULT = "NULL_RESULT"
    NOT_COMPARABLE = "NOT_COMPARABLE"

    @property
    def may_promote_strongest_qualification(self) -> bool:
        """Only a direct match, or a rebasing that was actually
        validated rather than asserted."""
        return self in (Admissibility.DIRECTLY_COMPARABLE,
                        Admissibility.COMPARABLE_AFTER_REBASING)


#: Dimensions a price adjustment can fix.
REBASABLE = ("price_year", "currency", "fee_schedule", "drug_prices")
#: Dimensions it cannot. These are different models, not different units.
STRUCTURAL = ("decision_problem", "intervention", "comparator",
              "denominator", "outcome", "population", "perspective",
              "time_horizon")


@dataclass(frozen=True)
class AdmissibilityCheck:
    arm_id: str
    pathway: str
    mismatches: tuple[str, ...]
    is_null: bool
    sign_flips_by_perspective: bool
    rebasing_validated: bool
    note: str
    #: Record id in `econ.blocked_pathway_research`. One-way: a gate may
    #: cite the research that informed it; research never reads a gate.
    research_id: str = ""

    @property
    def structural_mismatches(self) -> tuple[str, ...]:
        return tuple(m for m in self.mismatches if m in STRUCTURAL)

    @property
    def rebasable_mismatches(self) -> tuple[str, ...]:
        return tuple(m for m in self.mismatches if m in REBASABLE)

    def classify(self) -> Admissibility:
        """A null result is decided first: it cannot certify anything,
        however well its population matches."""
        if self.is_null:
            return Admissibility.NULL_RESULT
        if self.sign_flips_by_perspective:
            return Admissibility.DIFFERENT_PERSPECTIVE
        structural = self.structural_mismatches
        if structural:
            first = structural[0]
            return {
                "comparator": Admissibility.DIFFERENT_COMPARATOR,
                "denominator": Admissibility.DIFFERENT_DENOMINATOR,
                "population": Admissibility.DIFFERENT_POPULATION,
                "perspective": Admissibility.DIFFERENT_PERSPECTIVE,
                "time_horizon": Admissibility.DIFFERENT_HORIZON,
            }.get(first, Admissibility.NOT_COMPARABLE)
        if self.rebasable_mismatches:
            return (Admissibility.COMPARABLE_AFTER_REBASING
                    if self.rebasing_validated
                    else Admissibility.NON_TRANSFERABLE)
        return Admissibility.DIRECTLY_COMPARABLE


CHECKS: dict[str, AdmissibilityCheck] = {
    "clopidogrel_vha": AdmissibilityCheck(
        "clopidogrel_vha", "clopidogrel",
        mismatches=("population",), is_null=False,
        sign_flips_by_perspective=False, rebasing_validated=False,
        note="US healthcare perspective and a matching decision "
             "problem, but a Veterans population with its own observed "
             "drug mix, and that mix is what determines how much "
             "de-escalation is available."),
    "thiopurine_topic": AdmissibilityCheck(
        "thiopurine_topic",
        "thiopurines_azathioprine_6_mercaptopurine",
        mismatches=("perspective", "time_horizon", "price_year",
                    "currency"),
        is_null=True, sign_flips_by_perspective=False,
        rebasing_validated=False,
        note="NULL, and that decides it before anything else. Both "
             "components straddle zero, so no difference was detected "
             "and none can be certified. It is also societal over "
             "twenty weeks against this engine's healthcare sector."),
    "tricyclic_pgx_trial": AdmissibilityCheck(
        "tricyclic_pgx_trial", "codeine_antidepressant_metabolism",
        mismatches=("perspective", "price_year", "currency"),
        is_null=True, sign_flips_by_perspective=True,
        rebasing_validated=False,
        note="NULL on health and SIGN-FLIPPING on cost: positive from "
             "the healthcare perspective and negative from the societal "
             "one at the same timepoint, because the societal arm counts "
             "productivity losses. Neither figure is the result."),
    "abacavir_schackman": AdmissibilityCheck(
        "abacavir_schackman", "abacavir",
        mismatches=("decision_problem", "drug_prices"), is_null=False,
        sign_flips_by_perspective=False, rebasing_validated=False,
        note="THE PRICE YEAR IS NO LONGER THE PROBLEM, AND FINDING IT "
             "IS WHAT REVEALED THE REAL ONE. It is 2006 USD, from Red "
             "Book 2006 and the CMS fee schedule, so the rebasable "
             "axis that used to block this arm is resolved. But the "
             "analysis states its own enabling condition -- universal "
             "testing had the lower discounted lifetime cost only 'as "
             "long as the monthly cost of abacavir-based treatment was "
             "at least $2 lower than tenofovir based treatment' -- and "
             "at published NADAC prices the abacavir backbone is now "
             "several times MORE expensive. A rebasable axis whose "
             "rebasing REVERSES the sign of the conclusion is not a "
             "unit conversion; the arm answers a decision problem that "
             "no longer obtains, which is structural. The previous note "
             "read as one lookup away from promoting. It was not.",
        research_id="abacavir.context.nadac_2026"),
    "allopurinol_park": AdmissibilityCheck(
        "allopurinol_park", "allopurinol",
        mismatches=("outcome", "population", "currency"),
        is_null=False, sign_flips_by_perspective=False,
        rebasing_validated=False,
        note="Its effectiveness measure is the probability of "
             "continuing treatment without a reaction, not a utility. "
             "A different outcome is a different model."),
    "allopurinol_jutkowitz": AdmissibilityCheck(
        "allopurinol_jutkowitz", "allopurinol",
        mismatches=("decision_problem", "drug_prices", "price_year"),
        is_null=False, sign_flips_by_perspective=False,
        rebasing_validated=False,
        note="THE SAME DECISION, A US HEALTHCARE PAYER, QALYS, A LIFETIME, "
             "AND STRATIFIED BY ANCESTRY AT SOURCE: so its population matches "
             "when, and only when, the person's ancestry names one of its "
             "three groups, which `econ/pathways/pgx/hla_b5801_strata.py` "
             "gates. It still cannot certify this engine's figure. It was "
             "built before CARES (2018) put a mortality signal on the "
             "febuxostat it switches carriers to, and before generic "
             "febuxostat cut that drug's price about twenty-nine fold from "
             "the brand price the model used, so the decision problem it "
             "solved no longer obtains as published, and the two changes "
             "work in opposite directions: neither a CPI restatement of its "
             "2016 costs nor a price swap is a unit conversion. Its tables "
             "print the inputs, so the engine derives a per-carrier value "
             "from them. The price change is in the engine's base case, "
             "labeled (today's US generic prices, CMS NADAC of 2026-11-18), "
             "with the paper's brand price carried as a named scenario; the "
             "cardiovascular harm is a named break-even and is not booked."),
    "carbamazepine_plumpton": AdmissibilityCheck(
        "carbamazepine_plumpton", "carbamazepine",
        mismatches=("population", "perspective", "currency"),
        is_null=False, sign_flips_by_perspective=False,
        rebasing_validated=False,
        note="UK health system and threshold."),
    "heterozygous_fh_kazi": AdmissibilityCheck(
        "heterozygous_fh_kazi", "familial_hypercholesterolemia",
        mismatches=("comparator", "price_year"),
        is_null=False, sign_flips_by_perspective=False,
        rebasing_validated=False,
        note="Compares adding one drug against adding another, which is "
             "a treatment-intensity question rather than a genomic one. "
             "Its prices are also superseded."),
}


def classify(arm_id: str) -> Admissibility:
    c = CHECKS.get(str(arm_id))
    return Admissibility.NOT_COMPARABLE if c is None else c.classify()


def may_promote(arm_id: str) -> bool:
    return classify(arm_id).may_promote_strongest_qualification


def audit() -> dict:
    from collections import Counter
    return {
        "arms_checked": len(CHECKS),
        "by_status": dict(Counter(c.classify().value
                                  for c in CHECKS.values())),
        "may_promote_strongest": sorted(
            a for a in CHECKS if may_promote(a)),
        "null_results": sorted(a for a, c in CHECKS.items() if c.is_null),
        "sign_flipping": sorted(a for a, c in CHECKS.items()
                                if c.sign_flips_by_perspective),
    }
