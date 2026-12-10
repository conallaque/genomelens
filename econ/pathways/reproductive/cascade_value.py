# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Family-cascade value, and one diagnostic-odyssey evaluation.

CASCADE. A verified actionable finding in the sequenced person makes their
relatives testable. The benefit accrues to the RELATIVE, not to the person
who was sequenced, so it lives in its own analysis arm with its own
beneficiary and is never added to individual-health value without both being
shown separately.

The chain has five links and every one of them can be zero:

    proband finding -> eligible relatives -> P(relative carries it)
                    -> cascade-testing uptake -> P(actionable state found)
                    -> intervention -> benefit

Link 1 is where cascade models usually cheat. "Assume 3 first-degree
relatives" is an invented family size, and the brief forbids it: a person may
have no living relatives, or twelve. `expected_reachable_relatives` is
therefore unsourced by default and the whole arm resolves to scenario-only.

Link 2 is the one link that IS sourced, and it is sourced from Mendel:
P(a first-degree relative carries an autosomal dominant variant) = 0.5.

Link 3, cascade uptake, is NOT a separate multiplicand for the FH pathway, and
sourcing one for it would be a double-count. The relatives figure now in use --
Kerr 2017's 1.33 -- has a denominator of relatives TESTED, so uptake is already
inside it. The field survives for a future pathway whose relatives count is of
ELIGIBLE relatives instead; `SETTLE_CONDITIONS` says what such a figure must
report. The two are refused together at construction.

DIAGNOSTIC ODYSSEY. Modeled here only to record the evaluation and its
result: it does not apply to the findings this pipeline actually produces. A
diagnostic odyssey is avoided workup, and an asymptomatic person has no
workup to avoid. Every finding in the synthetic fixtures is an incidental
asymptomatic one, so the counterfactual -- that a diagnostic workup would
otherwise have happened -- is false for all of them.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.cascade_value` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.cascade_value"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "cascade_value", _sys.modules[__name__])

from dataclasses import dataclass

from core.trigger_model import ProbabilityBasis, ProbabilityEstimate, UNSOURCED
from econ.qualification.value_mechanism import ValueMechanism

MENDELIAN_FIRST_DEGREE_SHARING = ProbabilityEstimate(
    0.5, ProbabilityBasis.PUBLISHED_CUMULATIVE_RISK,
    source="Mendelian inheritance: a first-degree relative of a heterozygous "
           "carrier of an autosomal dominant variant has a 0.5 prior "
           "probability of carrying it. Not an epidemiological estimate -- a "
           "consequence of segregation.",
    population="first-degree relatives", year="n/a")


@dataclass(frozen=True)
class CascadePathway:
    """Cascade testing for one actionable proband finding."""

    pathway_id: str
    gene: str
    condition: str
    economic_benefit_id: str

    kinship_probability: ProbabilityEstimate = MENDELIAN_FIRST_DEGREE_SHARING
    expected_reachable_relatives: float | None = None
    relatives_source: str = ""
    relatives_are_uptake_inclusive: bool = False
    """Whether the relatives count already has uptake inside it.

    A property of the CITATION, not a modeling switch. A program that
    reports "relatives tested per index case" has already applied uptake in
    its own numerator; a figure counting relatives *eligible* or *invited* has
    not. Multiplying the first kind by `cascade_uptake` discounts twice, so the
    two are refused together in `__post_init__` rather than merely left unused
    -- otherwise someone sources uptake later, sets it in good faith, and the
    chain quietly halves itself.
    """
    cascade_uptake: ProbabilityEstimate = UNSOURCED
    probability_actionable_if_carrier: ProbabilityEstimate = UNSOURCED

    value_per_actionable_relative: float | None = None
    value_source: str = ""
    discount_rate: float = 0.03
    expected_years_to_cascade: float = 2.0

    beneficiary: str = "relative"
    mechanism: ValueMechanism = ValueMechanism.FAMILY_CASCADE
    notes: str = ""

    def __post_init__(self):
        if self.beneficiary == "individual":
            raise ValueError(
                "cascade value accrues to a RELATIVE. Declaring the "
                "sequenced individual as beneficiary would let it be "
                "aggregated into individual-health value.")
        if self.relatives_are_uptake_inclusive and self.cascade_uptake.is_usable:
            raise ValueError(
                f"{self.pathway_id}: expected_reachable_relatives is declared "
                "uptake-inclusive AND a cascade_uptake is set. The relatives "
                "figure already counts only those who completed testing, so "
                "multiplying by uptake again discounts the arm twice. Supply "
                "one or the other: an uptake-inclusive count with no uptake "
                "term, or a count of ELIGIBLE relatives with an uptake "
                "probability whose denominator is relatives invited.")

    #: What would settle each link, stated at the standard the HFE entry
    #: sets: not "unsourced", but the specific measurement that would end
    #: the refusal, and for one link why no measurement can.
    SETTLE_CONDITIONS = {
        "expected number of reachable relatives": (
            "NOT A POPULATION PARAMETER, and this is the one link research "
            "cannot close. The quantity is how many first-degree relatives "
            "THIS person has and could actually reach -- a fact about one "
            "family, not a rate. A national mean sibship size would "
            "substitute a distribution for an individual and would be "
            "wrong in a specific direction for every person it is applied "
            "to. It is settled by the person supplying a family structure, "
            "or it is not settled."),
        "cascade-testing uptake": (
            "The proportion of identified at-risk first-degree relatives "
            "who complete testing in a stated cascade program, with the "
            "denominator defined as relatives INVITED rather than "
            "relatives tested. Published familial hypercholesterolemia "
            "cascade programs report this; the figure must name its "
            "country and contact model, because programs that contact "
            "relatives directly and programs that rely on the proband to "
            "do so are not comparable."),
        "P(actionable state | relative carries the variant)": (
            "Penetrance of the actionable phenotype in genotype-positive "
            "relatives ascertained by cascade rather than by presentation. "
            "Ascertainment is the whole difficulty: relatives found by "
            "cascade are systematically less affected than probands, so a "
            "clinic-series penetrance overstates it."),
        "value per actionable relative": (
            "The incremental net monetary benefit of earlier management in "
            "an identified relative versus the care they would have "
            "received anyway -- an INCREMENTAL quantity against usual "
            "care, not the gross value of treating the condition."),
    }

    @property
    def unresolved_links(self) -> tuple[str, ...]:
        out = []
        if self.expected_reachable_relatives is None:
            # RENDERED ON A CONSUMER PAGE. Keep the prose typographic:
            # tests/unit/test_econ_report.py forbids ASCII double hyphens
            # in anything a reader sees, and it is right to.
            out.append("expected number of reachable relatives (a family "
                       "size may not be invented; this link is closed by "
                       "the person supplying a family structure, not by "
                       "research)")
        if not (self.cascade_uptake.is_usable
                or self.relatives_are_uptake_inclusive):
            out.append("cascade-testing uptake")
        if not self.probability_actionable_if_carrier.is_usable:
            out.append("P(actionable state | relative carries the variant)")
        if self.value_per_actionable_relative is None:
            out.append("value per actionable relative")
        return tuple(out)

    @property
    def discount_factor(self) -> float:
        return 1.0 / ((1.0 + self.discount_rate) ** self.expected_years_to_cascade)

    @property
    def expected_value(self) -> float | None:
        """None while any link is unsourced. Deliberately not partial."""
        if self.unresolved_links:
            return None
        # No uptake multiplicand when the relatives count already contains it.
        uptake = (1.0 if self.relatives_are_uptake_inclusive
                  else self.cascade_uptake.value)
        return round(self.expected_reachable_relatives
                     * self.kinship_probability.value
                     * uptake
                     * self.probability_actionable_if_carrier.value
                     * self.value_per_actionable_relative
                     * self.discount_factor, 2)

    def scenario_range(self, relatives=(1.0, 4.0), uptake=None
                       ) -> tuple[float, float] | None:
        """Bounds under declared family-size and uptake assumptions.

        Explicitly a SCENARIO: both bounds are stipulated, not sourced. The
        relative range spans one reachable relative to four, and the uptake
        range spans a low and a high value that cascade programs have been
        reported to achieve -- neither citable from here.

        The uptake range defaults to unity for an uptake-inclusive relatives
        count. The same double-count `__post_init__` refuses would otherwise
        reappear here wearing different clothes, because this path applies an
        uptake range whether or not `cascade_uptake` was ever set.
        """
        if uptake is None:
            uptake = ((1.0, 1.0) if self.relatives_are_uptake_inclusive
                      else (0.15, 0.70))
        elif self.relatives_are_uptake_inclusive and tuple(uptake) != (1.0, 1.0):
            raise ValueError(
                f"{self.pathway_id}: an uptake range {tuple(uptake)!r} was "
                "supplied for a pathway whose relatives count already "
                "includes uptake; this would discount the arm twice.")
        if (self.value_per_actionable_relative is None
                or not self.probability_actionable_if_carrier.is_usable):
            return None
        base = (self.kinship_probability.value
                * self.probability_actionable_if_carrier.value
                * self.value_per_actionable_relative
                * self.discount_factor)
        return (round(relatives[0] * uptake[0] * base, 2),
                round(relatives[1] * uptake[1] * base, 2))


APOB_FH_CASCADE = CascadePathway(
    "cascade:apob:familial_hypercholesterolemia", "APOB",
    "Familial hypercholesterolemia",
    economic_benefit_id="benefit:cascade:fh_relative_identification",
    # SOURCED, and the refusal above was vindicated by the number.
    #
    # Kerr 2017 (PMID 28387827) measured an FH cascade program directly:
    # 1.33 tested relatives per mutation-positive index case (0.31 per
    # tested index case including negatives), against NICE's PROJECTED 3.2.
    # Defaulting to the guideline figure -- the obvious thing to do -- would
    # have overstated this arm by about 2.4x, which is exactly what the
    # original comment predicted would happen.
    #
    # This is the observed count of relatives who present for testing, not
    # the number who are eligible and not the number who carry the variant.
    # It is the quantity the economics need, because an untested relative
    # generates no cost and no benefit.
    #
    # No interval: the source reports a program mean, not a distribution.
    expected_reachable_relatives=1.33,
    # Kerr's denominator is relatives TESTED, so uptake is already inside this
    # number. Verified against the abstract: "For each mutation-positive index
    # case, 1.33 relatives were tested." The paper reports no separate uptake
    # proportion, and it does not need to -- applying one here would discount
    # the arm a second time.
    relatives_are_uptake_inclusive=True,
    relatives_source="Kerr 2017 (PMID 28387827), FH cascade program: 1.33 "
                     "tested relatives per mutation-positive index case; "
                     "0.31 per tested index case. Price year not applicable "
                     "-- this is a count, not a monetary figure. Contrast "
                     "NICE's projected 3.2, which would overstate the arm "
                     "2.4x.",
    cascade_uptake=UNSOURCED,
    probability_actionable_if_carrier=UNSOURCED,
    value_per_actionable_relative=None,
    notes="FH is the strongest cascade candidate in this repository: "
          "autosomal dominant, high penetrance, a cheap effective "
          "intervention, and a lipid panel confirms expression. Its benefit "
          "id is SEPARATE from `benefit:lipid:ldl_lowering_management` -- "
          "the proband's own statin decision and a relative's identification "
          "are different benefits with different beneficiaries.\n\n"
          "WHAT THE LITERATURE SETTLED, 2026-09-22, AND WHAT IT DID NOT.\n\n"
          "(1) ELIGIBILITY IS STEEPLY STRUCTURED, and a model that values "
          "every reachable relative alike would overstate badly. "
          "PMID:34485965 (Am J Prev Cardiol 2021) simulates US FH cascade "
          "genetic testing across multi-generation family trees, 2018 USD, "
          "3% discount, and finds it cost-effective (<$50,000 per life-year "
          "gained) for FIRST-degree relatives only when started before age "
          "40; for SECOND-degree relatives only at an age threshold of 10, "
          "not 15 or higher; and in MORE DISTANT RELATIVES 'not beneficial "
          "or cost-effective' at any threshold. The 1.33 reachable relatives "
          "above is a COUNT and carries no degree or age structure, so it "
          "must not be multiplied by a flat per-relative value.\n\n"
          "(2) THE COUNTERFACTUAL IS THE BINDING PROBLEM, and it points "
          "DOWN. This engine measures value over and above the care that "
          "would have happened anyway. For FH that care is not nothing -- it "
          "is lipid-based cascade screening, which is cheap and already "
          "standard. PMID:39327612 (Glob Health Res Policy 2024), "
          "synthesizing 19 economic evaluations, reports cascade screening "
          "at $49,630/QALY against no screening, but records a US study "
          "comparing cascade on GENETIC ascertainment against the standard "
          "of care of cascade with LIPID testing at $519,813/QALY. The "
          "genomic increment over a lipid panel is an order of magnitude "
          "worse value than cascade screening as a whole. Quoting the "
          "$49,630 figure here would be answering a different question than "
          "this engine asks.\n\n"
          "(3) STILL UNSOURCED, deliberately. P(actionable | carrier) and "
          "value per actionable relative remain None. The papers above give "
          "ICERs and eligibility boundaries, not a per-relative dollar "
          "value, and an ICER is not a value -- deriving one would need a "
          "WTP this engine does not assert on the reader's behalf. WHAT "
          "WOULD SETTLE IT: a per-relative net monetary benefit for "
          "GENETICALLY ascertained first-degree relatives against a "
          "lipid-cascade comparator, in a stated year.")

CASCADE_PATHWAYS = {c.pathway_id: c for c in (APOB_FH_CASCADE,)}


@dataclass(frozen=True)
class DiagnosticOdysseyEvaluation:
    """Whether avoided-workup value applies to a finding. Usually not."""

    finding_id: str
    symptomatic: bool
    presenting_problem: str = ""
    workup_would_have_occurred: bool = False
    avoided_visits: int | None = None
    avoided_cost: float | None = None

    @property
    def applies(self) -> bool:
        return self.symptomatic and self.workup_would_have_occurred

    @property
    def reason(self) -> str:
        if not self.symptomatic:
            return ("asymptomatic: there is no diagnostic workup to avoid, "
                    "so a finding made by screening creates no odyssey value "
                    "however serious the finding is")
        if not self.workup_would_have_occurred:
            return ("symptomatic, but the presenting problem would not have "
                    "led to a workup this finding shortcuts")
        return ""

    @property
    def expected_value(self) -> float | None:
        if not self.applies or self.avoided_cost is None:
            return None
        return self.avoided_cost


def evaluate_odyssey_for_carrier_panel() -> list[DiagnosticOdysseyEvaluation]:
    """The evaluation Phase 38 asks for, over what this pipeline produces.

    Result: it does not apply. Every finding the synthetic carrier fixture
    generates is an incidental asymptomatic genotype, and
    `ClinicalUseContext.symptomatic` defaults to UNKNOWN rather than YES --
    so the counterfactual that a workup was going to happen anyway is never
    established. That is the correct outcome, not a gap: the alternative
    would be handing every incidental variant a generic avoided-workup
    benefit, which is the exact abuse the mechanism has to be protected
    from.
    """
    return [
        DiagnosticOdysseyEvaluation("small:HFE:p.C282Y", symptomatic=False),
        DiagnosticOdysseyEvaluation("small:APOB:p.R3527Q", symptomatic=False),
        DiagnosticOdysseyEvaluation("pgx:CYP2C19", symptomatic=False),
    ]
