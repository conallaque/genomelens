# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HFE hereditary hemochromatosis, rebuilt as a genotype -> biochemistry ->
disease ladder rather than one penetrance number.

WHAT WAS WRONG WITH THE PREVIOUS MODEL. It used a single probability, 0.25,
as though "has the genotype", "has raised iron indices" and "has organ
damage" were the same event. They are three different events with three
different probabilities, and collapsing them is what let a genotype-only
finding book a treatment benefit:

    0.25 x 0.30 x 0.65 x $40,000

Every term in that product had a problem. The 0.30 relative risk reduction
was generic (`actionable_rrr`, tier=assumption) when this repository already
carries `actionable_rrr_iron_overload` = 0.70, derived from Niederau's
long-term survival cohort and specific to phlebotomy started before cirrhosis
or diabetes. The 0.65 adherence term was borrowed from breast, cervical and
colorectal cancer screening uptake. And the 0.25 was doing the work of all
three penetrances at once.

WHAT THIS MODEL DOES INSTEAD.

  genotype       -> C282Y/C282Y, established by sequencing. Not a
                    probability at all once identity is verified.
  biochemical    -> P(raised ferritin AND transferrin saturation | genotype).
                    A MEASURABLE quantity: where iron studies exist this
                    probability is replaced by an observation, which is the
                    single largest uncertainty reduction bloodwork offers
                    this pathway.
  clinical       -> P(organ involvement | biochemical expression). Distinct
                    again, and the one this repository cannot source.

WHY THERE IS STILL NO POINT ESTIMATE. Two parameters are missing and neither
can be invented:

  * biochemical penetrance -- no in-repo source separates it from clinical
    penetrance. The one figure available ("~25-60% develop iron overload
    symptoms") is a blend of both.
  * clinical penetrance given biochemical expression -- likewise absent.

So `point_estimate()` returns None and `scenario_range()` returns a range
built from the sourced parameters' own published intervals. Per the governing
brief: if no defensible replacement exists, the pathway stays scenario-only.
A range that honestly spans an order of magnitude is worth more than a point
estimate that hides which term is guesswork.

ONE DELIBERATE OMISSION. There is no separate adherence multiplier.
`actionable_rrr_iron_overload` is derived from OBSERVED long-term survival in
treated patients, so it is an effectiveness estimate that already embeds
whatever adherence that cohort achieved. Multiplying it by a further
adherence term would discount the same behavior twice. This RAISES the figure
relative to the old chain and is stated here rather than buried.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.hfe_iron_pathways` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.hfe_iron_pathways"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "hfe_iron_pathways", _sys.modules[__name__])

from dataclasses import dataclass, field

from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from core.genome_phenotype import HFE_IRON
from econ.qualification.gateway import ContextRequirement, PathwaySpec
from econ.methods.incremental_information import IncrementalInformationRole
from econ.pathways.pathway import EconArm
from econ.qualification.value_mechanism import ValueMechanism
from econ.parameters.params import value as _param_value

WTP_PER_QALY = _param_value("wtp_per_qaly")
DISCOUNT_RATE = _param_value("discount_rate")
"""Both published, from `econ.params`: `wtp_per_qaly` and `discount_rate`
(Second Panel reference case)."""


@dataclass(frozen=True)
class Penetrance:
    """One probability, with whether it is sourced kept separate from its
    value -- so an unsourced number cannot silently behave like a sourced
    one."""

    name: str
    value: float | None
    source: str
    is_sourced: bool = False
    low: float | None = None
    high: float | None = None
    observed: bool = False
    """True when this is no longer a probability because it was measured.
    Confirmed iron studies do exactly this to biochemical penetrance."""

    @property
    def usable(self) -> bool:
        return self.value is not None and (self.is_sourced or self.observed)


@dataclass(frozen=True)
class PenetranceLadder:
    """Genotype -> biochemical expression -> clinical disease."""

    biochemical: Penetrance
    clinical_given_biochemical: Penetrance

    #: A direct measurement of P(disease | genotype), used when the ladder's
    #: own rungs are unsourced. Set below, once the Penetrance exists.
    direct: "Penetrance | None" = None

    @property
    def clinical_absolute(self) -> float | None:
        """P(organ involvement | genotype).

        The product when both rungs exist; otherwise None. The direct
        endpoint is NOT substituted here -- it carries no point value,
        because sex determines it. Callers that know sex use
        `clinical_absolute_for_sex`; callers that do not read
        `direct_range`.
        """
        if not (self.biochemical.usable
                and self.clinical_given_biochemical.usable):
            return None
        return (self.biochemical.value
                * self.clinical_given_biochemical.value)

    @property
    def direct_range(self) -> tuple[float, float] | None:
        """The sourced interval for P(disease | genotype), or None."""
        d = self.direct
        if d is None or not d.is_sourced or d.low is None or d.high is None:
            return None
        return (d.low, d.high)

    @property
    def unresolved(self) -> tuple[str, ...]:
        return tuple(p.name for p in
                     (self.biochemical, self.clinical_given_biochemical)
                     if not p.usable)


# ── the ladder as this repository can currently source it ─────────────────
BIOCHEMICAL_PENETRANCE = Penetrance(
    "biochemical penetrance: P(raised ferritin and transferrin saturation | "
    "C282Y/C282Y)",
    value=None,
    source="UNSOURCED. `pgx/interactions.py` gives '~25-60% of homozygotes "
           "develop iron overload symptoms', which blends biochemical and "
           "clinical expression into one figure and cannot be split without "
           "a source that reports them separately.",
    is_sourced=False, low=0.25, high=0.60)

CLINICAL_PENETRANCE = Penetrance(
    "clinical penetrance: P(organ involvement | biochemical expression)",
    value=None,
    source="UNSOURCED. `econ.params.coi_iron_overload` notes that 'most "
           "C282Y homozygotes never express', which constrains this "
           "probability to be well under 1.0 but does not give its value.",
    is_sourced=False)

# ── the combined endpoint, measured directly ──────────────────────────────
# THIS IS NOT THE DECOMPOSITION. The two rungs above stay unsourced and the
# ladder still cannot be climbed a rung at a time. What follows is a
# DIFFERENT measurement of the quantity the ladder was being climbed to
# reach: P(iron-overload-related disease | C282Y/C282Y), reported as a single
# observed endpoint rather than as a product.
#
# Consuming it is legitimate; multiplying a biochemical figure from one
# cohort by a clinical figure from another would not be, because the product
# would be a number no study measured.
#
# Allen KJ et al., "Iron-overload-related disease in HFE hereditary
# hemochromatosis", N Engl J Med 2008;358(3):221-230. PMID 18199861,
# doi:10.1056/NEJMoa073286. HealthIron: >31,000 participants in Melbourne,
# Australia, followed approximately 12 years; 203 C282Y homozygotes.
# Iron-overload-related disease developed in 28.4% of male and 1.2% of
# female C282Y homozygotes.
#
# The endpoint is documented iron overload PLUS one or more of cirrhosis,
# liver fibrosis, hepatocellular carcinoma, elevated aminotransferases,
# physician-diagnosed symptomatic hemochromatosis, or second/third
# metacarpophalangeal arthropathy. That composite is what management is
# meant to prevent, which is why it is the right endpoint for this model.
#
# SEX IS THE DOMINANT TERM, by a factor of 24. A person-independent
# reference case does not know sex, so it carries the interval and refuses
# to collapse it. Collapsing to a midpoint would describe nobody: no one is
# 15% likely to express, some are 28.4% and some are 1.2%.
CLINICAL_ABSOLUTE_DIRECT = Penetrance(
    "combined penetrance: P(iron-overload-related disease | C282Y/C282Y), "
    "measured as one endpoint",
    value=None,
    source="Allen KJ et al., N Engl J Med 2008;358(3):221-230, PMID "
           "18199861 (HealthIron, Melbourne; >31,000 participants followed "
           "~12 years; 203 C282Y homozygotes). Iron-overload-related "
           "disease in 28.4% of men and 1.2% of women. No point value is "
           "carried because sex determines the answer and this reference "
           "case does not know it.",
    is_sourced=True, low=0.012, high=0.284)

#: Sex-specific values, for a caller that knows the person's sex. Keyed by
#: the same lowercase labels `core.genome_phenotype` uses.
CLINICAL_ABSOLUTE_BY_SEX = {"male": 0.284, "female": 0.012}


def clinical_absolute_for_sex(sex: str | None) -> float | None:
    """P(iron-overload-related disease | C282Y/C282Y) for a known sex.

    Returns None for an unknown sex rather than a pooled figure. Pooling
    across a 24-fold difference produces a number that describes neither
    group, and the direction of the error depends on a fact the caller
    already has or does not have -- it is not a modeling choice.
    """
    if sex is None:
        return None
    return CLINICAL_ABSOLUTE_BY_SEX.get(str(sex).strip().lower())


HFE_LADDER = PenetranceLadder(BIOCHEMICAL_PENETRANCE, CLINICAL_PENETRANCE,
                              direct=CLINICAL_ABSOLUTE_DIRECT)


# ── iron surveillance, built up from unit costs ───────────────────────────
# THE MODULE PREVIOUSLY SAID THIS COULD NOT BE DONE: "there is no per-test
# ferritin or transferrin-saturation price in this repository, so annual
# monitoring cannot be built up from unit costs." That was true of the
# repository, not of the source it already cites. The same West Virginia
# fee-schedule file that `econ.attribution_model` CLFS_2025 is derived from
# carries all three tests.
#
# Medicare Clinical Laboratory Fee Schedule amounts, DERIVED rather than
# read: each is the West Virginia BMS Medicaid rate (Clinical Lab Fee Schedule
# effective 04/01/25-03/31/26, column "WV Rate", re-read 2026-10-11) divided
# by 0.90, because WV pays 90% of Medicare. The WV file has no Medicare
# column; see econ.attribution_model for the evidence of the 90% rule.
#
#            WV rate   / 0.90
#     82728  12.27  ->  13.63   Assay of ferritin
#     83540   5.82  ->   6.47   Assay of iron
#     83550   7.87  ->   8.74   Iron binding test
#
# Rounded to the cent, so each can be off by +/-$0.01.
#
# Transferrin saturation is not a billed test. It is a ratio computed from
# serum iron and total iron-binding capacity, so the pair 83540 + 83550 is
# what an order for transferrin saturation actually costs.
IRON_PANEL_CLFS_2025 = {
    "82728": (13.63, "Assay of ferritin"),
    "83540": (6.47, "Assay of iron"),
    "83550": (8.74, "Iron binding test (TIBC)"),
}
IRON_PANEL_CLFS_SOURCE = (
    "Medicare Clinical Laboratory Fee Schedule national amounts, DERIVED "
    "rather than read: the West Virginia BMS Medicaid rate (Clinical Lab Fee "
    "Schedule effective 04/01/2025-03/31/2026, its only rate column, 'WV "
    "Rate') divided by 0.90, because WV pays 90% of Medicare: ferritin 82728 "
    "$12.27, iron 83540 $5.82, TIBC 83550 $7.87. Rounded to the cent, so "
    "+/-$0.01. Not locality-specific, not retail. Same file as "
    "econ.attribution_model.CLFS_SOURCE.")

#: One annual surveillance episode: ferritin plus the two tests a transferrin
#: saturation is computed from.
IRON_SURVEILLANCE_LAB_COST = round(
    sum(v[0] for v in IRON_PANEL_CLFS_2025.values()), 2)

IRON_SURVEILLANCE_COST_IS_LOWER_BOUND = True
IRON_SURVEILLANCE_COST_NOTE = (
    "LABORATORY COMPONENT ONLY, and therefore a LOWER BOUND on the cost of "
    "surveillance. It excludes the clinician encounter that orders and acts "
    "on the result, phlebotomy for the draw, and any imaging. The direction "
    "matters: this figure sits on the COST side of the surveillance arm, so "
    "understating it OVERSTATES net monetary benefit. It is used as a floor "
    "and labeled as one, not as an estimate of the true cost.")


# ── induction course length ───────────────────────────────────────────────
# I PREVIOUSLY RECORDED THAT THIS DOES NOT EXIST AS A POPULATION PARAMETER.
# That was wrong, and the way it was wrong matters: a failed search became a
# stated negative. Guidance does give a stopping RULE rather than a count,
# which is true and was the basis for the claim -- but a 196-patient cohort
# reporting the count directly was there to be found, and I concluded from
# not finding it that it was not there.
#
# Mousavi SA, Mahmood F, Aandahl A, Knutsen TR, Llohn AH. BioMed Research
# International 2015;2015:241784. PMID 26380265. Akershus University
# Hospital, Norway, 1996-2013. 196 C282Y homozygotes (124 male, 72 female).
# Endpoint serum ferritin < 50 ug/L. Verified at the primary source.
#
#     males,   baseline SF < 1000 ug/L  (n=85)   16.0 +/- 6.8 phlebotomies
#     males,   baseline SF > 1000 ug/L  (n=39)   34.0 +/- 19.4
#     females, baseline SF < 1000 ug/L  (n=61)   12.3 +/- 6.3
#     females, baseline SF > 1000 ug/L  (n=11)   32.7 +/- 14.7
#
# THE SUB-1000 STRATA ARE THE RIGHT ONES for this model, which prices
# management from biochemical expression rather than from advanced overload.
# Alcohol abuse, cirrhosis and prior blood donors were excluded, which
# matches this module's treated-before-cirrhosis framing.
#
# THREE CAVEATS TRAVEL WITH IT. Norway, not the US. The paper does not state
# referral source, so whether these patients were screen-detected,
# symptomatic or found by family cascade is unreported and the ascertainment
# is unverified -- a symptomatic series would need more phlebotomies than a
# screen-detected one. And the sex split is large enough that a pooled
# figure would describe neither group, the same problem the penetrance
# interval has.
INDUCTION_PHLEBOTOMIES = {
    ("male", "under_1000"): (16.0, 6.8, 85),
    ("male", "over_1000"): (34.0, 19.4, 39),
    ("female", "under_1000"): (12.3, 6.3, 61),
    ("female", "over_1000"): (32.7, 14.7, 11),
}
INDUCTION_PHLEBOTOMIES_SOURCE = (
    "Mousavi SA et al., BioMed Res Int 2015;2015:241784, PMID 26380265. "
    "n=196 HFE C282Y homozygotes, Norway 1996-2013, endpoint SF < 50 ug/L. "
    "Cirrhosis, alcohol abuse and prior blood donation excluded; referral "
    "source not reported, so ascertainment is unverified.")


def induction_course(sex: str | None, baseline_ferritin: float | None
                     ) -> tuple[float, str] | None:
    """Mean phlebotomies to iron depletion, or None when unresolvable.

    Needs BOTH sex and a baseline ferritin. Neither can be defaulted: sex
    moves the count by about a third and the ferritin stratum moves it by a
    factor of two, so a pooled figure would describe nobody -- the same
    reason the penetrance interval refuses to collapse.
    """
    if sex is None or baseline_ferritin is None:
        return None
    key = (str(sex).strip().lower(),
           "over_1000" if baseline_ferritin > 1000 else "under_1000")
    row = INDUCTION_PHLEBOTOMIES.get(key)
    if row is None:
        return None
    return row[0], INDUCTION_PHLEBOTOMIES_SOURCE


@dataclass(frozen=True)
class HfeIronModel:
    """The management decision, costed. One model, two arms."""

    ladder: PenetranceLadder = HFE_LADDER

    # ── sourced parameters ────────────────────────────────────────────────
    rrr: float = 0.70
    rrr_low: float = 0.40
    rrr_high: float = 0.90
    rrr_source: str = (
        "econ.params.actionable_rrr_iron_overload, tier=derived, Niederau C "
        "et al., Gastroenterology 1996;110:1107-19 (PMID:8613000): survival "
        "in non-cirrhotic, non-diabetic patients treated by phlebotomy was "
        "indistinguishable from expected. CONDITION-SPECIFIC, and it "
        "replaces the generic 0.30 the previous model used.")
    rrr_is_sourced: bool = True

    complication_cost: float = 40_000.0
    complication_cost_low: float = 10_000.0
    complication_cost_high: float = 120_000.0
    complication_cost_source: str = (
        "econ.params.coi_iron_overload, tier=derived, Adams PC et al., "
        "N Engl J Med 2005 (PMID:15858186)")

    qaly_loss: float = 1.0
    qaly_loss_low: float = 0.2
    qaly_loss_high: float = 3.0
    qaly_loss_source: str = (
        "econ.params.qaly_loss_iron_overload, tier=derived, Sullivan PW & "
        "Ghushchyan V, Med Decis Making 2006 (PMID:16855125)")

    # ── surveillance and treatment costs ──────────────────────────────────
    surveillance_cost: float = IRON_SURVEILLANCE_LAB_COST
    """Annual iron-surveillance laboratory cost, derived CLFS build-up.

    Was 200.0, a generic cost-of-acting anchor carried over from an
    unrelated pathway. A floor that is measured beats a round number
    that is not, PROVIDED the floor is labeled -- see
    `surveillance_cost_is_lower_bound`.
    """
    surveillance_cost_source: str = (
        "Lab cost, derived (WV Medicaid rate / 0.90): ferritin 82728 + "
        "iron 83540 + TIBC 83550 = $28.84 per annual episode. Unit costs "
        "$13.63 + $6.47 + $8.74, Medicare CLFS amounts not read from a "
        "Medicare column. See IRON_PANEL_CLFS_SOURCE. "
        "This REPLACES the generic cost-of-acting anchor previously used, "
        "which was not a costed iron-surveillance schedule at all. It is a "
        "LOWER BOUND -- laboratory only, no clinician encounter -- and "
        "sits on the cost side, so it is used as a floor and labeled as "
        "one.")
    surveillance_cost_is_sourced: bool = True
    surveillance_cost_is_lower_bound: bool = True

    phlebotomy_cost: float | None = 98.20
    phlebotomy_cost_year: int = 2026
    phlebotomy_cost_source: str = (
        "SOURCED (2026-12-03, the coordinator's ruling that everything has a cost and the source is printed): the Medicare Physician Fee Schedule "
        "national payment amount for therapeutic phlebotomy, CPT 99195, calendar year 2026, July release (PPRRVU2026_Jul_nonQPP, released 2026-06-30): "
        "2.94 total relative value units at the conversion factor 33.4009 = $98.20 per session, in 2026 dollars. Read from the CMS file itself, "
        "never from a fee aggregator (one quotes $87.01 for 2025, a different year and a different source, and is not used).\n\n"
        "WHAT IT IS AND IS NOT. A per-session unit price. The course length is a separate sourced quantity (INDUCTION_PHLEBOTOMIES, Mousavi 2015, PMID "
        "26380265: units to iron depletion in 196 C282Y homozygotes, by sex and baseline ferritin), so a course is a count times this price, and the "
        "count is conditional on confirmed iron overload. The national amount is not a payer's negotiated rate and not a patient's charge.")

    adherence: float | None = None
    adherence_note: str = (
        "DELIBERATELY ABSENT. The previous model multiplied by 0.65, sourced "
        "to cancer-screening uptake. It is not replaced by another number "
        "because `actionable_rrr_iron_overload` is derived from observed "
        "survival in treated patients and therefore already reflects real "
        "adherence; a second multiplier would discount it twice.")

    horizon_years: float = 30.0
    discount_rate: float = DISCOUNT_RATE

    @property
    def discount_factor(self) -> float:
        """Mid-horizon discounting. Iron overload expresses over decades, so
        valuing avoided complications at today's price overstates them."""
        return 1.0 / ((1.0 + self.discount_rate) ** (self.horizon_years / 2))

    @property
    def unresolved_parameters(self) -> tuple[str, ...]:
        """What still cannot be sourced.

        The ladder's two rungs are reported as unresolved ONLY when no
        direct measurement of the combined endpoint exists. When one does,
        the decomposition is still unknown -- but the quantity the model
        needs is not, and listing it as a blocker would misdescribe the
        state of the evidence. The distinction is kept visible rather than
        silently collapsed: see `penetrance_state`.
        """
        out: list[str] = []
        if self.ladder.direct_range is None:
            out.extend(self.ladder.unresolved)
        if self.phlebotomy_cost is None:
            out.append("therapeutic phlebotomy cost")
        if not self.surveillance_cost_is_sourced:
            out.append("iron-surveillance cost (generic anchor in use)")
        return tuple(out)

    @property
    def penetrance_state(self) -> dict:
        """How the penetrance question stands, without flattening it.

        Three different things are true at once and a single boolean would
        lose two of them: the rung-by-rung decomposition is unsourced; the
        combined endpoint is sourced; and the combined endpoint has no
        point value because sex moves it by a factor of 24.
        """
        return {
            "decomposition_sourced": self.ladder.clinical_absolute is not None,
            "decomposition_unresolved": self.ladder.unresolved,
            "combined_endpoint_sourced": self.ladder.direct_range is not None,
            "combined_endpoint_range": self.ladder.direct_range,
            "combined_endpoint_point": None,
            "why_no_point": (
                "Sex determines the answer -- 28.4% of male and 1.2% of "
                "female C282Y homozygotes developed iron-overload-related "
                "disease (Allen 2008, PMID 18199861). A person-independent "
                "reference case does not know sex. A midpoint would "
                "describe nobody."),
        }

    def _nmb(self, p_clinical: float, rrr: float, cost: float,
             qaly: float) -> float:
        """NMB of surveillance-directed management vs no genotype-directed
        surveillance, at one set of parameter values."""
        df = self.discount_factor
        avoided_cost = p_clinical * cost * rrr * df
        avoided_qaly = p_clinical * qaly * rrr * df
        return (avoided_cost + WTP_PER_QALY * avoided_qaly
                - self.surveillance_cost)

    def point_estimate(self) -> float | None:
        """None while any required probability is unsourced.

        Not zero. Zero would say the pathway is worthless; None says the
        model is incomplete, and those must not print the same.
        """
        p = self.ladder.clinical_absolute
        if p is None:
            return None
        return round(self._nmb(p, self.rrr, self.complication_cost,
                               self.qaly_loss), 2)

    def scenario_range(self) -> tuple[float, float]:
        """Low and high NMB across the sourced parameters' own intervals.

        The probability term uses the 25-60% blended range as a STAND-IN for
        the product of the two penetrances -- which is an overestimate at the
        low end and an underestimate at the high end, and is why this is a
        scenario range and not a confidence interval.
        """
        lo_p = (BIOCHEMICAL_PENETRANCE.low or 0.25) * 0.25
        hi_p = (BIOCHEMICAL_PENETRANCE.high or 0.60) * 1.0
        low = self._nmb(lo_p, self.rrr_low, self.complication_cost_low,
                        self.qaly_loss_low)
        high = self._nmb(hi_p, self.rrr_high, self.complication_cost_high,
                         self.qaly_loss_high)
        return (round(low, 2), round(high, 2))

    def observed_expression_range(self) -> tuple[float, float]:
        """The range once iron studies CONFIRM biochemical expression.

        Biochemical penetrance is then 1.0 by observation, so only clinical
        penetrance remains probabilistic. This is the legitimate uncertainty
        reduction bloodwork buys -- and note it narrows the range rather than
        raising a booked figure.
        """
        low = self._nmb(0.25, self.rrr_low, self.complication_cost_low,
                        self.qaly_loss_low)
        high = self._nmb(1.0, self.rrr_high, self.complication_cost_high,
                         self.qaly_loss_high)
        return (round(low, 2), round(high, 2))


HFE_MODEL = HfeIronModel()

BENEFIT_ID = "benefit:hfe_hh1_management"
"""ONE benefit id for both arms AND for the legacy pathway it supersedes.

Surveillance and treatment are two stages of a single management decision,
not two benefits. Giving them separate ids would book iron-overload
management twice the moment a ferritin arrived -- once for the genotype-driven
surveillance pathway and again for the lab-confirmed treatment pathway.

The string is deliberately the one `econ.mendelian_pathways.
HFE_C282Y_HOMOZYGOUS` already uses. That pathway books $6,625 from a single
blended penetrance, and a NEW id here would not have collided with it -- so
an analysis holding both would have booked iron-overload management twice,
which is precisely the failure this field exists to prevent. Sharing the id
makes the collision structural: whichever arm is offered the benefit first
claims it, and the others are suppressed as duplicates.
"""


def surveillance_spec() -> PathwaySpec:
    """Genotype-directed iron surveillance. Needs no labs to be indicated.

    A C282Y homozygote can have iron indices measured today, so surveillance
    is not waiting on a trigger -- which is why `requires_expression` is
    False here and True on the treatment arm.
    """
    return PathwaySpec(
        clinical_pathway_id="pathway:hfe:iron_surveillance",
        economic_benefit_id=BENEFIT_ID,
        mechanism=ValueMechanism.INDIVIDUAL_HEALTH,
        arm=EconArm.INDIVIDUAL_HEALTH,
        owner=PathwayOwner.CARRIER,
        clinical_state=ClinicalState.RECESSIVE_AFFECTED,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.STATE_SPECIFIC,
        parameter_set="hfe:surveillance:unresolved",
        context_requirement=ContextRequirement(
            description="C282Y homozygosity establishes the indication for "
                        "iron surveillance"),
        phenotype_spec=HFE_IRON,
        requires_expression=False,
        disease="Hereditary hemochromatosis (HH type 1)",
        intervention="ferritin and transferrin-saturation surveillance",
        comparator="no genotype-directed iron surveillance",
        incremental_role=IncrementalInformationRole.GENOME_DECISIVE,
        counterfactual_detection_probability=None,
        counterfactual_source=(
            "UNSOURCED. The probability that a person with no iron symptoms "
            "would have had ferritin and transferrin saturation measured "
            "anyway -- through a routine panel or an unrelated workup -- is "
            "the number that decides how much of this belongs to the "
            "genome, and it is not in this repository."),
        counterfactual_is_sourced=False,
        lead_time_years=None,
        cost_intervention=None, cost_comparator=None,
        qaly_intervention=None, qaly_comparator=None,
        assumptions=(
            "biochemical and clinical penetrance are both unsourced, so no "
            "point estimate is produced",
            "surveillance cost is a generic cost-of-acting anchor",
        ),
        source_ids=("PMID:8613000", "PMID:15858186", "PMID:16855125"),
        notes="Scenario-only by construction: the arithmetic is complete and "
              "two of its probabilities are not sourced.")


def treatment_spec() -> PathwaySpec:
    """Therapeutic phlebotomy, once iron overload is biochemically confirmed.

    `requires_expression=True`, so with no iron studies this returns
    CONDITIONAL_ON_PHENOTYPE naming the measurement it waits on, and with
    normal current studies it stays conditional rather than being refused --
    a normal ferritin does not remove the genotype.
    """
    return PathwaySpec(
        clinical_pathway_id="pathway:hfe:therapeutic_phlebotomy",
        economic_benefit_id=BENEFIT_ID,
        mechanism=ValueMechanism.INDIVIDUAL_HEALTH,
        arm=EconArm.INDIVIDUAL_HEALTH,
        owner=PathwayOwner.CARRIER,
        clinical_state=ClinicalState.RECESSIVE_AFFECTED,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=ParameterFit.STATE_SPECIFIC,
        parameter_set="hfe:phlebotomy:unresolved",
        context_requirement=ContextRequirement(
            description="biochemically confirmed iron overload"),
        phenotype_spec=HFE_IRON,
        requires_expression=True,
        disease="Hereditary hemochromatosis (HH type 1)",
        intervention="therapeutic phlebotomy to a ferritin target",
        comparator="surveillance without phlebotomy",
        incremental_role=IncrementalInformationRole.JOINTLY_REQUIRED,
        counterfactual_detection_probability=None,
        counterfactual_source=(
            "UNSOURCED, and HIGH on the face of it: a markedly raised "
            "ferritin with a raised transferrin saturation prompts an "
            "iron-overload workup -- including HFE genotyping -- without any "
            "prior genomic result. Where the labs are already abnormal the "
            "genome is largely confirming a conclusion the chemistry had "
            "reached, so the incremental share is small. Quantifying it "
            "needs a source this repository does not have."),
        counterfactual_is_sourced=False,
        cost_intervention=None, cost_comparator=None,
        qaly_intervention=None, qaly_comparator=None,
        assumptions=(
            "clinical penetrance given biochemical expression is unsourced",
            "therapeutic phlebotomy cost is unsourced",
        ),
        source_ids=("PMID:8613000",),
        notes="Shares one economic_benefit_id with the surveillance arm: two "
              "stages of one management decision, never two benefits.")


def decomposition() -> dict:
    """Every term, and which of them are unsourced. For the report."""
    m = HFE_MODEL
    return {
        "legacy_point_estimate": 1_560.0,
        "legacy_chain": "0.25 x 0.30 (generic) x 0.65 (cancer screening) x "
                        "$40,000, avoided cost only, undiscounted",
        "provisional_genotype_only": 6_625.0,
        "provisional_chain": "same probabilities, plus a monetized QALY term",
        "state_specific_point_estimate": m.point_estimate(),
        "state_specific_scenario_range": m.scenario_range(),
        "observed_expression_range": m.observed_expression_range(),
        "unresolved_parameters": m.unresolved_parameters,
        "discount_factor": round(m.discount_factor, 4),
        "rrr": {"value": m.rrr, "range": (m.rrr_low, m.rrr_high),
                "source": m.rrr_source},
        "complication_cost": {"value": m.complication_cost,
                              "range": (m.complication_cost_low,
                                        m.complication_cost_high),
                              "source": m.complication_cost_source},
        "qaly_loss": {"value": m.qaly_loss,
                      "range": (m.qaly_loss_low, m.qaly_loss_high),
                      "source": m.qaly_loss_source},
        "adherence": m.adherence_note,
        "penetrance_ladder": {
            "biochemical": BIOCHEMICAL_PENETRANCE.source,
            "clinical_given_biochemical": CLINICAL_PENETRANCE.source,
        },
    }
