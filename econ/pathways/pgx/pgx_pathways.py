# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Medication-specific pharmacogenomic economic pathways.

NOT "actionable PGx -> a dollar figure". Each pathway names a drug, an
alternative, an avoided event, and the probability and effect specific to that
drug-gene pair. A generic PGx value would be the same error as the generic
`0.20 x 0.30 x 0.50 x $85,000` chain that gave APOB R3500Q and Factor V Leiden
heterozygosity an identical $2,550 for unrelated diseases.

THE VALUE MODEL, and why it is framed per-exposure.

Every figure here is the net monetary benefit for one person WHO IS FACING THE
PRESCRIBING DECISION. It deliberately does not include a prescription
probability, because:

    P(prescribed) x NMB(given prescribed)

is an EXPECTED value for a population, and this pathway is asked about an
individual. The existing engine multiplies by a population `p_rx` -- 0.10 for
clopidogrel, 0.02 for abacavir -- which is defensible for a payer model and is
not a statement that this person has a 10% chance of needing clopidogrel.

So `p_rx` is carried as a documented population figure and is NOT used as a
trigger probability. With no medication context the gateway returns
`value_if_triggered` and no expected value, which is the honest shape: an
option payoff without an exercise probability.

The arithmetic uses the incremental convention, so avoided costs enter as a
LOWER comparator-relative cost rather than as a positive benefit added to the
numerator -- the sign error this project checked for and did not find:

    cost_comparator    = p_adr x adr_cost                     (event costs, standard care)
    cost_intervention  = act_cost + harm_cost + (1 - rrr) x p_adr x adr_cost
                                       (act, the alternative's own harm, residual events)
    qaly_comparator    = -p_adr x qaly_loss
    qaly_intervention  = -(1 - rrr) x p_adr x qaly_loss - harm_qaly

    incremental_cost   = act_cost + harm_cost - rrr x p_adr x adr_cost
    incremental_qaly   = rrr x p_adr x qaly_loss - harm_qaly

THE ALTERNATIVE IS NEVER FREE. Every pathway states its switch harm -- the
alternative's own adverse events, costed and in QALYs -- even when it is zero,
and says why (the project's rule of 2026-10-01: a switch's own harms and costs
still count, and an avoidance row must state them).

A negative incremental cost with a positive incremental QALY is the dominant
quadrant. At their sourced inputs abacavir and DPYD sit there; clopidogrel does
not once the drug-cost difference of switching is counted, and NUDT15 has no
measured effect to place anywhere. (Abacavir screening was described here as
"reported cost-saving"; its source reports $36,700 per QALY and no saving.
Corrected 2026-10-14, with the other four pathways.)

A per-carrier "dominant" result is not the source's per-person-screened ICER:
the chain leaves out the test, which a sequenced person already holds, and
everyone tested who is not a carrier.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pgx_pathways` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pgx_pathways"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pgx_pathways", _sys.modules[__name__])

from dataclasses import dataclass

from core.capabilities import CapabilityState
from core.clinical_state import (Actionability, ClinicalState, ParameterFit,
                                 PathwayOwner)
from econ.parameters.currency import inflate_usd
from econ.qualification.gateway import ContextRequirement, PathwaySpec
from econ.pathways.pathway import EconArm
from econ.qualification.value_mechanism import ValueMechanism
from econ.parameters.params import value as _param_value


@dataclass(frozen=True)
class DrugGenePathway:
    """One drug-gene pair, with the chain stated end to end."""

    gene: str
    drug: str
    actionable_phenotypes: tuple[str, ...]
    alternative: str
    """The comparator. A PGx pathway with no alternative action is not a
    pathway -- knowing the genotype changes nothing if there is nothing else
    to prescribe."""

    avoided_event: str
    act_cost: float
    p_event_given_exposure: float
    relative_risk_reduction: float
    event_cost: float
    qaly_loss_per_event: float
    population_p_rx: float
    """Documented and deliberately unused as a trigger probability."""

    switch_harm_cost: float
    switch_harm_qaly: float
    switch_harm_basis: str
    """The alternative's own harm per carrier switched, in dollars and QALYs,
    and where it comes from. Required: a zero must say why it is zero."""

    guideline: str
    source: str
    parameter_fit: ParameterFit = ParameterFit.GENOTYPE_SPECIFIC
    note: str = ""

    # ── derived, one convention ────────────────────────────────────────
    @property
    def cost_comparator(self) -> float:
        return self.p_event_given_exposure * self.event_cost

    @property
    def cost_intervention(self) -> float:
        residual = ((1.0 - self.relative_risk_reduction)
                    * self.p_event_given_exposure * self.event_cost)
        return self.act_cost + self.switch_harm_cost + residual

    @property
    def qaly_comparator(self) -> float:
        return -(self.p_event_given_exposure * self.qaly_loss_per_event)

    @property
    def qaly_intervention(self) -> float:
        return -((1.0 - self.relative_risk_reduction)
                 * self.p_event_given_exposure * self.qaly_loss_per_event
                 ) - self.switch_harm_qaly

    @property
    def economic_benefit_id(self) -> str:
        """Keyed on the DRUG DECISION, not the gene.

        Two genes can govern one decision -- TPMT and NUDT15 both control
        thiopurine dosing -- and that is one benefit, not two. Keying on the
        gene would double-count a patient who carries both.
        """
        return f"benefit:pgx:{_slug(self.drug)}"

    @property
    def clinical_pathway_id(self) -> str:
        return f"pathway:pgx:{self.gene}:{_slug(self.drug)}"


def _slug(s: str) -> str:
    out = "".join(c if c.isalnum() else "_" for c in s.lower())
    return "_".join(p for p in out.split("_") if p)


# ── declarations ───────────────────────────────────────────────────────────
#
# Parameters are read from each pathway's cited source, with the arithmetic
# in its note (all five checked against their sources on 2026-10-14).
# `econ/health_economics.PGX_ECONOMICS` and `value_of_information.PGX_CEA`
# carry the same figures, and tests/unit/test_pgx_payoff_identity.py holds the
# three tables equal.

# Decision-keyed benefit ids for the `PGX_ECONOMICS` genes that have no
# `DrugGenePathway`. Building a pathway for them would mean supplying
# `p_event_given_exposure`, `relative_risk_reduction` and `qaly_loss_per_event`
# — clinical effect sizes this tranche is not permitted to introduce. An
# IDENTITY is not an effect size: naming the decision a finding informs costs
# nothing and asserts nothing about how well the intervention works.
#
# Without these, five of the seven live PGx rows deduped on their RENDERED
# LABEL, so two spellings of one finding survived as two bookings.
#
# KEYED ON THE DECISION, NOT THE GENE. CYP2C9 and VKORC1 both inform
# `benefit:pgx:warfarin_dosing` because they are ONE warfarin dosing
# decision; someone carrying both actionable genotypes gets one benefit, not
# two. This is the same rule `DRUG_GENE_PATHWAYS` already applies to TPMT and
# NUDT15.
#
# THE TABLE ITSELF IS NOW KEYED THAT WAY (2026-11-22, lane B, B2). It
# was keyed on the gene while saying it was keyed on the decision, and the
# resolver over it matched the gene and returned the first decision found. A
# second decision for a mapped gene -- CYP2C19 with voriconazole, CYP2C9 with
# phenytoin, CYP2D6 with tamoxifen (docs/evidence/opportunities/PGX-SCAN.md) --
# would have been booked under the first one's id. `benefit_id_for(gene, drug)`
# resolves on both.
SECONDARY_DECISIONS: dict[str, tuple[str, ...]] = {
    "benefit:pgx:warfarin_dosing": ("CYP2C9", "VKORC1"),
    # CYP2D6 informs TWO decisions (lane B, B17): opioid analgesia and tricyclic antidepressant dosing. They were one id, `benefit:pgx:codeine_antidepressant_metabolism`,
    # until each was given its own (see `RETIRED_LUMPED_DECISIONS`).
    "benefit:pgx:codeine_tramadol_analgesia": ("CYP2D6",),
    "benefit:pgx:tricyclic_dosing": ("CYP2D6",),
    "benefit:pgx:tacrolimus_dosing": ("CYP3A5",),
    "benefit:pgx:simvastatin_myopathy_avoidance": ("SLCO1B1",),
    "benefit:pgx:irinotecan_dosing": ("UGT1A1",),
    # HLA-B*58:01 informs the allopurinol decision (lane B, phase 3, 2026-11-25). An IDENTITY and nothing else: its effect is the published ancestry-stratified
    # model (`econ/pathways/pgx/hla_b5801_strata.py`) that the HLA producer's own row carries, so no pathway is built and no effect size is introduced here.
    # What this gives the decision is ONE id and ONE causal pair, so the places that author them cannot drift apart (they had: the modeled total said the
    # outcome was `allopurinol_severe_cutaneous_reaction`, the producer attribution said `sjs_ten`, and the HLA row's own id, `benefit:hla:HLA-B*58:01:
    # allopurinol`, resolved to no pair at all, so the booking layer saw it as "identity missing").
    "benefit:pgx:allopurinol": ("HLA-B*58:01",),
}

#: The gene view of `SECONDARY_DECISIONS`, for the callers that look a gene up
#: directly. A VIEW, not a source: it holds a gene only while that gene informs
#: ONE declared decision in either registry, so a second decision for the gene
#: removes it here instead of leaving the first decision's id behind. Filled
#: below, once `DRUG_GENE_PATHWAYS` exists; resolve with `benefit_id_for`.
SECONDARY_BENEFIT_IDS: dict[str, str] = {}

#: THE DRUG WORDS EACH DECLARED DECISION IS KNOWN BY. Captions disagree between
#: modules (`PGX_ECONOMICS` says "6-MP", the pathway registry says
#: "6-mercaptopurine"), so a decision is matched on declared words, each looked
#: for in the lowercased caption, never on the caption itself. Only words that
#: name the drugs a decision's evidence is about are listed.
DECISION_DRUG_TERMS: dict[str, tuple[str, ...]] = {
    "benefit:pgx:clopidogrel": ("clopidogrel",),
    "benefit:pgx:abacavir": ("abacavir",),
    "benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine": ("fluoropyrimidine", "fluorouracil", "capecitabine"),
    "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine": ("thiopurine", "azathioprine", "mercaptopurine", "6-mp"),
    "benefit:pgx:warfarin_dosing": ("warfarin",),
    # a caption that names both ("codeine / antidepressants", the retired lumped row's) matches both decisions and so resolves to neither: it is undeclared, never booked under one of them
    "benefit:pgx:codeine_tramadol_analgesia": ("codeine", "tramadol", "opioid"),
    "benefit:pgx:tricyclic_dosing": ("tricyclic", "amitriptyline", "nortriptyline", "antidepressant"),
    "benefit:pgx:tacrolimus_dosing": ("tacrolimus",),
    "benefit:pgx:simvastatin_myopathy_avoidance": ("simvastatin",),
    "benefit:pgx:irinotecan_dosing": ("irinotecan",),
    "benefit:pgx:allopurinol": ("allopurinol",),
}


#: CLOPIDOGREL'S LIFETIME EVENT (project approved moving the base case to a lifetime horizon, 2026-10-15; research:
#: docs/research/hema/clopidogrel_lifetime2.json). The averted event is TAILOR-PCI's composite, so its consequence is the mix of the
#: composite's components, each with the discounted QALY it costs over a LIFETIME and the CY2024 Medicare payment of its index admission,
#: counted once (no future cost is added: the rule for the costs of added life-years is a project decision). Weights are the control arm's
#: cumulative component counts, Ingraham 2023 Table 3 (PMID 37045502, open author manuscript PMC10498663): they sum to 70 against 64
#: events, because the components overlap, so they are normalized.
#: The lifetime QALY loss of an ischemic stroke as one COMPONENT of the post-stent composite above. It is not the stroke decision: the
#: minor-stroke or TIA decision is `DECISIONS["clopidogrel_stroke"]` in econ/totals/modeled_total.py, with its own QALY loss.
#: DERIVED (2026-10-15; it was a labeled default of 2.0 with no source). The registry holds
#: Sullivan 2006's post-stroke weight (0.650) and post-MI weight (0.704) and Fryback 2007's norm for ages 55-64 (0.85); the stroke decrement
#: is scaled to Limdi's MI decrement (0.12) by their ratio against that norm, 0.12 x (0.85 - 0.650) / (0.85 - 0.704) = 0.164, over the
#: same 14.12 discounted life-years: 2.32. Sensitivity: 2.0 (the old default) to 2.82 (0.20 x 14.12, unscaled).
CLOPIDOGREL_STROKE_QALY = round(0.12 * (0.85 - 0.650) / (0.85 - 0.704) * 14.12, 3)

#: INTENTION-TO-TREAT COSTING (2026-10-15). The effect (HR 0.66) is the effect of ASSIGNMENT: 764 of 903 (85%) genotype-guided loss-of-
#: function carriers received ticagrelor (932 of 946 on clopidogrel in the control arm; Pereira 2020, PMID 32840598, abstract), and a
#: prespecified analysis modeling actual medication use did not change the finding. An intention-to-treat effect goes with an intention-
#: to-treat cost: the 15% who did not take ticagrelor incurred no drug-cost difference, so the act cost is the full 12-month difference
#: x the uptake. It was charged at 100% ($4,200). The switch harm (1.9% against 1.6% bleeding) is already intention-to-treat.
CLOPIDOGREL_TICAGRELOR_UPTAKE = 764 / 903
#: PRICE YEARS (review F10, 2026-10-16). Every input is stated in 2024 US dollars by the one convention of econ/currency.py (CPI-U medical
#: care from the source's price year). The sources' own years: Limdi 2020 reports 2016 USD, Schackman 2008 reports 2006 USD (its text:
#: "lifetime direct medical costs in 2006 U.S. dollars"; the earlier "2008 prices" was the publication year, not the price year), Brooks
#: 2022 reports 2020 USD. The CMS payments (the clopidogrel and thiopurine events) are already CY2024. A drug price is moved by the same
#: index although US drug prices do not follow it (generic entry lowers them, so the restated figure is probably on the high side for
#: the genome-guided arm): the 2016 figures are kept beside the restated ones and `clopidogrel_lifetime_scenarios` shows the base without
#: the restatement.
def _usd2024(amount: float, price_year: int) -> float:
    """Kept under its old name: the figure in the price year's dollars (the name dates from when that year was 2024)."""
    return round(inflate_usd(amount, price_year), 2)


CLOPIDOGREL_ACT_COST_FULL_2016 = 12 * (360 - 10)
CLOPIDOGREL_ACT_COST_FULL = _usd2024(CLOPIDOGREL_ACT_COST_FULL_2016, 2016)
CLOPIDOGREL_ACT_COST = round(CLOPIDOGREL_ACT_COST_FULL * CLOPIDOGREL_TICAGRELOR_UPTAKE, 2)
CLOPIDOGREL_SWITCH_HARM_COST_2016 = 16.35
CLOPIDOGREL_SWITCH_HARM_COST = _usd2024(CLOPIDOGREL_SWITCH_HARM_COST_2016, 2016)
#: Abacavir (Schackman 2008, 2006 USD): the severity-weighted reaction, the tenofovir regimen's extra $4 a month over 7.9 discounted
#: years, and its nephrotoxicity events at $194.
ABACAVIR_EVENT_COST_2006 = round(0.585 * 105 + 0.408 * 3566 + 0.007 * 31999, 2)
ABACAVIR_EVENT_COST = _usd2024(ABACAVIR_EVENT_COST_2006, 2006)
_ANNUITY_7_9Y = (1 - 1.03 ** -7.9) / 0.03        # 7.9 years on first-line treatment (Schackman), discounted 3%: 6.94 payment-years
ABACAVIR_SWITCH_DRUG_COST_2006 = round(4 * 12 * _ANNUITY_7_9Y, 2)
#: F14 (2026-10-19). The switch's drug cost is the source's 2006 price gap ($4 a month dearer for the tenofovir-based regimen), and it stays the
#: BASE because which regimen a clinician switches to now decides the SIGN and is the project's call. US prices exist for the same drugs: CMS NADAC
#: (pharmacy acquisition cost, data.medicaid.gov), the last weekly rate of 2024 (effective 2024-12-18, the engine's price year) for the generics
#: and 2026-09-23 for the brands. The like-for-like swap Schackman modeled, a tenofovir backbone against an abacavir backbone with the third
#: drug held fixed, is generic emtricitabine/tenofovir DF 200/300 mg against generic abacavir/lamivudine 600/300 mg, one tablet a day: the
#: sign has REVERSED (the tenofovir backbone is now the cheaper one). `abacavir_switch_scenarios` carries that and the brand regimens.
#: NADAC is what pharmacies pay: dispensing fees and margins are not in it.
NADAC_2024_12_18 = {"abacavir_lamivudine_600_300_per_day": 1.56657, "emtricitabine_tenofovir_df_200_300_per_day": 0.52267}
#: 2026-09-23 NADAC for the brand regimens a clinician may choose instead (2026 prices: the price year, so not restated)
NADAC_2026_09_23 = {"triumeq_per_day": 130.00625, "biktarvy_per_day": 136.72840, "descovy_per_day": 74.94147,
                    "abacavir_lamivudine_600_300_per_day": 1.48365}
_DAYS_PER_MONTH = 365.25 / 12
ABACAVIR_GENERIC_SWAP_PER_MONTH = _usd2024((NADAC_2024_12_18["emtricitabine_tenofovir_df_200_300_per_day"]
                                              - NADAC_2024_12_18["abacavir_lamivudine_600_300_per_day"]) * _DAYS_PER_MONTH, 2024)
ABACAVIR_HLA_TYPING_CLFS_81381 = _usd2024(169.90, 2025)       # CY2025 fee schedule, in the price year's dollars
ABACAVIR_ACT_COST = round(ABACAVIR_HLA_TYPING_CLFS_81381 + _usd2024(ABACAVIR_SWITCH_DRUG_COST_2006, 2006), 2)   # the published base, restated
ABACAVIR_SWITCH_HARM_COST_2006 = round(0.021 * 194, 3)
ABACAVIR_SWITCH_HARM_COST = _usd2024(ABACAVIR_SWITCH_HARM_COST_2006, 2006)
#: DPYD (Brooks 2022, 2020 USD): the averted-hospitalization saving per identified carrier is $15,524.04 x (0.297 - 0.188), divided by
#: rrr x p (0.340); and the source's genotyping fee.
DPYD_EVENT_COST_2020 = 4_977.0
DPYD_EVENT_COST = _usd2024(DPYD_EVENT_COST_2020, 2020)
DPYD_TEST_FEE_2020 = 174.42
DPYD_TEST_FEE = _usd2024(DPYD_TEST_FEE_2020, 2020)

CLOPIDOGREL_COMPONENTS = {
    # name: (control-arm events, lifetime discounted QALY lost, index-admission cost)
    "cv_death": (8, 10.46, _usd2024(18_746.32, 2024)),            # QALY: Vilain 2026 (PMID 42500430) 10.69 standard care, 9.43 Kazi 2014 cohort; 10.46 central
    "mi": (18, 1.694, _usd2024(20_425.21, 2024)),                 # 0.12 permanent decrement (Limdi 2020, PMID 32042096) x 14.12 discounted years (Vilain)
    "stent_thrombosis": (8, 1.694, _usd2024(23_644.30, 2024)),    # same decrement
    "stroke": (5, CLOPIDOGREL_STROKE_QALY, _usd2024(13_414.72, 2024)),    # QALY DERIVED (below); cost DRGs 064-066 blend
    "severe_recurrent_ischemia": (31, 0.012, _usd2024(28_885.49, 2024)),   # 44% of events and almost no QALY: revascularization without infarction
}
_N = sum(v[0] for v in CLOPIDOGREL_COMPONENTS.values())
CLOPIDOGREL_QALY_PER_EVENT = round(sum(n / _N * q for n, q, _c in CLOPIDOGREL_COMPONENTS.values()), 4)
CLOPIDOGREL_COST_PER_EVENT = round(sum(n / _N * c for n, _q, c in CLOPIDOGREL_COMPONENTS.values()), 2)


DRUG_GENE_PATHWAYS: tuple[DrugGenePathway, ...] = (
    DrugGenePathway(
        gene="CYP2C19", drug="clopidogrel",
        actionable_phenotypes=("Poor Metabolizer (PM)", "PM",
                               "Intermediate Metabolizer (IM)", "IM"),
        alternative="prasugrel or ticagrelor",
        avoided_event="stent thrombosis or recurrent major adverse cardiac "
                      "event from inadequate platelet inhibition",
        act_cost=CLOPIDOGREL_ACT_COST, p_event_given_exposure=0.059,
        relative_risk_reduction=0.34, event_cost=CLOPIDOGREL_COST_PER_EVENT,
        qaly_loss_per_event=CLOPIDOGREL_QALY_PER_EVENT, population_p_rx=0.10,
        switch_harm_cost=CLOPIDOGREL_SWITCH_HARM_COST, switch_harm_qaly=0.0000138,
        switch_harm_basis="Bleeding. TAILOR-PCI's carriers bled more when "
                          "switched: 1.9% against 1.6% major or minor "
                          "bleeding at 12 months (HR 1.22, 95% CI 0.60-2.51, "
                          "not significant), 0.003 per carrier. Each bleed "
                          "is costed and valued from Limdi 2020 Table 2, "
                          "weighted by its own annual risks (major "
                          "extracranial 0.023, minor 0.02): 0.535 x $10,120 "
                          "+ 0.465 x $79 = $5,450, and 0.535 x 0.2 x 14/365 "
                          "+ 0.465 x 0.2 x 2/365 = 0.0046 QALY. The "
                          "Kazi/Limdi structural route (ticagrelor's RR 1.3 "
                          "for major extracranial bleeds against a carrier's "
                          "0.84 on clopidogrel, and its intracranial, minor "
                          "and fatal rows) gives about $118 instead.",
        guideline="CPIC CYP2C19 / clopidogrel (Lee 2022)",
        source="TAILOR-PCI, Pereira NL et al. (2020) JAMA 324(8):761-71, "
               "PMID 32840598 (event rate and effect); Limdi NA et al. (2020) "
               "Pharmacogenomics J 20(5):724-35, PMID 32042096, open access "
               "PMC7417282 (costs and utility, 2016 USD): $42,365 per QALY "
               "for genotype-guided escalation against universal clopidogrel "
               "over one year. Kazi et al. (2014) Ann Intern Med is paywalled "
               "and publishes ICERs only, so it supplies none of these inputs.",
        note="Clopidogrel is a prodrug requiring CYP2C19 activation, so a "
             "poor metabolizer receives inadequate platelet inhibition -- the "
             "harm is treatment FAILURE rather than toxicity, which is why "
             "the avoided event is ischemic and not a bleed. "
             "CORRECTED 2026-10-14 (it carried p 0.20, rrr 0.50, an event "
             "cost of $30,000, an unsourced 0.35 QALY loss and a $250 act "
             "cost, cited to Kazi 2014, which states none of them). "
             "p_event_given_exposure 0.059: TAILOR-PCI, the primary composite "
             "(cardiovascular death, MI, stroke, stent thrombosis, severe "
             "recurrent ischemia) in LOF carriers on conventional "
             "clopidogrel, 5.9% at 12 months as reported (54 of 946; the "
             "crude proportion is 5.7%, the reported figure a cumulative "
             "12-month rate) -- per carrier, this pathway's denominator. relative_risk_reduction 0.34 = 1 - HR 0.66 (95% "
             "CI 0.43-1.02, P = .06), NOT SIGNIFICANT: 0.50 was the effect "
             "the trial was powered to detect, and econ/intervention_effect.py "
             "publishes no number for this pathway, so 0.34 is a labeled "
             "point estimate. LIFETIME HORIZON (2026-10-15, owner-approved; it was "
             "Limdi's ONE-YEAR figures, event cost $27,840 and 0.12 QALY, "
             "which gave -$3,419 and a sign that was a horizon artifact): the "
             "event is the composite, so its consequence is the mix of its "
             "components (CLOPIDOGREL_COMPONENTS), weighted by the control "
             "arm's cumulative counts (Ingraham 2023 Table 3, normalized "
             "because they overlap): lifetime QALY loss per event 1.9957 "
             "(cardiovascular death 10.46, Vilain 2026; MI and stent "
             "thrombosis 0.12 x 14.12 = 1.694; stroke 2.32, derived from "
             "Sullivan's weights against the age norm and scaled to "
             "Limdi's MI decrement; severe recurrent ischemia 0.012, "
             "which is 44% of events) and CY2024 Medicare index-admission "
             "cost $23,847 per event, counted once. The event probability "
             "stays the 12-month 5.9% and the switch harm stays one-year "
             "(bleeding does not outlast the drug). The act cost is "
             "INTENTION-TO-TREAT: $4,200 x the 85% who took ticagrelor "
             "(764 of 903, Pereira 2020) = $3,553.49, because the effect is "
             "the effect of assignment. Every cost is in 2024 dollars "
             "(review F10, 2026-10-16): Limdi's 2016 act cost and switch "
             "harm are restated by CPI-U medical care (x1.216): act cost "
             "$4,200 -> $5,107.31, x 764/903 = $4,321.13; switch harm "
             "$16.35 -> $19.88. Result at $100,000/QALY: 0.02006 events "
             "averted per carrier x (1.9957 x $100,000 + $23,847) - "
             "$4,321.13 - $19.88 = +$139 -- POSITIVE, BUT BARELY, AND THE "
             "EFFECT IS NOT SIGNIFICANT, so the sign is not established: "
             "first-event HR 1.02 (the upper bound) gives -$4,606 and 0.43 "
             "gives +$3,171; counting the lifetime cost of the added "
             "life-years of the avoided deaths ($147,343, Vilain) gives "
             "-$198 and a fading non-fatal decrement -$693; the "
             "cumulative-event analysis (HR 0.61, Ingraham 2023, a named "
             "scenario, not the effect gate) gives +$1,757. With the 2016 "
             "act cost and harm as published it is +$911. See "
             "`clopidogrel_lifetime_scenarios`. Decisions taken 2026-10-15: "
             "the base excludes the future costs of added life-years (a "
             "sensitivity, not the base: a health-system ten-year "
             "perspective); the stroke QALY is derived, not a default; the "
             "act cost is intention-to-treat."),
    DrugGenePathway(
        gene="HLA-B*57:01", drug="abacavir",
        actionable_phenotypes=("Positive", "positive", "present"),
        alternative="a non-abacavir antiretroviral backbone",
        avoided_event="abacavir hypersensitivity reaction",
        act_cost=ABACAVIR_ACT_COST, p_event_given_exposure=0.479,
        relative_risk_reduction=1.0, event_cost=ABACAVIR_EVENT_COST,
        qaly_loss_per_event=0.116, population_p_rx=0.02,
        switch_harm_cost=ABACAVIR_SWITCH_HARM_COST, switch_harm_qaly=0.0000175,
        switch_harm_basis="Tenofovir nephrotoxicity, from the same source: "
                          "treatment-limiting nephrotoxicity in 2.1% over the "
                          "7.9 years the tenofovir arm spends on first-line "
                          "treatment, at $194 per event and the decrement of "
                          "a mild reaction (0.01 for one month): 0.021 x $194 "
                          "and 0.021 x 0.01/12. The source's other chronic "
                          "toxicities (lipoatrophy, neuropathy) belong to "
                          "later regimens and are not included.",
        guideline="FDA abacavir label; CPIC HLA-B*57:01",
        source="Schackman BR et al. (2008) AIDS 22(15):2025-33, PMID "
               "18784465 (open access, PMC2648845): $36,700 per QALY for "
               "testing versus no testing, cost-effective only if "
               "abacavir-based treatment is as effective and costs less "
               "than tenofovir-based treatment. Not cost-saving.",
        note="CORRECTED 2026-10-14 against the source's full text (it was "
             "cited as 'Ann Intern Med, reported cost-saving', with p 0.55, "
             "event cost $20,000 and QALY loss 0.50, none of which the source "
             "states). p_event_given_exposure 0.479: Table 1, probability of "
             "immunologically confirmed HSR on abacavir if HLA-B*5701 "
             "positive. event_cost $1,740 (derived): severity-weighted, "
             "0.585 x $105 (mild, outpatient) + 0.408 x $3,566 (severe, "
             "non-fatal) + 0.007 x $31,999 (fatal), all from the source. "
             "qaly_loss_per_event 0.116 (derived, not a published figure): "
             "0.585 x 0.01/12 + 0.408 x 0.04/12 + 0.007 x (0.18/12 + 16.23), "
             "the Table 1 monthly decrements for one month plus, for a fatal "
             "reaction, the 16.23 discounted QALYs the abacavir cohort is "
             "projected to have (abstract), so the figure is dominated by "
             "the 0.7% fatal share. relative_risk_reduction 1.0 is the "
             "reviewed effect in econ/intervention_effect.py: PREDICT-1 "
             "(Mallal 2008, PMID 18256392) found immunologically confirmed "
             "hypersensitivity in 0% with screening against 2.7% without "
             "(the 0.95 it replaced had no source). RESTATED TO 2024 DOLLARS "
             "(review F10, 2026-10-16): Schackman reports 2006 US dollars, so "
             "the event cost ($1,740.35), the nephrotoxicity cost and the "
             "regimen price difference are x1.6772 (event $2,918.89, harm "
             "$6.83). act_cost $728.75 is two "
             "parts. $169.90 is the confirmatory direct HLA typing (CLFS "
             "81381): this pipeline calls HLA-B*57:01 by tag proxy, and its "
             "own recommendation requires direct typing before acting "
             "(`shared_test_cost.CONFIRMATORY_REQUIRED`), so the test is "
             "bought for this decision. $558.85 ($333.21 in 2006 dollars; derived, an "
             "approximation) is the source's $4 a month regimen price "
             "difference (tenofovir-based $1,139 against abacavir-based "
             "$1,135, 2006 prices) over the 7.9 years on first-line treatment, discounted "
             "3%: $48 x 6.94, annuitizing a mean duration. F14 (2026-10-19): "
             "US prices now exist for these drugs (CMS NADAC) and the sign "
             "has reversed for the like-for-like generic swap (emtricitabine/"
             "tenofovir DF $0.52 a day against abacavir/lamivudine $1.57 a "
             "day, Dec 2024: -$31.77 a month), but which regimen a clinician "
             "switches to decides the sign, so the published figure stays the "
             "base until the owner chooses: `abacavir_switch_scenarios` gives "
             "+$9,423 a carrier for the generic swap, -$10,268 for a brand "
             "single tablet (Biktarvy for Triumeq, +$205 a month), -$179,475 "
             "for a brand tenofovir alafenamide backbone (Descovy, +$2,236 a "
             "month), and a break-even of +$81 a month. Together with the typing they "
             "replace $150, which had no source. A single positive result "
             "is a prescribing contraindication; held back only by identity "
             "-- every call in this pipeline is a tag proxy."),
    DrugGenePathway(
        gene="DPYD", drug="fluoropyrimidines (5-fluorouracil / capecitabine)",
        actionable_phenotypes=("Poor Metabolizer (PM)", "PM",
                               "Intermediate Metabolizer (IM)", "IM"),
        alternative="a reduced starting dose by activity score, or avoidance "
                    "of fluoropyrimidines entirely at activity score 0",
        avoided_event="severe or fatal fluoropyrimidine toxicity "
                      "(myelosuppression, mucositis, diarrhea)",
        act_cost=100.0, p_event_given_exposure=0.73,
        relative_risk_reduction=0.466, event_cost=DPYD_EVENT_COST,
        qaly_loss_per_event=0.179, population_p_rx=0.03,
        switch_harm_cost=0.0, switch_harm_qaly=0.0,
        switch_harm_basis="Zero by the source's ASSUMPTION, not a "
                          "measurement: Brooks 2022 treats recurrence as the "
                          "same in both arms for a true carrier (it lists the "
                          "effect of a reduced dose on a carrier's cancer "
                          "outcome among the parameters with no literature "
                          "estimate) and models lost efficacy from a reduced "
                          "dose only for a FALSE POSITIVE: 1% of those tested "
                          "(specificity 99%), a hazard of death of 1.32 (range "
                          "1.00 to 1.50) and $97,064.91 of recurrence cost, "
                          "2020 USD. That harm is already INSIDE the 0.0038 "
                          "QALY per person screened that this chain's per-event "
                          "QALY loss is derived from, so `switch_harm_qaly` stays "
                          "zero: counting it again would double count, and "
                          "leaving it out of the source's figure would invert the "
                          "result. Read in the full text, PMC10496767.",
        guideline="CPIC fluoropyrimidine guideline; EMA/PRAC 2020 "
                  "(EMA/125891/2020) recommends pre-treatment DPYD testing",
        source="Brooks GA et al. (2022) Clin Colorectal Cancer "
               "21(3):e189-95, PMID 35668003, open access PMC10496767: "
               "$20,506 per QALY for DPYD genotyping against no screening "
               "before adjuvant chemotherapy for stage 3 colon cancer, US "
               "healthcare perspective, five-year horizon. Its toxicity rows "
               "come from Deenen 2016 (DPYD*2A, historical controls) and "
               "Henricks 2018 (Lancet Oncol, PMID 30348537, prospective, four "
               "variants). Not cost-saving in this US analysis; Deenen 2016's "
               "Dutch cost analysis found upfront genotyping seemed cost "
               "saving at population level.",
        note="CORRECTED 2026-10-14 against Brooks 2022's full text (it "
             "carried p 0.30, rrr 0.60, an event cost of $25,000 and a 0.40 "
             "QALY loss, cited to Deenen 2016 as cost-saving). "
             "p_event_given_exposure 0.73: Table 1, grade 3-4 toxicity in a "
             "DPYD variant carrier at standard dose (range 0.65-0.90). "
             "relative_risk_reduction 0.466 = 1 - 0.39/0.73, the same "
             "table's reduced-dose row; a historical-control comparison, not "
             "a randomized one. event_cost $4,977 (derived): the source's "
             "averted hospitalization cost per identified carrier, (0.297 - "
             "0.188) x $15,524.04 = $1,692, divided by rrr x p = 0.340, so "
             "the chain reproduces the source's own saving (2020 USD; $4,977 "
             "restated to 2024 dollars, x1.0867, $5,408.31, review F10). "
             "qaly_loss_per_event 0.179 (derived): 0.0038 QALY per person "
             "screened / (0.063 prevalence x 0.99 sensitivity) = 0.061 per "
             "detected carrier, / 0.340. Like abacavir's it is dominated by "
             "averted treatment-related death (0.023 vs 0.002 per carrier, "
             "Table 1); the morbidity alone would be about 0.035. QALYs are "
             "discounted 3% within the source's five-year horizon and are "
             "net of its false-positive harm. ONE REDUCTION DOES NOT FIT "
             "EVERY VARIANT: Henricks 2018 reports, against wild type, RR "
             "1.31 with guided dosing vs 2.87 historical for DPYD*2A "
             "(reduction 0.54), no toxicity vs 4.30 for c.1679T>G (1.00, an "
             "artifact of zero events), 2.00 vs 3.11 for c.2846A>T (0.36) "
             "and 1.69 vs 1.72 for c.1236G>A/HapB3 (0.02), after dose "
             "reductions of 50%, 50%, 25% and 25%. HapB3 is read since "
             "2026-11-23 (its identity is verified in pgx/dpyd.py, through "
             "its exonic tag), but this single pairing does NOT describe it: "
             "across the other three variants frequency weighting gives a "
             "reduction near 0.47 and a standard-dose risk of 0.70-0.83, so "
             "0.466 and 0.73 describe those, while HapB3's own comparison "
             "shows no measurable reduction (0.02). `DPYD_VARIANT_EFFECTS` "
             "prices each variant on this chain's per-event figures: about "
             "$6,600 for c.2846A>T and $10,800 for DPYD*2A, and about $64 for "
             "HapB3. act_cost $100 is the "
             "repository's declared "
             "`intervention_cost_pgx`, used deliberately rather than zero: a "
             "dose reduction is arguably costless, and assuming so would "
             "make this pathway look better than the evidence supports. It "
             "is not the source's $174.42 genotyping fee: the genotype is "
             "already held, and the avoided assay is counted separately in "
             "econ/attribution_model.py. THE THRESHOLD, STATED: Brooks's "
             "result holds while the assay costs less than $286 per person "
             "screened (it saves money below $96); this chain charges no "
             "assay but $100 per carrier for acting, a different cost. See "
             "`dpyd_cost_thresholds`.\n"
             "\n"
             "BUILT ONLY AFTER IDENTITY WAS REPAIRED. The economics existed "
             "in this repository before the genotype did: parameters were "
             "declared in `value_of_information.py` while `pgx.core.GENES` "
             "had no DPYD entry and two of its variants carried exchanged "
             "rsID labels. `pgx/dpyd.py` establishes plus-strand identity "
             "for all four EMA variants (HapB3 since 2026-11-23, called from "
             "its exonic tag); an activity score is still refused if an "
             "unverified allele would contribute.\n"
             "\n"
             "WIRED AND PRICED SINCE 2026-10-15. `pgx.core.GENES` contains a "
             "DPYD entry derived from `pgx/dpyd.py`, and `PGX_ECONOMICS` has "
             "a production DPYD row: it books p_rx x p_adr x rrr x adr_cost "
             "for an actionable phenotype, on the average carrier and not on "
             "the carrier's own variant."),
    DrugGenePathway(
        gene="TPMT", drug="thiopurines (azathioprine / 6-mercaptopurine)",
        actionable_phenotypes=("Poor Metabolizer (PM)", "PM",
                               "Intermediate Metabolizer (IM)", "IM"),
        alternative="a reduced starting dose, or an alternative "
                    "immunosuppressant",
        avoided_event="severe myelosuppression",
        act_cost=100.0, p_event_given_exposure=0.229,
        relative_risk_reduction=0.89, event_cost=_usd2024(117.53, 2024),
        qaly_loss_per_event=0.033, population_p_rx=0.03,
        switch_harm_cost=0.0, switch_harm_qaly=0.0,
        switch_harm_basis="Zero on the trial's reading: TOPIC found similar "
                          "disease activity in the two arms (P = .18 for "
                          "Crohn's disease, P = .14 for ulcerative colitis), "
                          "reported for all randomized patients rather than "
                          "for carriers alone.",
        guideline="CPIC thiopurine guideline (Relling 2019)",
        source="TOPIC, Coenen MJH et al. (2015) Gastroenterology "
               "149(4):907-17, PMID 26072396 (event rate and effect); Roberts "
               "C et al. (2025) Aliment Pharmacol Ther 62(6):630-45, PMID "
               "40548539, open access PMC12395891 (utilities). The only "
               "economic evaluation of this decision, Sluiter RL et al. "
               "(2019) J Crohns Colitis 13(7):838-45, PMID 30698675, open "
               "access PMC7142326, is the trial's own and finds it "
               "cost-neutral: EUR 52 saved per patient (95% percentiles -682 "
               "to 569) and 0.001 QALY (-0.009 to 0.010).",
        note="CORRECTED 2026-10-14 (it carried p 0.35, rrr 0.70, an event "
             "cost of $25,000 and a 0.40 QALY loss, cited to the CPIC "
             "guideline, which states no cost or utility). "
             "p_event_given_exposure 0.229: TOPIC, hematologic adverse "
             "reactions (leukocytes < 3.0 or platelets < 100 x 10^9/L) in "
             "TPMT variant carriers on standard dosing over 20 weeks. "
             "relative_risk_reduction 0.89 = 1 - RR 0.11 (95% CI 0.01-0.85) "
             "PER IDENTIFIED CARRIER, the reviewed effect in "
             "econ/intervention_effect.py; per patient tested the same trial "
             "is null (RR 0.93, 0.57-1.52). qaly_loss_per_event 0.033 "
             "(derived): Roberts' utilities, 0.765 x 0.292 x 38.5/365 + "
             "0.235 x (0.70 x 7/365 + 0.292 x 31.5/365). They describe SEVERE "
             "myelosuppression, so for TOPIC's milder laboratory endpoint the "
             "figure is an upper bound; no death is modeled because the "
             "source observed none. event_cost $117.53 is a LABELED DEFAULT "
             "(the owner's rule, 2026-10-15: everything has a cost). No source "
             "gives a cost or the resource use per reaction at TOPIC's "
             "endpoint -- Sluiter 2019, the trial's own evaluation, reports by "
             "arm only -- so the reaction is costed as its likely management: "
             "one office visit (CPT 99213, $85.37) and two blood counts with "
             "draws (85025 + 36415, $16.08 each), 2024 Medicare allowed "
             "amounts, the counts assumed; two visits and four counts give "
             "$303.74. A severe episode costs about $3,121 (the NUDT15 "
             "entry's derivation), which does not pair with this milder "
             "endpoint; as an upper bound it would add $636. The only foreign "
             "per-event figure, $363 at one Chinese hospital (Zeng 2021), is "
             "a severe stay in a far lower-price system. act_cost $100 is the "
             "declared `intervention_cost_pgx`, as for DPYD; the $200 it "
             "replaced had no source. Shares its economic benefit id with "
             "NUDT15: both genes govern the same thiopurine dosing decision, "
             "so a patient deficient in both has one benefit, not two."),
    DrugGenePathway(
        gene="NUDT15", drug="thiopurines (azathioprine / 6-mercaptopurine)",
        actionable_phenotypes=("Poor Metabolizer (PM)", "PM",
                               "Intermediate Metabolizer (IM)", "IM"),
        alternative="a reduced starting dose, or an alternative "
                    "immunosuppressant",
        avoided_event="severe myelosuppression",
        act_cost=100.0, p_event_given_exposure=0.113,
        relative_risk_reduction=0.0, event_cost=_usd2024(3_121.0, 2024),
        qaly_loss_per_event=0.033, population_p_rx=0.03,
        switch_harm_cost=0.0, switch_harm_qaly=0.0,
        switch_harm_basis="Not priced: with no measured effect there is no "
                          "switch to cost.",
        guideline="CPIC thiopurine guideline (Relling 2019)",
        source="Roberts C et al. (2025) Aliment Pharmacol Ther "
               "62(6):630-45, PMID 40548539, open access PMC12395891 (event "
               "rate and utilities). No source measures the effect.",
        parameter_fit=ParameterFit.MISSING,
        note="CORRECTED 2026-10-14 (it carried TPMT's figures, cited to the "
             "CPIC guideline). p_event_given_exposure 0.113: severe "
             "myelosuppression in 27 of 239 NUDT15 variant carriers against "
             "0.95% in wild type, UK IBD BioResource, retrospective. "
             "relative_risk_reduction NOT ESTABLISHED: no trial has measured "
             "the effect of NUDT15-guided dosing (TOPIC did not genotype "
             "NUDT15), and copying TPMT's 0.89 would be a parameter copy, not "
             "evidence. It is held at 0.0 so no benefit is claimed, and "
             "`parameter_fit` is MISSING so the gateway and the decision "
             "registry refuse to price it rather than report acting as "
             "worthless. qaly_loss_per_event 0.033 is TPMT's, and here the "
             "endpoint matches the utilities. event_cost $3,121 (2024 USD, "
             "derived; this endpoint's own): Roberts' 23.5% of severe "
             "episodes admitted (8 admissions; its own counts give 8/35 = "
             "22.9%), x $13,282.31, the 2024 Medicare national average total "
             "payment for MS-DRG 809, where drug-induced agranulocytosis "
             "(D70.2) with IBD as a CC groups (CMS MS-DRG Definitions Manual; "
             "Medicare Inpatient Hospitals by Geography and Service, 9,404 "
             "discharges). Outpatient management of the other 76.5% would "
             "add about $90-230 on an assumed one or two visits and blood "
             "counts, and the cost of switching IBD drugs is not counted, so "
             "the figure is low. act_cost as for TPMT. The predominant "
             "loss-of-function allele in East Asian and "
             "Hispanic populations, where TPMT variants are rarer -- so "
             "testing only TPMT under-serves those groups: Roberts finds "
             "1.3% of Europeans and 11.7% of South Asians carry a variant."),
)

#: DPYD BY VARIANT: ONE REDUCTION DOES NOT FIT EVERY VARIANT. The DPYD
#: pathway carries Brooks 2022's single pairing (p 0.73, rrr 0.466); the
#: evidence by variant is far apart, so this table states it, and
#: `dpyd_variant_payoffs` prices each variant on the pathway's own per-event
#: cost, QALY loss and act cost. A DERIVED SENSITIVITY, not a per-variant
#: model: the standard-dose risks are NCCTG N0147's (FOLFOX-based combination
#: therapy, Lee 2014 J Natl Cancer Inst 106(12):dju351, PMID 25381393; HapB3
#: from Lee 2016 Pharmacogenet Genomics, PMID 26658227), the reductions are
#: Henricks 2018's against historical controls (Lancet Oncol, PMID 30348537:
#: relative risk with guided dosing against wild type, over the historical
#: cohort's), and the per-event figures were back-solved for the average.
#: The engine does not yet carry a variant to the gateway, so this does not
#: price a person; it shows where the single figure sits.
DPYD_VARIANT_EFFECTS: dict[str, dict] = {
    "c.1905+1G>A (DPYD*2A)": {
        "p_event": 22 / 25, "rrr": 1 - 1.31 / 2.87, "dose_reduction": 0.50,
        "read_here": True, "n_carriers_risk": 25,
        "note": "88.0% grade >= 3 5-FU adverse events; RR 1.31 guided vs "
                "2.87 historical"},
    "c.1679T>G (I560S, *13)": {
        "p_event": 2 / 4, "rrr": 1.0, "dose_reduction": 0.50,
        "read_here": True, "n_carriers_risk": 4,
        "note": "2 of 4 carriers; no toxicity with guided dosing against RR "
                "4.30 historical -- a reduction of 1.00 is an artifact of "
                "zero events, not a measured ceiling"},
    "c.2846A>T (D949V)": {
        "p_event": 22 / 27, "rrr": 1 - 2.00 / 3.11, "dose_reduction": 0.25,
        "read_here": True, "n_carriers_risk": 27,
        "note": "81.5%; RR 2.00 guided vs 3.11 historical, after only a 25% "
                "reduction (Henricks: 50% requires investigation)"},
    "c.1236G>A / HapB3": {
        "p_event": 32 / 78, "rrr": 1 - 1.69 / 1.72, "dose_reduction": 0.25,
        "read_here": True, "n_carriers_risk": 78,
        "note": "41.0%, no significant association (OR 1.47, 95% CI "
                "0.90-2.43); RR 1.69 guided vs 1.72 historical. Read here since "
                "2026-11-23, through its exonic tag (pgx/dpyd.py); the weakest "
                "evidence of the four, so the single pairing overstates it"},
}


def dpyd_variant_payoffs(wtp: float = _param_value("wtp_per_qaly")) -> dict[str, float]:
    """Each variant's payoff on the DPYD pathway's per-event cost, QALY loss
    and act cost, at `wtp`. See `DPYD_VARIANT_EFFECTS`."""
    d = next(p for p in DRUG_GENE_PATHWAYS if p.gene == "DPYD")
    out = {}
    for v, e in DPYD_VARIANT_EFFECTS.items():
        averted = e["p_event"] * e["rrr"]
        out[v] = round(averted * (d.qaly_loss_per_event * wtp + d.event_cost)
                       - d.act_cost - d.switch_harm_cost
                       - d.switch_harm_qaly * wtp, 2)
    return out


#: BROOKS 2022'S PUBLISHED THRESHOLDS, STATED (2026-11-23, lane B, B9). Read in the full text (PMID 35668003, PMC10496767, open access), 2020 USD, a
#: US healthcare perspective, a five-year horizon: genotyping before adjuvant chemotherapy for stage 3 colon cancer costs $78 more per person
#: screened and gains 0.0038 QALY ($20,506 per QALY); in one-way sensitivity analyses the ICER passes $50,000 per QALY once the assay costs more
#: than $286, and genotyping becomes dominant (cheaper and better) below $96 or once a toxicity hospitalization costs more than $27,778. The
#: modeled fee was the Medicare CLFS amount, $174.42.
DPYD_BROOKS_2020 = {
    "icer_per_qaly": 20_506.0, "incremental_cost": 78.0, "incremental_qaly": 0.0038, "wtp_per_qaly": 50_000.0,
    "assay_cost_icer_exceeds_wtp_above": 286.0, "assay_cost_dominant_below": 96.0,
    "hospitalization_cost_dominant_above": 27_778.0, "modeled_assay_fee": DPYD_TEST_FEE_2020,
    "prevalence_of_the_four_variants": 0.063, "sensitivity": 0.99,
}


def dpyd_cost_thresholds(wtp: float = _param_value("wtp_per_qaly")) -> dict:
    """Where Brooks's result stops holding, beside what THIS pathway charges, so the favorable assumption is stated and not buried.

    The thresholds are an ASSAY price per person screened. This pathway charges no assay (the genome is already sequenced); its `act_cost`
    is the cost of acting on a result, per carrier, so the two are not comparable one to one. Spread over the carriers a screen finds, an
    assay threshold is far larger per carrier than `act_cost`. The break-even at this engine's willingness to pay is DERIVED, from the source's
    own two published thresholds: they fall on one line, assay cost = (cost of everything but the assay, a saving) + incremental QALY x
    willingness to pay, which reproduces both ($96 at zero, $286 at $50,000); 0.0038 is published to two figures, so it is good to about 1.3%."""
    b = DPYD_BROOKS_2020
    d = next(p for p in DRUG_GENE_PATHWAYS if p.gene == "DPYD")
    saving = round(b["modeled_assay_fee"] - b["incremental_cost"], 2)               # what everything but the assay saves, per person screened
    line = lambda lam: round(saving + b["incremental_qaly"] * lam, 2)               # noqa: E731
    per_carrier = b["prevalence_of_the_four_variants"] * b["sensitivity"]
    inflate = lambda x: _usd2024(x, 2020)                                          # noqa: E731
    thresholds = ("assay_cost_icer_exceeds_wtp_above", "assay_cost_dominant_below", "hospitalization_cost_dominant_above", "modeled_assay_fee")
    return {
        "source": "Brooks GA et al., Clin Colorectal Cancer 2022;21(3):e189-e195, PMID 35668003, PMC10496767 (full text)",
        "published_2020_usd": {k: b[k] for k in thresholds},
        "price_year_usd": {k: inflate(b[k]) for k in thresholds},
        "derived": {
            "everything_but_the_assay_saves_2020_usd": saving,
            "line_reproduces_the_published_thresholds": abs(line(b["wtp_per_qaly"]) - b["assay_cost_icer_exceeds_wtp_above"]) < 1.0
                                                         and abs(line(0.0) - b["assay_cost_dominant_below"]) < 1.0,
            "breakeven_assay_cost_at_the_engines_wtp_price_year_usd": round(inflate(saving) + b["incremental_qaly"] * wtp, 2),
            "published_thresholds_per_detected_carrier_2020_usd": {k: round(b[k] / per_carrier, 2) for k in thresholds[:2] + thresholds[3:]},
        },
        "engine": {"act_cost_per_carrier": d.act_cost, "is_an_assay_price": False, "charged_per": "carrier who acts on a result"},
        "statement": (
            f"Brooks's result holds while the DPYD assay costs less than ${b['assay_cost_icer_exceeds_wtp_above']:,.0f} per person screened "
            f"(${inflate(b['assay_cost_icer_exceeds_wtp_above']):,.2f} in this engine's price year; $50,000 per QALY) and genotyping saves money "
            f"below ${b['assay_cost_dominant_below']:,.0f} (${inflate(b['assay_cost_dominant_below']):,.2f}); its fee was ${b['modeled_assay_fee']:,.2f}. "
            f"This pathway charges no assay, because the genome is already sequenced: it charges ${d.act_cost:,.0f} per carrier for acting on "
            f"the result, a different cost that the per-person thresholds do not bound. Spread over the carriers a screen finds "
            f"({b['prevalence_of_the_four_variants']:.1%} of patients, {b['sensitivity']:.0%} sensitivity), the ${b['assay_cost_icer_exceeds_wtp_above']:,.0f} "
            f"is about ${b['assay_cost_icer_exceeds_wtp_above'] / per_carrier:,.0f} per detected carrier, so ${d.act_cost:,.0f} sits far inside it; "
            f"for a person who had to BUY the assay, the per-person thresholds apply."),
    }


def dpyd_value_basis(called_rsids) -> tuple[bool, str]:
    """Whether a DPYD result books the pathway's value, from the variants the call rests on (rsIDs of the alleles carried).

    HapB3 ALONE books nothing: Henricks 2018 finds no measurable reduction in toxicity with its 25% dose cut (relative risk 1.69 guided against
    1.72 historical; OR 1.47, 95% CI 0.90 to 2.43, `DPYD_VARIANT_EFFECTS`), and the single pairing above describes the other three variants,
    not it. An effect no one measured books nothing: the rule the NUDT15 row follows. A genotype with any other variant, HapB3 or not,
    books as before. No variant called: the question does not arise, and True is returned."""
    carried = {str(r) for r in called_rsids or ()}
    if carried == {"rs56038477"}:
        return False, ("HapB3 alone: the dose reduction was not shown to reduce its toxicity (Henricks 2018: relative risk 1.69 with guided "
                       "dosing against 1.72 historical; OR 1.47, 95% CI 0.90 to 2.43), so no value is established for it. The clinical "
                       "recommendation stands; the money does not.")
    return True, ""


#: THE BAND. The base case above is the first-event effect on a lifetime horizon; this function lays out what the sign depends on, from
#: the same inputs, so the report can state a range rather than one sign. A cumulative-event analysis (first plus recurrent events,
#: Ingraham 2023: 7.0% against 4.5%, HR 0.61, 95% CI 0.41-0.89, P = .011, a Wei-Lin-Weissfeld marginal estimand) is a NAMED SCENARIO: it is a
#: prespecified secondary analysis on the same patients with no alpha hierarchy found, its composite is 44-49% severe recurrent ischemia
#: and no hard component is significant, so the effect gate is not flipped (`econ/intervention_effect.py`).
CLOPIDOGREL_CUMULATIVE_RISK = 0.070
CLOPIDOGREL_SURVIVOR_COST = _usd2024(147_343.0, 2023)     # Vilain 2026: discounted lifetime cost of a survivor after anterior STEMI, 2023 USD


def abacavir_switch_scenarios(wtp: float = _param_value("wtp_per_qaly")) -> dict:
    """NMB per HLA-B*57:01 carrier under each plausible switch regimen (review F14). The BASE stays Schackman's published 2006 gap; the
    others are US-priced (CMS NADAC) alternatives, because which regimen a clinician switches to decides the sign. Monthly figures are 30.44-day months of NADAC per-day prices; each is carried over the
    7.9 discounted years of first-line treatment. 2026 brand prices are in the price year and are not restated."""
    c = next(x for x in DRUG_GENE_PATHWAYS if x.gene == "HLA-B*57:01")
    n26 = NADAC_2026_09_23

    def nmb(per_month: float) -> float:
        act = ABACAVIR_HLA_TYPING_CLFS_81381 + per_month * 12 * _ANNUITY_7_9Y
        events = c.p_event_given_exposure * c.relative_risk_reduction
        dq = events * c.qaly_loss_per_event - c.switch_harm_qaly
        dc = act + c.switch_harm_cost - events * c.event_cost
        return round(dq * wtp - dc, 2)

    brand_single = round((n26["biktarvy_per_day"] - n26["triumeq_per_day"]) * _DAYS_PER_MONTH, 2)
    taf_backbone = round((n26["descovy_per_day"] - n26["abacavir_lamivudine_600_300_per_day"]) * _DAYS_PER_MONTH, 2)
    published_2006 = round(4 * inflate_usd(1.0, 2006), 2)
    events = c.p_event_given_exposure * c.relative_risk_reduction
    benefit = events * (c.qaly_loss_per_event * wtp + c.event_cost) - c.switch_harm_qaly * wtp - c.switch_harm_cost
    breakeven = round((benefit - ABACAVIR_HLA_TYPING_CLFS_81381) / (12 * _ANNUITY_7_9Y), 2)
    return {
        "switch_drug_per_month": {"generic_swap_2024": ABACAVIR_GENERIC_SWAP_PER_MONTH, "base_published_2006_restated": published_2006,
                                  "brand_single_tablet_biktarvy_for_triumeq_2026": brand_single,
                                  "brand_taf_backbone_descovy_for_generic_abc3tc_2026": taf_backbone},
        "nmb_per_carrier": {"base_published_2006_restated": nmb(published_2006),
                            "generic_swap_2024": nmb(ABACAVIR_GENERIC_SWAP_PER_MONTH),
                            "brand_single_tablet_biktarvy_for_triumeq_2026": nmb(brand_single),
                            "brand_taf_backbone_descovy_for_generic_abc3tc_2026": nmb(taf_backbone)},
        "breakeven_extra_drug_cost_per_month": breakeven,
    }


def clopidogrel_lifetime_scenarios(wtp: float = _param_value("wtp_per_qaly")) -> dict:
    """Payoff per carrier of genotype-guided escalation on the lifetime event, across the effect that is assumed and the cost rule."""
    c = next(p for p in DRUG_GENE_PATHWAYS if p.gene == "CYP2C19")
    n = sum(v[0] for v in CLOPIDOGREL_COMPONENTS.values())
    death_share = CLOPIDOGREL_COMPONENTS["cv_death"][0] / n

    def nmb(risk: float, hr: float, survivor_cost: bool = False) -> float:
        events = risk * (1.0 - hr)
        dq = events * c.qaly_loss_per_event - c.switch_harm_qaly
        dc = c.act_cost + c.switch_harm_cost - events * c.event_cost
        if survivor_cost:
            dc += events * death_share * CLOPIDOGREL_SURVIVOR_COST
        return round(dq * wtp - dc, 2)

    def nmb_with_nonfatal_qaly(q_nonfatal: float) -> float:
        """The base payoff if the decrement of a non-fatal MI or stent thrombosis fades instead of lasting every discounted life-year."""
        comps = dict(CLOPIDOGREL_COMPONENTS)
        for k in ("mi", "stent_thrombosis"):
            comps[k] = (comps[k][0], q_nonfatal, comps[k][2])
        qpe = sum(v[0] / n * v[1] for v in comps.values())
        events = c.p_event_given_exposure * c.relative_risk_reduction
        dq = events * qpe - c.switch_harm_qaly
        dc = c.act_cost + c.switch_harm_cost - events * c.event_cost
        return round(dq * wtp - dc, 2)

    def break_even(risk: float, hr: float) -> float:
        """The lifetime QALY per cardiovascular death at which the payoff is zero, the other components unchanged."""
        events = risk * (1.0 - hr)
        rest = c.qaly_loss_per_event - death_share * CLOPIDOGREL_COMPONENTS["cv_death"][1]
        need = (c.act_cost + c.switch_harm_cost - events * c.event_cost) / wtp + c.switch_harm_qaly
        return round((need / events - rest) / death_share, 2)

    def nmb_with(stroke_qaly: float | None = None, act_cost: float | None = None, switch_harm_cost: float | None = None) -> float:
        comps = dict(CLOPIDOGREL_COMPONENTS)
        if stroke_qaly is not None:
            comps["stroke"] = (comps["stroke"][0], stroke_qaly, comps["stroke"][2])
        qpe = sum(v[0] / n * v[1] for v in comps.values())
        events = c.p_event_given_exposure * c.relative_risk_reduction
        dq = events * qpe - c.switch_harm_qaly
        dc = (c.act_cost if act_cost is None else act_cost) + (c.switch_harm_cost if switch_harm_cost is None else switch_harm_cost) - events * c.event_cost
        return round(dq * wtp - dc, 2)

    first, cum = c.p_event_given_exposure, CLOPIDOGREL_CUMULATIVE_RISK
    return {
        "events_averted_first_event": round(first * c.relative_risk_reduction, 5),
        "events_averted_cumulative": round(cum * (1 - 0.61), 5),
        "base_first_event_hr_0_66": nmb(first, 0.66),
        "base_counting_survivor_costs": nmb(first, 0.66, True),
        # THE SIGN DEPENDS ON HOW LONG A NON-FATAL EVENT'S DECREMENT LASTS (review F9): 0.12 for every discounted life-year gives the base;
        # 0.12 in year one and 0.04 afterwards (the research's low alternative, 0.577 QALY) lowers it.
        "base_if_nonfatal_decrement_fades_0_577": nmb_with_nonfatal_qaly(0.577),
        # THE TWO OTHER DECISIONS OF 2026-10-15 (stroke QALY, uptake costing), each undone alone:
        "base_with_the_old_stroke_default_2_0": nmb_with(stroke_qaly=2.0),
        "base_with_unscaled_stroke_2_82": nmb_with(stroke_qaly=0.20 * 14.12),
        "base_charging_the_act_cost_at_100_percent": nmb_with(act_cost=CLOPIDOGREL_ACT_COST_FULL),
        # THE 2024 RESTATEMENT (review F10, 2026-10-16), undone alone: Limdi's 2016 act cost and switch harm as published
        "base_with_the_2016_act_cost_and_harm_unrestated": nmb_with(
            act_cost=round(CLOPIDOGREL_ACT_COST_FULL_2016 * CLOPIDOGREL_TICAGRELOR_UPTAKE, 2),
            switch_harm_cost=CLOPIDOGREL_SWITCH_HARM_COST_2016),
        "first_event_hr_0_43_lower_ci": nmb(first, 0.43),
        "first_event_hr_1_02_upper_ci": nmb(first, 1.02),
        "scenario_cumulative_hr_0_61": nmb(cum, 0.61),
        "scenario_cumulative_counting_survivor_costs": nmb(cum, 0.61, True),
        "cumulative_hr_0_41_lower_ci": nmb(cum, 0.41),
        "cumulative_hr_0_89_upper_ci": nmb(cum, 0.89),
        "one_year_limdi_for_comparison": -3_418.54,       # the old base case: 0.12 QALY and $27,840 per event, same effect
        "break_even_qaly_per_cv_death_first_event": break_even(first, 0.66),
        "break_even_qaly_per_cv_death_cumulative": break_even(cum, 0.61),
    }


PATHWAYS_BY_GENE: dict[str, tuple[DrugGenePathway, ...]] = {}
for _p in DRUG_GENE_PATHWAYS:
    PATHWAYS_BY_GENE[_p.gene] = PATHWAYS_BY_GENE.get(_p.gene, ()) + (_p,)


def decisions_by_gene(pathways=DRUG_GENE_PATHWAYS,
                      secondary: dict[str, tuple[str, ...]] | None = None
                      ) -> dict[str, tuple[str, ...]]:
    """Every declared decision each gene informs, from both registries, in
    declaration order (the gene upper-cased)."""
    out: dict[str, list[str]] = {}
    pairs = [(p.gene, p.economic_benefit_id) for p in pathways]
    pairs += [(g, d) for d, gs in (SECONDARY_DECISIONS if secondary is None
                                   else secondary).items() for g in gs]
    for g, d in pairs:
        seen = out.setdefault(g.strip().upper(), [])
        if d not in seen:
            seen.append(d)
    return {g: tuple(ds) for g, ds in out.items()}


def secondary_gene_view(by_gene: dict[str, tuple[str, ...]],
                        secondary: dict[str, tuple[str, ...]] | None = None
                        ) -> dict[str, str]:
    """`SECONDARY_BENEFIT_IDS`: each secondary gene that informs exactly one
    declared decision, mapped to it."""
    return {g: d for d, gs in (SECONDARY_DECISIONS if secondary is None
                               else secondary).items() for g in gs
            if by_gene.get(g.strip().upper()) == (d,)}


DECISIONS_BY_GENE: dict[str, tuple[str, ...]] = decisions_by_gene()
SECONDARY_BENEFIT_IDS.update(secondary_gene_view(DECISIONS_BY_GENE))


def benefit_id_for(gene: str, drug: str = "") -> str:
    """The declared decision id for a gene and the drug its finding is about,
    or "" when none is declared.

    THE DRUG DECIDES WHICH DECISION. A gene can inform several drug decisions,
    so the drug is matched against each decision's `DECISION_DRUG_TERMS`:

      * the gene informs no declared decision: "" (no id is invented);
      * a drug is named: the one decision of this gene whose words appear in
        it. "" when none does, because an undeclared decision stays undeclared
        instead of being booked under another decision of the same gene, and
        "" when more than one does;
      * no drug is named: the gene's decision when it informs exactly one, and
        "" when it informs several, because which one cannot be told.
    """
    decisions = DECISIONS_BY_GENE.get((gene or "").strip().upper(), ())
    if not decisions:
        return ""
    caption = (drug or "").strip().lower()
    if not caption:
        return decisions[0] if len(decisions) == 1 else ""
    hits = [d for d in decisions
            if any(t in caption for t in DECISION_DRUG_TERMS.get(d, ()))]
    return hits[0] if len(hits) == 1 else ""


def is_actionable_phenotype(pathway: DrugGenePathway, phenotype: str) -> bool:
    p = (phenotype or "").strip()
    if not p:
        return False
    return any(a.lower() in p.lower() or p.lower() in a.lower()
               for a in pathway.actionable_phenotypes)


def spec_for(pathway: DrugGenePathway, *, methodology_authorized: bool = False
             ) -> PathwaySpec:
    """Build the gateway spec for one drug-gene pathway.

    `context_requirement` names the drug, which is what makes the value
    conditional until a medication context says otherwise. `trigger_probability`
    is left None on purpose: the population `p_rx` is not this person's
    probability of needing the drug, and supplying it here would convert a
    documented population figure into an invented individual one.
    """
    from pgx.state import PGX_CAPABILITY

    cap = PGX_CAPABILITY.get(pathway.gene)
    fit = pathway.parameter_fit
    if cap is not None and cap.detection is CapabilityState.UNSUPPORTED:
        # Capability is checked by the gateway too; reflecting it in the fit
        # keeps a spec from claiming more than its gene can support.
        fit = ParameterFit.NOT_APPLICABLE
    # NO PARAMETER, NO PAYOFF -- not even a conditional one. The gateway
    # refuses a MISSING fit once the drug is in play, but a payoff reported
    # while the drug is NOT in play is computed from these fields first, and
    # NUDT15's held-at-0.0 effect came out as "acting costs $100 and buys
    # nothing". With no applicable parameter the arms are left unset, so the
    # conditional payoff is absent rather than negative.
    _priced = fit.supports_value_alone or fit in (
        ParameterFit.DISEASE_POPULATION_PROXY, ParameterFit.GENERIC_PROXY)

    return PathwaySpec(
        clinical_pathway_id=pathway.clinical_pathway_id,
        economic_benefit_id=pathway.economic_benefit_id,
        mechanism=ValueMechanism.PHARMACOGENOMIC,
        arm=EconArm.INDIVIDUAL_HEALTH,
        owner=PathwayOwner.PGX,
        clinical_state=ClinicalState.PGX,
        actionability=Actionability.GUIDELINE_INDICATED,
        parameter_fit=fit,
        parameter_set=f"pgx:{pathway.gene}:{_slug(pathway.drug)}",
        context_requirement=ContextRequirement(
            medication=pathway.drug,
            description=f"{pathway.drug} is prescribed or being contemplated"),
        disease=pathway.avoided_event,
        intervention=f"genotype-guided: {pathway.alternative}",
        comparator=f"standard prescribing of {pathway.drug}",
        target_population=f"{pathway.gene} actionable phenotype facing a "
                          f"{pathway.drug} prescribing decision",
        cost_intervention=pathway.cost_intervention if _priced else None,
        cost_comparator=pathway.cost_comparator if _priced else None,
        qaly_intervention=pathway.qaly_intervention if _priced else None,
        qaly_comparator=pathway.qaly_comparator if _priced else None,
        baseline_event_probability=pathway.p_event_given_exposure,
        relative_effect=(pathway.relative_risk_reduction if _priced
                         else None),
        trigger_probability=None,
        trigger_probability_source="",
        methodology_authorized=methodology_authorized,
        source_ids=(pathway.source, pathway.guideline),
        assumptions=(
            f"figures are per person facing a {pathway.drug} prescribing "
            f"decision, not per person sequenced",
            f"population prescription probability {pathway.population_p_rx} "
            f"is documented and NOT used as this individual's trigger "
            f"probability",
            "avoided event costs enter as a lower comparator-relative cost "
            "under the incremental convention, not as an added benefit",
        ),
        notes=pathway.note)


def summary_table() -> list[dict]:
    """The chain and the resulting payoff, per pathway."""
    from econ.pathways.pathway import (DEFAULT_WTP_PER_QALY, incremental_cost,
                              incremental_qaly, net_monetary_benefit)
    rows = []
    for p in DRUG_GENE_PATHWAYS:
        ic = incremental_cost(p.cost_intervention, p.cost_comparator)
        iq = incremental_qaly(p.qaly_intervention, p.qaly_comparator)
        # A pathway whose parameter is MISSING has no payoff, not a zero one:
        # NUDT15's effect is held at 0.0 only so nothing is claimed, and
        # pricing that would report acting as costing $100 and buying nothing.
        priced = p.parameter_fit.supports_value_alone
        rows.append({
            "gene": p.gene, "drug": p.drug,
            "benefit_id": p.economic_benefit_id,
            "p_event": p.p_event_given_exposure,
            "rrr": p.relative_risk_reduction if priced else None,
            "event_cost": p.event_cost,
            "incremental_cost": round(ic, 2) if priced else None,
            "incremental_qaly": round(iq, 4) if priced else None,
            "nmb_if_triggered": round(
                net_monetary_benefit(iq, ic, DEFAULT_WTP_PER_QALY), 2)
            if priced else None,
            "parameter_fit": p.parameter_fit.value,
            "population_p_rx": p.population_p_rx,
            "source": p.source,
        })
    return rows


# ══════════════════════════════════════════════════════════════════════════
# CANONICAL CAUSAL-ECONOMIC IDENTITY FOR THE PGX DECISIONS
#
# KEYED ON THE DECISION ID, NOT THE GENE. That is not a stylistic
# choice: a gene-keyed table is the defect this closes, and a table
# keyed on the decision cannot reintroduce it no matter who edits it.
# CYP2C9 and VKORC1 reach `benefit:pgx:warfarin_dosing` through
# `SECONDARY_DECISIONS`; TPMT and NUDT15 reach the thiopurine id
# through their own `DrugGenePathway`s. Both pairs then find ONE entry
# here.
#
# WHY THESE IDS ARE AUTHORED RATHER THAN LOOKED UP. `DrugGenePathway`
# already declares `avoided_event`, but its values are prose -- "severe
# or fatal fluoropyrimidine toxicity (myelosuppression, mucositis,
# diarrhea)". Prose is not an identity: it cannot be compared, and it
# changes when someone improves the wording. These slugs restate the
# SAME declared clinical content in a stable form. Nothing new is
# asserted about what the intervention does or what it prevents.
#
# The intervention is the MANAGEMENT CHANGE, not the gene and not the
# test. "genotype_guided_warfarin_dosing" names a dosing strategy; a
# reader can say what the comparator is. "CYP2C9" names neither.
#
# Contract: §7.3, §7.4 of docs/evidence/D15-AGGREGATION-SPEC.md
# ══════════════════════════════════════════════════════════════════════════

#: decision id -> (intervention_id, clinical_outcome_id)
DECISION_IDENTITY: dict[str, tuple[str, str]] = {
    "benefit:pgx:clopidogrel": (
        "genotype_guided_antiplatelet_selection",
        "stent_thrombosis_or_major_adverse_cardiac_event"),
    "benefit:pgx:abacavir": (
        "genotype_guided_abacavir_avoidance",
        "abacavir_hypersensitivity_reaction"),
    "benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine": (
        "genotype_guided_fluoropyrimidine_dosing",
        "fluoropyrimidine_severe_toxicity"),
    "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine": (
        "genotype_guided_thiopurine_dosing",
        "thiopurine_severe_myelosuppression"),
    "benefit:pgx:warfarin_dosing": (
        "genotype_guided_warfarin_dosing",
        "warfarin_major_bleeding"),
    "benefit:pgx:irinotecan_dosing": (
        "genotype_guided_irinotecan_dosing",
        "irinotecan_grade_3_4_neutropenia"),
    "benefit:pgx:tacrolimus_dosing": (
        "genotype_guided_tacrolimus_dosing",
        "tacrolimus_acute_graft_rejection"),
    "benefit:pgx:simvastatin_myopathy_avoidance": (
        "genotype_guided_statin_selection",
        "statin_associated_myopathy"),
    # The pair the modeled total already authored for this decision (`modeled_identity`), now read from here, and the one the producer attribution
    # states for the HLA-B*58:01 row. "Severe cutaneous reaction", not "SJS/TEN": the guideline's outcome is the allopurinol hypersensitivity
    # syndrome, which includes DRESS. Like every id in this table, the pair is a stable restatement of what the decision's own row declares.
    "benefit:pgx:allopurinol": (
        "genotype_guided_allopurinol_avoidance",
        "allopurinol_severe_cutaneous_reaction"),
    # SPLIT IN LANE B, B17. CYP2D6 used to carry ONE id,
    # `benefit:pgx:codeine_antidepressant_metabolism`, that lumped codeine
    # analgesia and tricyclic antidepressant dosing: same gene and mechanism,
    # different comparator, population and outcome. Each now has its own
    # identity, the pair the headline model already uses for opioids
    # (`econ/qualification/modeled_identity.py`: opioid analgesia) and a
    # tricyclic pair of its own. Neither is PRIMARY-admissible: no comparator
    # passes `comparator_admissibility.may_promote`, which a test holds.
    "benefit:pgx:codeine_tramadol_analgesia": (
        "genotype_guided_opioid_selection",
        "opioid_analgesic_failure_or_toxicity"),
    "benefit:pgx:tricyclic_dosing": (
        "genotype_guided_tricyclic_dosing",
        "tricyclic_dose_related_toxicity_or_nonresponse"),
}

#: Decision ids that merge more than one drug decision. A merged
#: identity is deduplicated correctly but describes a union, so it is
#: not admissible as a PRIMARY credit until split. Empty since the CYP2D6
#: decision was split; the retired id is kept below so it still fails closed.
LUMPED_DECISIONS: dict[str, str] = {}

#: Decision ids that were retired by a split. A row that still carries one is
#: UNRESOLVABLE, not assigned to either successor: it has no identity and
#: `is_lumped` still answers True, so a guard keyed on it keeps refusing it.
RETIRED_LUMPED_DECISIONS: dict[str, tuple[str, ...]] = {
    "benefit:pgx:codeine_antidepressant_metabolism": (
        "benefit:pgx:codeine_tramadol_analgesia", "benefit:pgx:tricyclic_dosing"),
}


#: Other spellings of a declared decision, so a guard keyed on one of
#: them is not silently bypassed by a row carrying another. The
#: portfolio registry's clinical pathway id for the tricyclic decision is
#: `pathway:pgx:tricyclic_dosing`; the spelling `benefit:pgx:codeine_antidepressants`
#: is the retired lumped id's, and it maps to it (still unresolvable).
DECISION_ALIASES: dict[str, str] = {
    # the HLA producer keys its row on allele and drug, whatever the typing method (`core/hla_state.canonical_hla_benefit_id`): the same decision
    "benefit:hla:HLA-B*58:01:allopurinol": "benefit:pgx:allopurinol",
    "pathway:pgx:tricyclic_dosing": "benefit:pgx:tricyclic_dosing",
    "benefit:pgx:codeine_antidepressants":
        "benefit:pgx:codeine_antidepressant_metabolism",
}


def canonical_decision(decision_id: str) -> str:
    """The one spelling `DECISION_IDENTITY` and `LUMPED_DECISIONS` use."""
    return DECISION_ALIASES.get(decision_id, decision_id)


def is_lumped(decision_id: str) -> bool:
    """Spelling-robust. A lump guard keyed on one spelling is a guard
    that an alternate spelling walks straight past -- and the
    alternate spelling is the one the portfolio registry uses."""
    canonical = canonical_decision(decision_id)
    return canonical in LUMPED_DECISIONS or canonical in RETIRED_LUMPED_DECISIONS


def decision_identity(decision_id: str) -> tuple[str, str] | None:
    """(intervention_id, clinical_outcome_id) for a decision, or None.

    Returns None rather than a guess. A caller that cannot resolve an
    identity must fail closed, and a fallback here would put the guess
    somewhere no reviewer would look for it.
    """
    return DECISION_IDENTITY.get(canonical_decision(decision_id))


def audit_decision_identity() -> dict:
    """Which declared PGx decisions have a canonical identity, and
    which genes converge on each.

    SCOPE, STATED BECAUSE THIS FUNCTION PREVIOUSLY OVERSTATED IT. Its
    inputs are `SECONDARY_DECISIONS` and `DRUG_GENE_PATHWAYS` and
    nothing else. It therefore cannot see `GENE_ANCHORS`,
    `gene_to_pathway`, `PRS_ECONOMICS`, `EXPANDED_PGS_ECONOMICS`,
    `PHEWAS_CATEGORY_ECONOMICS` or `MR_OUTCOME_COSTS` -- which is to
    say it cannot see the monogenic, polygenic, PheWAS or
    Mendelian-randomization convergences at all. The familial
    hypercholesterolemia trio and the HBOC genes are absent from this
    audit.

    So the convergence count is a regression for the PGx decisions
    only: if warfarin or the thiopurines ever show one gene, that
    double-count is back. It is not, and must not be read as, a
    portfolio-wide convergence check."""
    from collections import defaultdict
    genes: dict[str, list[str]] = defaultdict(list)
    for d, gs in SECONDARY_DECISIONS.items():
        genes[d].extend(gs)
    for p in (DRUG_GENE_PATHWAYS.values()
              if isinstance(DRUG_GENE_PATHWAYS, dict)
              else DRUG_GENE_PATHWAYS):
        genes[p.economic_benefit_id].append(p.gene)
    declared = set(genes)
    return {
        "decisions_declared": sorted(declared),
        "decisions_with_identity": sorted(declared & set(DECISION_IDENTITY)),
        "decisions_without_identity": sorted(declared - set(DECISION_IDENTITY)),
        "genes_per_decision": {k: sorted(v) for k, v in sorted(genes.items())},
        "converging_decisions": {k: sorted(v) for k, v in sorted(genes.items())
                                 if len(v) > 1},
        "lumped": sorted(LUMPED_DECISIONS),
        "retired_lumped": sorted(RETIRED_LUMPED_DECISIONS),
    }
