# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Reproductive value of carrier status, reported as its own arm.

This engine deliberately refuses to add reproductive outcomes to an
individual's net monetary benefit, and that refusal is correct: the benefit of
knowing you carry a recessive variant accrues to a child who does not exist
yet, not to you. Adding it to your NMB would answer a question nobody asked.

But refusing to add it to the individual arm is not the same as refusing to
compute it, and the engine had been doing the second thing while claiming the
first. Reproductive-outcome monetization is not a gap in the literature — it
is standard practice, and the results are unusually strong:

  * Schofield et al., Genet Med 2023 (PMID 36789890) — a 300-gene panel,
    microsimulation on Australian census data. Expanded reproductive carrier
    screening was **cost saving** against no population screening, and cost
    effective against 3-condition screening at **AUD 6,287/QALY**. Cost AUD
    595 per couple screened. Projected to avert **one third of affected
    births** in a single birth cohort and reduce lifetime health service
    spending by AUD 632 million.
  * Schofield et al., Eur J Hum Genet 2025 (PMID 40240435) — 569 conditions.
    **Cost saving** against every comparator, from both health-service and
    societal perspectives. Affected births averted in one cohort rise from 84
    with 3-gene screening to **2,067 (95% CI 1,808-2,376)**.
  * Ontario Health, Ont Health Technol Assess Ser 2023 (PMID 37637488) — a
    provincial HTA of carrier screening programs including cystic fibrosis and
    the hemoglobinopathies.

That matters because it inverts the usual shape of genomic value. Pathogenic
ACMG secondary findings turn up in roughly 1.3% of unselected adults, so their
expected value is small however large the payoff. Recessive carrier status is
common — the whole point of an expanded panel — so the reproductive arm has a
high probability of yielding something. It is the one category in a whole
genome where the yield is high AND the published economics are cost-saving.

## What this module does and does not claim

It is reported SEPARATELY and never summed into the individual's NMB. Two
different beneficiaries, two arms, stated as such. The engine's existing
refusal (`_is_reproductive_action`) stays exactly as it is.

The arm is also conditional in a way the individual arm is not: it is worth
nothing to someone not planning a pregnancy, and its magnitude depends on the
partner's carrier probability, which depends on ancestry. Carrier frequency
varies more than tenfold across populations for several of these genes, so a
single population-average figure would be wrong for almost everyone.
"""

from __future__ import annotations

# Restructure Phase 5: `econ.reproductive_value` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402

if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.reproductive_value"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "reproductive_value", _sys.modules[__name__])

import functools
from dataclasses import dataclass, replace

from econ.parameters import currency as _currency
from econ.parameters.params import value as _param_value
from econ.pathways.reproductive import ivf_pgt_cost as _ivf

# ── Uptake cascade, from the published microsimulation ────────────────────────
# Schofield 2023 reports one third of affected births averted at a 50% RCS
# uptake rate. Conditional on a couple actually being screened, that is
# 0.333 / 0.50 = 0.667 averted. Labeled `derived_from_published` rather than
# `published`, because the division is ours: the paper reports the population
# aggregate and the uptake, not the conditional.
P_AVERT_GIVEN_SCREENED = 0.667
P_AVERT_BASIS = "derived_from_published"
P_AVERT_SRC = "Schofield et al. (2023) Genet Med — expanded RCS microsimulation"

# Mendelian, and the one parameter here that needs no citation.
P_AFFECTED_BOTH_CARRIERS = 0.25

# AUD 595 per couple screened (Schofield 2023), in the price year's US dollars by the one convention every converted figure
# follows (`econ.parameters.currency`: the G.5A 2023 annual average, then CPI-U medical care; decision D-038). It was
# 595 x an assumed 0.65 USD/AUD with no inflation, $386.75, until 2026-11-19 (HEOR-RWE review 2026-11-18, L2-03). It moves
# the result by under a percent because the cost is two orders below the averted value.
COST_PARTNER_SCREEN_CONVERSION = _currency.to_usd(595.0, "AUD", 2023)
COST_PARTNER_SCREEN_USD = COST_PARTNER_SCREEN_CONVERSION.value
COST_BASIS = "published_cost_converted_at_g5a_and_restated"


# ── The cost of ACTING, which is not the cost of finding out ─────────────────
# THE DEFECT THIS CLOSES. `expected_qaly` and `expected_cost_averted` are both
# scaled by P_AVERT_GIVEN_SCREENED -- the share of affected births a screening
# program prevents. Preventing them is neither free nor passive: it takes IVF
# with preimplantation genetic diagnosis, prenatal diagnosis with a decision
# following it, donor gametes, or forgoing conception. Not one of those carries
# a cost anywhere in this repository. So `nmb` booked the whole benefit of
# averting while charging only COST_PARTNER_SCREEN_USD: $386.75 for finding
# out, and nothing at all for acting.
#
# IT IS THE SAME SHAPE AS THE HFE DEFECT. `econ/hfe_iron_pathways.py` books
# phlebotomy's treatment effect while subtracting only the surveillance assay,
# and `econ/hfe_joint_decision.py` answers it by refusing to invent the missing
# price and reporting the price at which the decision turns over instead. This
# module now does the same thing, for the same reason.
#
# `econ/reproductive_canonical.py` already names this gap in prose -- its
# `_range.why_no_reference` lists "IVF/PGT intervention cost would lower it"
# among the components missing in both directions -- but that is the
# componentized path. The legacy single-figure path here booked straight
# through it, and unlike HFE this one was LIVE: $29,048.34 in `build_payload()`.
# ── A condition that is monitored, not averted (hereditary hemochromatosis, 2026-10-13) ─────────────────────────────────────────────────
# Two carriers of HFE C282Y have a one-in-four chance, with each pregnancy, of a C282Y homozygous child. Nobody avoids that birth: iron overload is
# treatable by venesection and only about 28% of homozygous men and 1% of women develop disease (Allen 2008, PMID 18199861). What the carrier couple's
# knowledge buys is that the child is TESTED and, if a boy, MONITORED from adulthood, instead of being found after organ damage (usual care finds about
# 12% of homozygous men by age 57, PMID 38479735). The old finding priced it as an averted birth with a placeholder (60,000 dollars and 1.5 QALY, "pre-modulator
# era") and the 0.667 averting uptake of Schofield 2023, which describes carrier screening for conditions people avoid. This pathway uses the pediatric
# registry's row for a boy identified at birth (ped111: QALY and payer cost per boy, econ/pediatric_models_hh.py), times the chance the couple has one.
#   per pregnancy = P(partner carries) x 0.25 x P(boy) x [QALY per boy x WTP - payer cost per boy] - the partner's HFE test.
# The boy's value already contains the chance that the result is kept and acted on (labs 68.8%, PMID 37870835; childhood retention assumed 0.5).
MONITOR_PATHWAYS = {
    "HFE": {
        "registry_id": "ped111",
        "condition": "Hereditary hemochromatosis (HFE C282Y/C282Y), a boy identified and monitored",
        "p_valued_sex": 0.5,
        "p_valued_sex_basis": ("boys only: the source gives no usable value for girls (Allen 2008: disease in 1.2% of homozygous women); a sex ratio at birth "
                               "of about 1.05 would give 0.512, not applied"),
        "partner_test_usd": 65.36,
        "partner_test_src": "CPT 81256 HFE gene analysis, CY2026 Medicare Clinical Laboratory Fee Schedule national limit $65.36 [web:cms-clfs-2026]",
        "src": "de Graaff 2017 Markov model (PMID 29442300) re-run at 3% (econ/hfe_degraaff2017.py); Geisinger MyCode result follow-up (PMID 37870835); "
               "registry row ped111 (docs/research/pediatric/hh/)",
    },
}

# THE PRICE IS REGISTERED (2026-11-24, lane B, B11). `econ/pathways/reproductive/ivf_pgt_cost.py` carries the cost of one use of the averting pathway: IVF with PGT-M to one unaffected live
# birth, Combs 2023 (PMID 37719105), restated to the price year. It is an UPPER BOUND for the pathway mix (IVF with PGT-M is the costliest route and every averting couple is charged it), so the net
# figure below is a LOWER BOUND, and the arm says so. What stays unsourced is the mix itself; the text that follows is kept because it states what the figure does and does not settle, and it is the
# text a payload carries whenever no price is registered.
AVERT_COST_USD: float | None = _ivf.COST_PER_USE_USD
AVERT_COST_BASIS = _ivf.BASIS
AVERT_COST_UNSOURCED = (
    "(THIS IS THE TEXT USED WHEN NO PRICE IS REGISTERED. Since 2026-11-24 one is: ivf_pgt_cost, an upper bound, so a net figure is a lower bound.) "
    "BENEFIT OF AVERTING BOOKED, COST OF AVERTING NOT CHARGED -- so no net "
    "figure is published. P_AVERT_GIVEN_SCREENED scales both the QALY and "
    "the cost-averted terms, and the pathways that produce that aversion "
    "(IVF with preimplantation genetic diagnosis, prenatal diagnosis with a "
    "decision following it, donor gametes, or forgoing conception) have no "
    "cost registered anywhere in this repository. Charging the partner "
    "panel and nothing else prices finding out and not acting. "
    "WHAT WOULD SETTLE IT: a cost per averted affected birth for the "
    "PATHWAY MIX a screened at-risk couple actually uses, in a stated year "
    "and currency. The mix matters more than any single price -- IVF+PGD "
    "and forgoing conception differ by tens of thousands of dollars, and "
    "Schofield 2023 does not say which of them produced its 0.667. Until "
    "then `breakeven_avert_cost` is reported in place of a net figure: the "
    "most the averting pathway could cost before the decision turns over.\n\n"
    "CITATION FORMAT. Figures quoted from other papers are written "
    "'N USD' rather than with a dollar sign. The dollar sign is reserved "
    "for money THIS engine computed and placed in the payload, because "
    "test_econ_report::test_every_displayed_dollar_exists_in_the_payload "
    "scrapes rendered HTML for $-figures and requires each to trace to a "
    "payload value. A cited result is not a payload value, and it should "
    "not look like one.\n\n"
    "WHAT IS NOW KNOWN ABOUT THE SIGN (added 2026-09-22). The mix is still "
    "unsourced and no cost is charged below. But PMID:37719105 (F&S Reports "
    "2023) is a Markov cost-utility model for SICKLE CELL that INCLUDES the "
    "full IVF+PGT-M acting cost and still reports an incremental saving of "
    "137,594 USD with 1.96 QALYs gained, IVF+PGT-M being optimal in 93.17% of "
    "iterations. IVF+PGT-M is the MOST expensive of the four pathways named "
    "above -- prenatal diagnosis, donor gametes and forgoing conception all "
    "cost less -- so for that one condition the pathway cost is bounded well "
    "below the breakeven, and the mix cannot flip the sign.\n\n"
    "THIS IS NOT A LICENCE TO CHARGE A NUMBER. One condition is not the "
    "panel: SCD's averted cost is unusually large (1.65 million USD lifetime, "
    "PMID:35575558), so a pathway cost that is negligible against it may not "
    "be negligible against a cheaper condition. What it licenses is reading "
    "`breakeven_avert_cost` against a real upper bound rather than against "
    "nothing.")




# ── Averted-outcome magnitudes ───────────────────────────────────────────────
# WHY THIS TABLE EXISTS. `CARRIER_ECONOMICS` prices an affected child with
# cystic fibrosis at outcome_affected $300,000 and qaly_affected 5.0, i.e.
# $800,000 at a $100,000 threshold. A single CF modulator costs roughly
# $300,000 PER YEAR at US list, so the registered lifetime figure is exceeded
# by about three years of one drug. Those numbers are placeholders from before
# the modulator and gene-therapy era, and every reproductive figure built on
# them was an order of magnitude low.
#
# The costs below are DOCUMENTED LIST PRICES, which is deliberate: a list price
# is a published market fact carrying no epidemiology, the same class of
# evidence as the CMS fee schedule in `econ/test_substitution.py` and the most
# defensible kind of number in this engine. Counting averted treatment cost as
# a benefit is exactly the published method -- Schofield 2023 reports expanded
# screening reducing lifetime health service spending by AUD 632 million and
# concludes it is cost saving.
#
# THE LIST-PRICE CAVEAT IS LOAD-BEARING. The therapy term dominates every row
# it appears in, and payers do not pay list. `net_price_factor` scales it; the
# default of 1.0 is the list-price upper bound and should be reported as such,
# with a lower scenario beside it. A confidential net price is not a number
# this repo can source, so it is exposed as a lever rather than guessed at.
_ANNUITY_YEARS_BASIS = "assumption"

@dataclass(frozen=True)
class AvertedOutcome:
    condition: str
    annual_therapy_usd: float      # 0 when the cost is one-time or none exists
    therapy_years: int
    one_time_therapy_usd: float
    qaly_per_year_lost: float
    years_lost: int
    cost_src: str
    cost_tier: str
    #: The price year of the cost terms, restated to the price year in `averted_value` (decision D-038; review 2026-11-18,
    #: L2-03). None where no year is stated for the figure: it is carried as typed, and `UNDATED_COST_REASON` says why.
    price_year: int | None = None


#: The rows with a cost and no stated price year, carried as typed. HBB's and SMN1's are the gene-therapy list prices whose
#: role, the primary figure or a scenario beside the claims-cost record, is not yet settled (HEOR-RWE review, L2-03).
UNDATED_COST_REASON = {
    "SMN1": "the onasemnogene list price is typed without a price year (the canonical SMN1 record carries $2,125,000 at 2019)",
    "HBB": "the exagamglogene list price is typed without a price year",
}


AVERTED_OUTCOMES: dict[str, AvertedOutcome] = {
    "CFTR": AvertedOutcome(
        "cystic fibrosis", 300_000.0, 50, 0.0, 0.65, 30,
        "US list price of elexacaftor-tezacaftor-ivacaftor; modulator-era "
        "cost-effectiveness reviewed in PMID:41290032, which reports ICERs of "
        "US$378,503 to US$4,898,079 per QALY across six jurisdictions. 2025 "
        "price year, as the canonical CFTR record states for the same list price",
        "published_list_price", price_year=2025),
    "SMN1": AvertedOutcome(
        "spinal muscular atrophy", 0.0, 0, 2_100_000.0, 1.00, 70,
        "US list price of onasemnogene abeparvovec, a one-time gene therapy. "
        "Newborn-screening cost-effectiveness in PMID:42233939 (USD 70,283 "
        "per QALY lifetime, payer perspective). Untreated type 1 is fatal in "
        "infancy, so the QALY term is a full discounted life expectancy",
        "published_list_price"),
    "HBB": AvertedOutcome(
        "sickle cell disease", 0.0, 0, 2_200_000.0, 0.30, 20,
        "US list price of exagamglogene autotemcel, a one-time gene therapy",
        "published_list_price"),
    # PAH: the estimand-interesting row. US newborn screening plus early
    # dietary treatment very largely prevents the intellectual disability
    # that defines untreated PKU, so averting a PKU birth averts TREATMENT
    # COST and not health loss. The QALY term is therefore deliberately near
    # zero -- which is a claim, not a gap -- and the cost term is a real
    # claims-derived figure rather than a list price.
    "PAH": AvertedOutcome(
        "phenylketonuria", 37_949.0, 65, 0.0, 0.02, 20,
        "Age-weighted mean annual medical expenditure from PMID:31660292 "
        "(US privately-insured claims): $19,057 ages 0-11 (n=396), $54,147 "
        "ages 12-17 (n=140), $40,705 adults (n=454); weighted across 0-64 as "
        "(12*19057 + 6*54147 + 47*40705)/65. Medication is 61-81% of that "
        "and sapropterin 85-92% of the medication, so the drug cost is "
        "already inside it. The age-structured form is carried faithfully in "
        "econ/reproductive_canonical.PAH_RECORD; this row is the flattened "
        "gate value. QALY term is small by CONSTRUCTION, not by omission. "
        "2019 price year: the publication year, as the canonical record uses "
        "it (the abstract states none)",
        "published_cost_of_illness", price_year=2019),
    "HEXA": AvertedOutcome(
        "Tay-Sachs disease", 0.0, 0, 0.0, 1.00, 70,
        "No disease-modifying therapy exists, so there is no cost to avert -- "
        "the entire value is the QALY term. Infantile Tay-Sachs is uniformly "
        "fatal in early childhood",
        "no_therapy_exists"),

    # ── Enzyme-replacement-dependent: modest QALY loss, enormous cost ────────
    # These are the rows that answer "where is the value in a genome". They are
    # not the most severe conditions on the panel -- both are survivable and
    # treated -- but treatment is a lifelong biologic at six figures a year, so
    # the averted COST dwarfs the averted QALY loss. Value follows the price of
    # the therapy, not the severity of the disease.
    "GBA": AvertedOutcome(
        "Gaucher disease type 1", 257_400.0, 60, 0.0, 0.15, 40,
        "VERIFIED 2026-09-22 and re-derived rather than asserted. "
        "PMID:19265747 (Genet Med 2009) prices imiglucerase at $5.50 per "
        "unit and states an annual range of $43,000-$642,900 for a 60 kg "
        "adult across 5-75 U/kg every other week. The figure here is that "
        "per-unit price at a STANDARD maintenance dose: 30 U/kg q2w x 60 kg "
        "x 26 doses = 46,800 units x $5.50 = $257,400/yr. "
        "TWO THINGS THE READER MUST SEE. (1) The cost is DOSE-PROPORTIONAL "
        "across a fifteen-fold range, so this is a point inside a wide "
        "distribution, not a list price -- the previous entry of $250,000 "
        "was approximately right but carried no derivation, which is why it "
        "was tiered unverified. (2) 2009 currency, restated to the price "
        "year by CPI-U medical care (D-038). PMID:35611840 (J Med Econ 2022) "
        "corroborates the magnitude from the other direction: velaglucerase "
        "saves $115,909/yr against imiglucerase at 2021 WAC. "
        "STILL UNRESOLVED: what share of GD1 patients are actually on ERT. "
        "The SERPINA1 row below shows why that matters -- only 12.5% of "
        "AATD patients receive augmentation, and assuming otherwise "
        "overstated that row four-fold. No equivalent GD1 utilization "
        "figure is registered, so this row assumes universal treatment and "
        "is an UPPER bound on that axis",
        "derived_from_published", price_year=2009),
    "SERPINA1": AvertedOutcome(
        "alpha-1 antitrypsin deficiency", 22_975.0, 40, 0.0, 0.20, 30,
        "CORRECTED DOWNWARD 2026-09-22, from $100,000 to $22,975. "
        "PMID:30775420 (Chronic Obstr Pulm Dis 2018) is a claims study of "
        "9,117 AATD patients over 53,872 person-years in the OptumLabs Data "
        "Warehouse, costs adjusted to 2017 USD with the medical-care CPI. "
        "WHY THE OLD FIGURE WAS WRONG IN KIND, NOT JUST IN SIZE. $100,000 "
        "was the cost of a patient ON AUGMENTATION THERAPY. The study "
        "reports $127,537/yr for augmentation users -- of which the drug "
        "itself is $82,002 (66.7%) -- against $15,874/yr for non-users. But "
        "only 1,142 of the 9,117 patients, 12.5%, were on augmentation at "
        "all. Pricing every averted case as an augmentation user therefore "
        "assumed a treatment rate eight times the observed one. The figure "
        "used here is the study's own COHORT AVERAGE across all AATD "
        "patients, $22,975/yr, which is the matching denominator for "
        "'a case averted' when the case has not been selected for severity. "
        "The augmentation-user figures remain the right numbers for a "
        "patient already known to be on therapy, and are recorded here so "
        "that construct stays available",
        "published_cost_of_illness", price_year=2017),

    # ── Untreatable and fatal in early childhood ─────────────────────────────
    # No therapy to avert, so the entire value is a full discounted life. These
    # rows are small in expectation only because the alleles are rare.
    "SMPD1": AvertedOutcome(
        "Niemann-Pick disease type A", 0.0, 0, 0.0, 1.00, 70,
        "No disease-modifying therapy for the neurovisceral type A form, "
        "which is fatal in early childhood. Olipudase alfa is indicated for "
        "the non-neurological type B and does not apply here",
        "no_therapy_exists"),
    "ASPA": AvertedOutcome(
        "Canavan disease", 0.0, 0, 0.0, 1.00, 70,
        "A severe untreatable leukodystrophy with no disease-modifying "
        "therapy",
        "no_therapy_exists"),

    # ── Deliberately NOT given a therapy-cost term ───────────────────────────
    # PAH, GALT, ACADM, BTD and ALDOB are the newborn-screening successes: they
    # are detected at birth and managed by diet or a vitamin, so an affected
    # child is not a lifelong six-figure cost and pricing them like GBA would
    # be false. HFE and FLG are likewise cheap to manage -- phlebotomy and
    # emollients -- and HFE's penetrance is only 0.42. They keep the
    # registry's existing placeholder, which is the right order of magnitude
    # for a condition whose treatment is inexpensive. That the placeholder was
    # WRONG for cystic fibrosis and RIGHT for hemochromatosis is the whole
    # reason each condition needs its own row rather than a shared default.
}


def _annuity_pv(annual: float, years: int, rate: float = 0.03) -> float:
    """Present value of a constant annual amount. A therapy taken for fifty
    years is not a one-off cost and must not be charged as one."""
    if not annual or years <= 0:
        return 0.0
    return annual * (1.0 - (1.0 + rate) ** -years) / rate


def averted_value(gene: str, *, wtp: float = _param_value("wtp_per_qaly"),
                  net_price_factor: float = 1.0,
                  rate: float = 0.03) -> dict | None:
    """Value of averting one affected birth for this gene.

    Returns None when no outcome magnitude is registered, so the caller reports
    the gene as unpriced rather than valuing it at a placeholder.
    """
    o = AVERTED_OUTCOMES.get(gene)
    if o is None:
        return None
    restate = 1.0 if o.price_year is None else _currency.inflate_usd(1.0, o.price_year)
    therapy = (_annuity_pv(o.annual_therapy_usd, o.therapy_years, rate)
               + o.one_time_therapy_usd) * net_price_factor * restate
    qaly_pv = _annuity_pv(o.qaly_per_year_lost, o.years_lost, rate)
    return {
        "condition": o.condition,
        "therapy_cost_pv": round(therapy, 2),
        "qaly_loss_pv": round(qaly_pv, 4),
        "total_averted_value": round(therapy + qaly_pv * wtp, 2),
        "net_price_factor": net_price_factor,
        "cost_src": o.cost_src,
        "cost_tier": o.cost_tier,
        "horizon_basis": _ANNUITY_YEARS_BASIS,
        "price_year": o.price_year, "restatement_factor": round(restate, 6),
        **({"price_year_note": UNDATED_COST_REASON[gene]} if gene in UNDATED_COST_REASON else {}),
    }

@dataclass(frozen=True)
class ReproductiveFinding:
    gene: str
    condition: str
    p_partner_carrier: float
    ancestry: str
    penetrance: float
    cost_affected_averted: float
    qaly_affected_averted: float
    wtp: float
    outcome_basis: str = ""
    #: "avert_birth" (the default: the couple acts to avoid an affected birth) or "monitor" (the affected child is tested and monitored; nothing is
    #: averted). A monitored finding has no averting cost, so its net benefit exists: the partner's test is the only charge.
    pathway: str = "avert_birth"
    partner_test_cost: float | None = None
    #: share of affected children the value applies to (boys only for hemochromatosis); 1.0 otherwise
    p_valued_sex: float = 1.0
    #: the registered (low, high) penetrance `penetrance` is the midpoint of (risk.family_planning._RECESSIVE_CARRIER_FREQ), or None
    penetrance_range: tuple[float, float] | None = None

    def penetrance_interval(self) -> dict | None:
        """The finding at both ends of its registered penetrance range (2026-11-22, lane B, B3).

        The point value uses the range's midpoint, which hid a three-fold spread for GBA (0.30 to 0.90) and more than two-fold for
        SERPINA1 (0.30 to 0.70); the ends are reported beside it, for every quantity the row publishes. The gross benefit is linear in
        penetrance, so its high-to-low ratio is the penetrance ratio; the breakeven is not, because the partner test is subtracted
        first. None for a monitored finding, which applies no penetrance, and for a finding with no registered range."""
        if self.pathway == "monitor" or self.penetrance_range is None:
            return None
        lo_p, hi_p = (float(x) for x in self.penetrance_range)
        lo, hi = replace(self, penetrance=lo_p), replace(self, penetrance=hi_p)

        def ends(attr: str) -> dict:
            return {"low": getattr(lo, attr), "high": getattr(hi, attr)}
        gross = ends("gross_benefit")
        return {"penetrance": [lo_p, hi_p], "point_penetrance": self.penetrance,
                "gross_benefit": gross, "expected_qaly": ends("expected_qaly"),
                "expected_cost_averted": ends("expected_cost_averted"),
                "breakeven_avert_cost": ends("breakeven_avert_cost"), "nmb": ends("nmb"),
                "gross_ratio_high_to_low": round(gross["high"] / gross["low"], 3) if gross["low"] else None,
                "basis": ("the registered (low, high) penetrance in risk.family_planning._RECESSIVE_CARRIER_FREQ; the "
                          "point value uses its midpoint"),
                # EVERY NUMBER CARRIES ITS TIER. The ends vary penetrance alone; the cost and QALY terms are held at the
                # finding's own values and keep their own tier (`outcome_basis`).
                "tier": "assumption_range",
                "tier_note": (f"an assumption range: the registered penetrance range applied to this finding's own cost "
                              f"and QALY terms, which keep their tier ({self.outcome_basis or 'not stated'})")}

    @property
    def p_affected_child(self) -> float:
        """Probability this couple has an affected child, absent action (for a monitored finding, the child the value applies to: a homozygous boy)."""
        if self.pathway == "monitor":
            return self.p_partner_carrier * P_AFFECTED_BOTH_CARRIERS * self.p_valued_sex
        return (self.p_partner_carrier * P_AFFECTED_BOTH_CARRIERS
                * self.penetrance)

    @property
    def expected_qaly(self) -> float:
        if self.pathway == "monitor":
            return round(self.p_affected_child * self.qaly_affected_averted, 6)
        return round(self.p_affected_child * P_AVERT_GIVEN_SCREENED
                     * self.qaly_affected_averted, 6)

    @property
    def expected_cost_averted(self) -> float:
        """Cost averted (negative when the pathway costs the payer more than it saves, as monitoring can)."""
        if self.pathway == "monitor":
            return round(self.p_affected_child * self.cost_affected_averted, 2)
        return round(self.p_affected_child * P_AVERT_GIVEN_SCREENED
                     * self.cost_affected_averted, 2)

    @property
    def gross_benefit(self) -> float:
        """Benefit of averting, BEFORE any cost is charged against it.

        Split out from `nmb` because it is the half of the arithmetic that is
        actually supported: both terms are sourced and both are weighted by
        the published uptake cascade. What is missing is entirely on the cost
        side, and a figure that mixes a supported benefit with an absent cost
        hides which half the gap is in.
        """
        return round(self.expected_qaly * self.wtp
                     + self.expected_cost_averted, 2)

    @property
    def expected_avert_episodes(self) -> float:
        """Expected number of times the averting pathway is USED.

        NOT `p_affected_child * P_AVERT`. The averting cost is incurred per
        at-risk couple who act, not per affected fetus: a couple who choose
        IVF+PGD pay for it whether or not the conception they avoided would
        have been the one-in-four affected. So the Mendelian 0.25 and the
        penetrance belong to the benefit and not to this cost.

        THE READING THIS DEPENDS ON, stated because the source does not make
        it. This treats P_AVERT_GIVEN_SCREENED as a UTILIZATION share -- the
        proportion of screened at-risk couples who take up an averting
        pathway. Schofield 2023 reports it as a proportion of affected births
        averted, and does not distinguish the two. They coincide only if
        uptake is independent of the outcome, which is an assumption and not
        a finding. The breakeven below inherits it.
        """
        if self.pathway == "monitor":
            return 0.0
        return round(self.p_partner_carrier * P_AVERT_GIVEN_SCREENED, 6)

    @property
    def nmb(self) -> float | None:
        """Net monetary benefit of THE REPRODUCTIVE DECISION, or None.

        None while `AVERT_COST_USD` is None. Charging the partner panel and
        stopping there would book the benefit of averting an affected birth
        against the cost of finding out one might occur, which is not the
        same decision. See AVERT_COST_UNSOURCED.
        """
        if self.pathway == "monitor":
            return round(self.gross_benefit - float(self.partner_test_cost or 0.0), 2)
        if AVERT_COST_USD is None:
            return None
        return round(self.gross_benefit
                     - COST_PARTNER_SCREEN_USD
                     - self.expected_avert_episodes * AVERT_COST_USD, 2)

    @property
    def nmb_across_avert_cost_range(self) -> dict | None:
        """The net benefit with the averting price at the high and the low end of its own sensitivity range (plus or minus `ivf_pgt_cost.SENSITIVITY_FRACTION` of the registered price), or None
        for a monitored finding or when no price is registered. A sensitivity range, not an estimate of the true spread, and it is labeled so."""
        if self.pathway == "monitor" or AVERT_COST_USD is None:
            return None
        f = _ivf.SENSITIVITY_FRACTION
        base = self.gross_benefit - COST_PARTNER_SCREEN_USD
        return {"low": round(base - self.expected_avert_episodes * AVERT_COST_USD * (1.0 + f), 2),
                "high": round(base - self.expected_avert_episodes * AVERT_COST_USD * (1.0 - f), 2),
                "basis": "the averting price at plus and minus 20%, the source's own sensitivity range", "tier": "assumption_range"}

    @property
    def breakeven_avert_cost(self) -> float | None:
        """The most one use of the averting pathway may cost before this
        stops paying.

        Set net benefit to zero and solve for the unknown price. Every term
        used carries a citation; the one term that does not is the one being
        solved for. This is the `econ/hfe_joint_decision.py` construction,
        and it is reportable for the same reason: a breakeven far outside any
        plausible price settles the decision even though the point estimate
        is not publishable.
        """
        if self.pathway == "monitor" or not self.expected_avert_episodes:
            return None
        return round((self.gross_benefit - COST_PARTNER_SCREEN_USD)
                     / self.expected_avert_episodes, 2)

    def as_dict(self) -> dict:
        return {
            "gene": self.gene,
            "condition": self.condition,
            "ancestry": self.ancestry,
            "p_partner_carrier": self.p_partner_carrier,
            "p_affected_child": round(self.p_affected_child, 6),
            "pathway": self.pathway,
            "p_avert_given_screened": (None if self.pathway == "monitor" else P_AVERT_GIVEN_SCREENED),
            "expected_qaly": self.expected_qaly,
            "expected_cost_averted": self.expected_cost_averted,
            "partner_screen_cost": round(self.partner_test_cost if self.pathway == "monitor" and self.partner_test_cost is not None
                                         else COST_PARTNER_SCREEN_USD, 2),
            "gross_benefit": self.gross_benefit,
            "expected_avert_episodes": self.expected_avert_episodes,
            "avert_cost": (None if self.pathway == "monitor" else AVERT_COST_USD),
            "avert_cost_basis": ("not applicable: nothing is averted" if self.pathway == "monitor" else AVERT_COST_BASIS),
            "avert_cost_blocker": ("" if self.pathway == "monitor" else
                                   (AVERT_COST_UNSOURCED if AVERT_COST_USD is None else "")),
            "breakeven_avert_cost": self.breakeven_avert_cost,
            "nmb": self.nmb,
            "nmb_is": ("not applicable: nothing is averted" if self.pathway == "monitor" else
                       ("not published: no averting price is registered" if AVERT_COST_USD is None else "a lower bound: every averting couple is charged the IVF with PGT-M price")),
            "nmb_across_avert_cost_range": self.nmb_across_avert_cost_range,
            "beneficiary": "prospective_child",
            "p_avert_basis": ("not applicable: nothing is averted" if self.pathway == "monitor" else P_AVERT_BASIS),
            "cost_basis": ("published (CMS CY2026 CLFS)" if self.pathway == "monitor" else COST_BASIS),
            "src": (MONITOR_PATHWAYS.get(self.gene, {}).get("src", "") if self.pathway == "monitor" else P_AVERT_SRC),
            "outcome_basis": self.outcome_basis,
            "penetrance": self.penetrance,
            "penetrance_range": None if self.penetrance_range is None else list(self.penetrance_range),
            "penetrance_interval": self.penetrance_interval(),
            **({"p_valued_sex": self.p_valued_sex,
                "p_valued_sex_basis": MONITOR_PATHWAYS.get(self.gene, {}).get("p_valued_sex_basis", "")} if self.pathway == "monitor" else {}),
        }


def _modifier_block(rsids) -> dict:
    """Rows whose pricing is refused because a required modifier is unresolved.

    Returns {gene: reason}. A pathway that needs cis phase, a modifier
    genotype, or genotype-specific penetrance must refuse pricing when those
    are unresolved rather than falling back on a generic penetrance -- a
    fallback is what turns an unresolved finding into a confident number.
    """
    out = {}
    try:
        from core.cftr_panel import by_rsid
    except ImportError:
        return out
    for rs in (rsids or ()):
        v = by_rsid(str(rs))
        if v is None or not v.modifier.blocks_pricing:
            continue
        loci = ", ".join(str(l.get("hgvs") or l.get("reference") or "")
                         for l in v.modifier.loci)
        out["CFTR"] = (
            f"{v.legacy_name} ({v.rsid}, ClinVar "
            f"{v.clinvar_variation_id}) reproductive risk requires "
            f"poly-T/TG modifier context ({loci}) and cis phase; both are "
            f"unresolved in this dataset. The tract is "
            f"{v.modifier.max_phasing_distance_bp:,} bp away, which no short "
            f"read or fragment spans, so cis cannot be established here. "
            f"No generic penetrance fallback is applied and no CF lifetime "
            f"cost is substituted.")
    return out


# ── the counterfactual: would routine care have found this anyway? ───────
# PUBLISHING A FIGURE IS NOT DECLARING AN ATTRIBUTION, and the row previously
# fell through to the generic "no attribution declared", which reads as an
# oversight rather than as the specific, bounded, and genuinely open question
# it is.
#
# This survived the arm ceasing to publish a figure at all, and had to. The
# blocker below would be just as open if a cost per averted birth were
# sourced tomorrow -- it asks a different question of different evidence, and
# the two must not be collapsed. See `pricing_blocked` / `attribution_blocked`
# in `econ/value_ledger.py::GenomeAttributableValue.unresolved`, which report
# them separately for exactly this reason.
#
# ACOG has recommended cystic fibrosis carrier screening for all couples
# considering pregnancy since 2002, so a substantial share of this pathway's
# value would be realized through routine preconception care WITHOUT a prior
# genome. What the genome adds is the residual: the share of people for whom
# routine screening does not in fact happen.
#
# WHY THAT RESIDUAL CANNOT BE PINNED. Reported carrier-screening uptake
# ranges from 8% to 77%, and the denominators are not consistent between
# studies -- some count those offered, some those who expressed interest,
# some those invited. Actual uptake is typically 8-50% against hypothetical
# interest of 32-80%. Two program figures bracket it: 45.9% of those
# invited proceeded in the Australian free-of-charge initiative (Kirk et
# al.), and 50.8% of those contacted enrolled in a Spanish SMS-invitation
# pilot. BOTH ARE PROGRAM SETTINGS with active outreach, which is not what
# routine US preconception care looks like, and no US routine-care figure
# was obtainable.
#
# So the increment is bounded but not determined, and the bound is wide
# enough to contain both "most of this value is genomic" and "little of it
# is". Declaring a point inside that would be the exact overstatement
# `docs/METHODS.md` names: reporting what correct treatment is worth as what
# sequencing added.
ROUTINE_SCREENING_UPTAKE_RANGE = (0.08, 0.77)
ROUTINE_SCREENING_UPTAKE_TYPICAL = (0.08, 0.50)
ATTRIBUTION_BLOCKED_REASON = (
    "GENOMIC ATTRIBUTION NOT DECLARED, and this is a SEPARATE question from "
    "whether a net figure exists. The arm now publishes one (since 2026-11-24 "
    "the cost of averting an affected birth is a sourced upper bound, so the "
    "figure is a lower bound; see ivf_pgt_cost) and that did not settle "
    "this: the two blockers need different evidence. What is open "
    "here is how much of the value a genome ADDS over the route that would "
    "have happened anyway. ACOG has recommended cystic fibrosis carrier "
    "screening for all couples considering pregnancy since 2002, so routine "
    "preconception care realizes an unknown but substantial share of this "
    "value without a prior genome. The genomic increment is the residual, "
    "and reported carrier-screening uptake spans 8-77% with inconsistent "
    "denominators (offered vs invited vs interested); actual uptake is "
    "typically 8-50%. The two closest program figures -- 45.9% of those "
    "invited (Kirk et al., Australian free-of-charge initiative) and 50.8% "
    "of those contacted (Spanish SMS-invitation pilot) -- both come from "
    "active-outreach programs, which routine US preconception care is "
    "not. WHAT WOULD SETTLE IT: the proportion of US patients in routine "
    "preconception or early prenatal care who actually complete CF carrier "
    "screening, denominator defined as patients seen rather than patients "
    "offered. Until then this row's expected value is the value of the "
    "PATHWAY, not a measure of what the genome added.")


# ── P(planning a pregnancy) ───────────────────────────────────────────────
# The one parameter that kept this arm conditional-only.
#
# SOURCE. NCHS Data Brief No. 260, October 2016, "Birth Expectations of U.S.
# Women Aged 15-44", Daugherty J and Martinez G, from the National Survey of
# Family Growth 2013-2015. Read from the published brief:
#
#   * approximately 50% of women aged 15-44 expected to have a child in the
#     future;
#   * expecting a child WITHIN 2 YEARS differed sharply by union status --
#     5% of never-married, not-cohabiting women, 16% of currently cohabiting
#     women, and 19% of currently married women.
#
# WHICH HORIZON THIS ARM NEEDS. Partner carrier screening is done once and
# informs every future pregnancy, so the conditioning event is "ever expects
# a child", not "is trying to conceive this year". That is the ~50% figure.
# The 2-year figures are carried as well, because a caller reasoning over a
# short horizon must not reach for the lifetime number.
#
# DIRECTION OF THE REMAINING ERROR, stated because it is not symmetric. The
# 50% is 2013-2015. NCHS Data Brief No. 560 (May 2026, NSFG 2022-2023,
# n=4,856 women aged 20-49) reports that about 2 in 5 women aged 20-29 with
# no live births did NOT expect any children -- a lower expectation than the
# earlier cohort, over a different age range that is not directly
# comparable. So 0.50 is more likely an OVERSTATEMENT of current intention
# than an understatement, and it multiplies a payoff, so the resulting
# expected value errs HIGH. It is used as a sourced central estimate with
# that direction recorded, not as a conservative one.
P_PLANNING_PREGNANCY = 0.50
P_PLANNING_PREGNANCY_SOURCE = (
    "NCHS Data Brief No. 260 (October 2016), Birth Expectations of U.S. "
    "Women Aged 15-44, National Survey of Family Growth 2013-2015: "
    "approximately 50% of women aged 15-44 expected to have a child in the "
    "future. Lifetime horizon, which is the horizon a once-per-life partner "
    "screening decision is taken over.")
P_PLANNING_PREGNANCY_VINTAGE_NOTE = (
    "2013-2015 data. NCHS Data Brief No. 560 (NSFG 2022-2023) shows lower "
    "expectations in the youngest cohort over a different, non-comparable "
    "age range, so this figure most likely errs HIGH. It multiplies a "
    "payoff, so the expected value errs high with it.")

#: Expecting a child within 2 years, by union status (same source).
P_PLANNING_WITHIN_2Y_BY_UNION = {
    "never_married_not_cohabiting": 0.05,
    "cohabiting": 0.16,
    "married": 0.19,
}
P_PLANNING_WITHIN_2Y_RANGE = (0.05, 0.19)


@functools.lru_cache(maxsize=1)
def _monitor_rows() -> dict:
    """QALY and payer cost per child of every modeled registry row, read once from the registry the models write, so the couple's value and the
    child's row can never disagree."""
    from risk import pediatric_registry as pr
    out = {}
    for c in pr.load()["conditions"]:
        k = c["calculation"]
        if k.get("status") == "modeled":
            out[c["id"]] = {"qaly": k["outputs"]["incremental_qaly"], "payer_cost": k["outputs"]["payer_cost"]}
    return out


def _monitor_row(registry_id: str) -> dict | None:
    """QALY and payer cost per child of a registry row, or None when it is not modeled."""
    return _monitor_rows().get(registry_id)


def value_carrier_findings(carrier_genes: list[str], *,
                           ancestry: str = "European",
                           ancestry_provenance: str = "model_default",
                           wtp: float = _param_value("wtp_per_qaly"),
                           net_price_factor: float = 1.0,
                           carrier_rsids=None) -> dict:
    """Value a list of carrier genes as a reproductive arm.

    Pulls the partner's carrier probability from the ancestry-specific table
    already in `risk.family_planning`, and the averted cost and QALYs from the
    affected-child figures already in `econ.health_economics`. No new
    epidemiology is introduced: this is existing registered data assembled
    through the published uptake cascade.
    """
    from econ.totals.health_economics import CARRIER_ECONOMICS as CE
    from risk.family_planning import _RECESSIVE_CARRIER_FREQ as FREQ

    # Map a gene to the condition whose affected-child economics are registered.
    _GENE_CONDITION = {
        "CFTR": "Cystic Fibrosis",
        "HFE": "Hereditary Hemochromatosis (HH, type 1)",
    }

    findings: list[ReproductiveFinding] = []
    unpriced: list[dict] = []
    blocked = _modifier_block(carrier_rsids)
    for gene in carrier_genes:
        if gene in blocked:
            unpriced.append({"gene": gene, "reason": blocked[gene],
                             "blocked_by": "unresolved_modifier_context"})
            continue
        rec = FREQ.get(gene)
        if rec is None:
            unpriced.append({"gene": gene,
                             "reason": "no registered carrier frequency"})
            continue
        freqs = rec.get("freq", {})
        p_partner = freqs.get(ancestry)
        if p_partner is None:
            unpriced.append({
                "gene": gene,
                "reason": (f"no carrier frequency registered for "
                           f"{ancestry!r}; frequency varies more than tenfold "
                           f"across populations for this gene, so the "
                           f"population average would be wrong here")})
            continue
        # THE REGISTRY ROW PRICES A C282Y/C282Y BOY (final audit M7): a carrier of another HFE allele (H63D, S65C) cannot pass that
        # genotype on, so it is not priced from it. Only when the carrier alleles are known; unknown stays as before.
        if gene == "HFE" and carrier_rsids is not None and "rs1800562" not in set(carrier_rsids):
            unpriced.append({"gene": gene, "reason": ("the registry model prices a C282Y/C282Y child (ped111); this carrier's HFE "
                                                      "variant is not C282Y, so that genotype is not what it passes on")})
            continue
        # A condition that is monitored rather than averted takes its value from the pediatric registry's row for a boy identified at birth.
        if gene in MONITOR_PATHWAYS:
            mp = MONITOR_PATHWAYS[gene]
            row = _monitor_row(mp["registry_id"])
            if row is None:
                unpriced.append({"gene": gene, "reason": (f"the registry row {mp['registry_id']} that prices a monitored {gene} child is not modeled, "
                                                           "so there is no figure to carry")})
                continue
            findings.append(ReproductiveFinding(
                gene=gene, condition=mp["condition"], ancestry=ancestry, p_partner_carrier=float(p_partner), penetrance=1.0,
                cost_affected_averted=-float(row["payer_cost"]), qaly_affected_averted=float(row["qaly"]), wtp=wtp,
                outcome_basis=f"identify_and_monitor ({mp['registry_id']}: {row['qaly']} QALY and ${row['payer_cost']:,.0f} payer cost per boy)",
                pathway="monitor", partner_test_cost=mp["partner_test_usd"], p_valued_sex=mp["p_valued_sex"]))
            continue
        # Era-correct magnitudes first; the registry's placeholder second.
        av = averted_value(gene, wtp=wtp, net_price_factor=net_price_factor)
        if av is not None:
            cost_averted = av["therapy_cost_pv"]
            qaly_averted = av["qaly_loss_pv"]
            cond = av["condition"]
            basis = av["cost_tier"]
        else:
            cond = _GENE_CONDITION.get(gene)
            econ = CE.get(cond) if cond else None
            if econ is None:
                unpriced.append({
                    "gene": gene,
                    "reason": ("no averted-outcome magnitude is registered for "
                               "this condition, so it is reported clinically "
                               "and carries no dollar figure")})
                continue
            cost_averted = float(econ["outcome_affected"])
            qaly_averted = float(econ["qaly_affected"])
            basis = "carrier_economics_placeholder_pre_modulator_era"
        lo, hi = rec.get("penetrance", (1.0, 1.0))
        findings.append(ReproductiveFinding(
            gene=gene, condition=cond, ancestry=ancestry,
            p_partner_carrier=float(p_partner),
            penetrance=(float(lo) + float(hi)) / 2.0,
            cost_affected_averted=cost_averted,
            qaly_affected_averted=qaly_averted,
            wtp=wtp, outcome_basis=basis,
            penetrance_range=(float(lo), float(hi))))

    # ── the total, and when there is not one ──────────────────────────────
    # A None nmb is not a zero and must never be summed as one. The
    # distinction is the whole point: zero means "computed, and it came to
    # nothing", None means "not computable, and here is why". `findings` with
    # no unpriced member and no entries at all legitimately totals 0.0 -- an
    # empty screen found nothing to value. One finding whose nmb is None
    # makes the TOTAL uncomputable, because a sum cannot be partial and still
    # be called a total.
    #
    # Note this turns on `findings`, not on `unpriced`. Rows in `unpriced`
    # were never summed and never could be: they carry no figure at all and
    # their exclusion is already reported per row.
    unpriced_findings = [f for f in findings if f.nmb is None]
    if unpriced_findings:
        total = None
        why_no_total = (
            f"{len(unpriced_findings)} of {len(findings)} valued finding(s) "
            f"have no net figure, so there is no total. "
            + AVERT_COST_UNSOURCED)
    else:
        total = round(sum(f.nmb for f in findings), 2)
        why_no_total = ""
    gross_total = round(sum(f.gross_benefit for f in findings), 2)
    # THE REGISTERED PENETRANCE RANGE, CARRIED (2026-11-22, lane B, B3; docs/evidence/opportunities/REPRODUCTIVE-SCAN.md, candidate
    # 1). Each priced finding keeps its midpoint point value and reports both ends; the arm's gross benefit is given as the sum of
    # the low ends and the sum of the high ends (a monitored finding, which applies no penetrance, adds its point value to both).
    intervals = {f.gene: iv for f in findings if (iv := f.penetrance_interval()) is not None}
    gross_low = gross_high = 0.0
    for f in findings:
        iv = intervals.get(f.gene)
        gross_low += iv["gross_benefit"]["low"] if iv else f.gross_benefit
        gross_high += iv["gross_benefit"]["high"] if iv else f.gross_benefit
    return {
        "arm": "reproductive",
        "beneficiary": "prospective_child",
        # The whole reason this is a separate return value.
        "additive_to_individual_nmb": False,
        "why_separate": (
            "The benefit accrues to a prospective child, not to the person "
            "sequenced. Summing the two arms would answer a question nobody "
            "asked. The individual sheet's refusal to monetize reproductive "
            "outcomes is unchanged; this arm reports what that refusal "
            "declines to state, under its own heading."),
        "conditional_on": "planning a pregnancy",
        # SOURCED. This is what turns the conditional payoff above into an
        # expected present value. See P_PLANNING_PREGNANCY_SOURCE.
        "p_conditioning_event": P_PLANNING_PREGNANCY,
        "p_conditioning_event_source": P_PLANNING_PREGNANCY_SOURCE,
        "p_conditioning_event_vintage": P_PLANNING_PREGNANCY_VINTAGE_NOTE,
        "p_conditioning_event_within_2y": P_PLANNING_WITHIN_2Y_RANGE,
        # The EPV is the pathway's, not the genome's. See the constant.
        "attribution_blocked_reason": ATTRIBUTION_BLOCKED_REASON,
        "genome_attributable": False,
        "routine_screening_uptake_range": ROUTINE_SCREENING_UPTAKE_RANGE,
        "expected_value": (None if total is None
                           else round(total * P_PLANNING_PREGNANCY, 2)),
        "ancestry_used": ancestry,
        # Carried so a renderer can say whose ancestry this is. Carrier
        # frequency varies more than tenfold across populations, so printing a
        # default as though it were declared misstates the figure's basis.
        "ancestry_provenance": ancestry_provenance,
        "wtp": wtp,
        "n_valued": len(findings),
        "n_unpriced": len(unpriced),
        "total_nmb": total,
        # WHY THERE IS NO TOTAL, carried beside the None so a consumer never
        # has to infer it. Empty string when a total exists.
        "why_no_total": why_no_total,
        # The benefit half of the arithmetic, which IS supported. Reported so
        # that a None total reads as "the cost side is missing" rather than
        # as "nothing is known here".
        "gross_benefit": gross_total,
        "gross_benefit_range": {"low": round(gross_low, 2), "high": round(gross_high, 2),
                                "basis": "each priced finding at the low and the high end of its registered penetrance",
                                "tier": "assumption_range"},
        "penetrance_intervals": intervals,
        "avert_cost": AVERT_COST_USD,
        "avert_cost_blocker": (AVERT_COST_UNSOURCED
                               if AVERT_COST_USD is None else ""),
        # WHAT THE PRICE IS, carried beside it (B11): its source, its tier, that it is an upper bound for the mix, and its own sensitivity range.
        "avert_cost_basis": AVERT_COST_BASIS,
        "avert_cost_detail": _ivf.as_dict() if AVERT_COST_USD is not None else None,
        # The quantity that does not need the missing price. Reported for the
        # same reason `econ/hfe_joint_decision.py` reports its phlebotomy
        # breakeven: it can settle the decision when the point estimate
        # cannot be published.
        "breakeven_avert_cost": {f.gene: f.breakeven_avert_cost
                                 for f in findings},
        "net_price_factor": net_price_factor,
        "findings": [f.as_dict() for f in findings],
        "unpriced": unpriced,
        "src": [
            "Schofield et al. (2023) Genet Med — PMID:36789890 "
            "doi:10.1016/j.gim.2023.100813",
            "Schofield et al. (2025) Eur J Hum Genet — PMID:40240435",
            "Ontario Health (2023) Ont Health Technol Assess Ser — "
            "PMID:37637488",
        ],
    }
