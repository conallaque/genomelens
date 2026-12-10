# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The eight newborn models' input distributions, one table per model, each row with its label and its source's printed uncertainty (P2.4).

Status: used by tools only; not on the production path (`validation/production_reachability.json`).

Layer: L2 economics, program level; read through `newborn_psa_inputs.table`. The rules are in `newborn_psa_inputs`. A printed range on a cost in
the paper's own currency and year is rescaled by the model's 2026 value over the paper's base (`paper_base`), so its relative spread is the
paper's. The printed uncertainty was read from the paper extracts in the GenomeLens papers folder (2026-12-01).
"""
from __future__ import annotations

from econ.program import newborn_psa_inputs as d
from econ.program.newborn_psa_inputs import C, D, E, P

GENOME_FP = d.beta_counts_scaled(5, 1_979, C, "Early Check's 5 allelic false positives in 1,979 newborns (Cope 2025, Table 4), spread over its 178 gene-condition pairs")


def _genome_sens() -> d.Dist:
    return d.est_prob(False, "no screening cohort prints a gene-level sensitivity; Cope 2025 cites 88% for exome sequencing of inborn errors (Adhikari 2020), no interval")


LIST_PRICE = "a list price, held fixed as in the engine's PSA (list prices are not drawn)"
SCENARIO = "a base-case switch whose alternative is a scenario of the model, not drawn"

HAMERS = "Hamers 2012, Table 1 sensitivity range"
VENDITTI = "Venditti 2003, Table 1 range"

MCAD = {
    "incidence": d.beta_range(1 / 25_000, 1 / 10_000, D, HAMERS + ": 1 in 10,000 to 1 in 25,000 (Venditti 1 in 10,000 to 1 in 50,000)"),
    "msms_sensitivity": d.fixed("1.0 at the bound (Venditti's range 0.95 to 1); 0.95 is the model's scenario"),
    "msms_specificity": d.complement(d.gamma_cv(0.5, E, "the false-positive rate, Gamma with a coefficient of variation of 50%, around Neo Gen's US 0.32 per "
                                                       "100,000; Hamers' 0.9997 to 1 spans Ontario's and Hamers' own rates, the model's scenarios")),
    "genome_sensitivity": _genome_sens(),
    "genome_fp": GENOME_FP,
    "p_early_death": d.est_prob(True, "Hamers prints 0.02 with screening, 0.05 without (the range's ends; the base sits at one end)"),
    "p_crisis": d.beta_range(0.67, 0.75, D, HAMERS + ": 0.67 to 0.75 (Venditti's coma risk 0.5 to 0.8)"),
    "screen_effect": d.beta_range(0.56, 0.81, D, "one minus the relative risk 0.26 (95% CI 0.19 to 0.44) Hamers prints; his own range is 0.50 to 0.75"),
    "p_death_crisis": d.beta_range(0.10, 0.30, D, HAMERS + ": 0.10 to 0.30"),
    "p_severe": d.beta_range(0.0, 0.05, D, HAMERS + ": 0 to 0.05"),
    "p_mild": d.beta_range(0.0, 0.05, D, HAMERS + ": 0 to 0.05"),
    "age_crisis": d.est_years("no range printed"),
    "le_loss": d.each(d.est_years(), d.est_years(), prov=E, basis=d.CONVENTIONS["years"] + "; Hamers' 25 and 11 years, no range printed"),
    "u_severe": d.beta_range(0.50, 0.76, D, HAMERS + ": 0.50 to 0.76"),
    "u_mild": d.beta_range(0.89, 0.92, D, HAMERS + ": 0.89 to 0.92"),
    "u_treated": d.fixed("the owner's sensitivity choice (1.0; Autti-Ramo's 0.92 and Venditti's 0.99 are scenarios)"),
    "fp_disutility": d.fixed(SCENARIO + " (Venditti's -0.03 for 3 months)"),
    "c_test": d.est_cost("Venditti's $1 to $20 (2001) spans programs with and without MS/MS already in place (its base assumes MS/MS exists), so it is two "
                         "settings, not an interval for one; the model's $43.45 scenario is its high end"),
    "c_confirm": d.gamma_range(0.0, 5_000.0, D, VENDITTI + ": $0 to $5,000 (2001), rescaled", paper_base=2_120.0),
    "c_crisis": d.gamma_range(2_770.0, 4_730.0, D, HAMERS + ": EUR 2,770 to 4,730 (2010), rescaled", paper_base=2_770.0),
    "c_severe": d.est_transfer("Hamers' EUR 15,000 to 150,000 runs from a claims median's lower bound to a mean's upper bound, not an interval for the mean"),
    "c_mild": d.est_transfer("Hamers' EUR 4,500 to 120,000 runs from a claims median's lower bound to a mean's upper bound, not an interval for the mean"),
    "c_manage": d.gamma_range(888.0, 1_264.0, D, HAMERS + ": EUR 888 to 1,264 (2010), rescaled", paper_base=888.0),
    "c_carnitine": d.fixed(SCENARIO + " (Hamers treats half with L-carnitine)"),
    "genome_turnaround": d.fixed("shown for the timing; it enters through crisis_before_genome"),
    "crisis_before_genome": d.fixed(SCENARIO + " (a 10% share before the day-38 result)"),
}


def _sma() -> dict[str, d.Dist]:
    from econ.program import newborn_sma as m
    mix = m.val("mix")
    return {
        "incidence": d.beta_counts(33, 705_978, C, "New York (8 of 225,093), Massachusetts (9 of 179,467) and Georgia (16 of 301,418) pooled"),
        "deletion_share": d.est_prob(True, "Hale, Ojodu and Singh 2021 print about 95%, no interval"),
        "copies": d.dirichlet(None, E, "SMN2 copy shares, no interval printed; Dirichlet(base x 100)", concentration=100.0),
        "symptomatic_2copy_qpcr": d.est_prob(False, "expert opinion, no interval"),
        "symptomatic_2copy_genome": d.est_prob(False, "an estimate; the model's scenarios are 0.4 and 0.8"),
        "types": d.dirichlet(None, E, "type shares, no interval printed; Dirichlet(base x 100)", concentration=100.0),
        "qpcr_fp": d.fixed(SCENARIO + " (Georgia's 24 of 301,418)"),
        "genome_sensitivity": _genome_sens(),
        "genome_fp": GENOME_FP,
        "state_pre2": d.dirichlet(None, C, "SPR1NT's 14 two-copy infants: 11 within the normal window, 3 sitting later", concentration=14.0),
        "state_pre3": d.dirichlet(None, C, "SPR1NT's 15 three-copy infants: 14 within the normal window", concentration=15.0),
        "state_pre4": d.dirichlet(None, E, "Weidlich's assumption, the 3-copy outcome; drawn as SPR1NT's 15", concentration=15.0),
        "state_screen_symptomatic": d.dirichlet(None, E, "an estimate; Dirichlet(base x 30)", concentration=30.0),
        "state_type1": d.dirichlet(None, E, "built from ENDEAR's 13-month risks; Dirichlet(base x 30)", concentration=30.0),
        "state_type2": d.fixed("one state (sitting): nothing to draw"),
        "state_type3": d.fixed("one state (walking): nothing to draw"),
        "le_state": d.each(d.gamma_cv(0.21, D, "Jalali's Gamma 19.8 to 44.6 on the asthma proxy's discounted 29.48 years: its relative spread"),
                           d.gamma_cv(0.19, D, "Jalali's Gamma 10.6 to 22.9 on the Duchenne proxy's discounted 16.4 years: its relative spread"),
                           d.gamma_cv(0.19, D, "the same Duchenne proxy"), d.est_years(),
                           prov=D, basis="Jalali 2020, Table 2 Gamma ranges (they bracket discounted life-years; their relative spread is applied)"),
        "utility": d.each(None, None, d.est_prob(True), d.est_prob(True), None, prov=E, after=d.descending,
                          basis=d.CONVENTIONS["prob_published"] + "; BRND and walking at the population's utility and PAV at 0 are held",
                          note="each utility capped at the one before it"),
        "c_state": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + ": one multiplier on the five state costs (NHS transfers; PAV US)"),
        "c_screen": d.gamma_range(1.94, 4.45, P, "Jalali 2020, Table 2: Gamma, $1.94 to $4.45 (2018), rescaled", paper_base=2.91),
        "c_confirm": d.est_transfer("an NHS figure, no range"),
        "c_onasemnogene": d.fixed(LIST_PRICE),
        "c_nusinersen_dose": d.fixed(LIST_PRICE + "; Jalali's $5,000 to $125,000 is a price sweep, not an interval"),
        "c_risdiplam_year": d.fixed(LIST_PRICE + " (priced at nusinersen's maintenance year; half is a scenario)"),
        "treat_age": d.fixed("the age each group's drug starts, a convention of the model"),
        "mix": d.by_key({g: d.dirichlet(None, E, "", concentration=30.0) for g in mix}, E,
                        "England's expert-opinion treatment mix per group; Dirichlet(base x 30) each (New York's mostly gene-therapy mix is the scenario)"),
    }


POMPE = {
    "incidence": d.each(d.beta_counts(34, 4_000_000, C, ""), d.beta_counts(6, 4_000_000, C, ""), prov=C,
                        basis="Richardson 2021: 40 infantile-onset cases per 4 million births, split 34 and 6 by CRIM status"),
    "screen_sensitivity": d.fixed("1.0 for the infantile form (the paper's 0.932 is all Pompe, missing late onset)"),
    "screen_fp": d.beta_counts(38, 4_000_000, C, "Richardson 2021: 38 low-enzyme infants per 4 million"),
    "genome_sensitivity": _genome_sens(),
    "genome_fp": GENOME_FP,
    "ert_day": d.each(d.est_years(), d.gamma_range(31.0, 89.0, D, "", paper_base=45.0), d.est_years(), prov=D,
                      basis="the genome's day: Cope 2025's 24 to 82 days to a positive result plus a week; the screen's and the clinical day are estimated (CV 25%)"),
    "qaly": d.by_key({k: d.est_years() for k in (("cmp", "clinical"), ("cmp", "screen"), ("noncmp", "clinical"), ("noncmp", "screen"))}, E,
                     d.CONVENTIONS["years"] + "; Richardson 2021 prints the QALYs by route without an interval (no PSA)"),
    "cost": d.by_key({"clinical": d.scale(d.CV_COST, E, ""), "screen": d.scale(d.CV_COST, E, "")}, E,
                     "one Gamma multiplier (CV 25%) on each route's cost components; Richardson prints no interval on the totals"),
    "c_test": d.est_cost("Richardson's $6.40 to $17.50 (2016) spans four state programs (NJ, NY, MI, MO), its base at New York's low end: a range across "
                         "programs, not an interval for one; the model's $22.36 and $1.28 scenarios are its ends"),
    "c_confirm": d.gamma_range(1_802.0, 3_300.0, D, "Richardson 2021, Table 1: $1,802 to $3,300 (2016), rescaled", paper_base=2_382.0),
    "fp_disutility": d.gamma_cv(d.CV_COST, E, "a published point value (0.0005 QALYs), Gamma with a coefficient of variation of 25%"),
    "ert_price_cut": d.fixed(SCENARIO + " (an 80% price cut)"),
}

KRABBE = {
    "incidence": d.beta_range(5.6 / 3.65e6, 20.2 / 3.65e6, D, "Ream 2025: 11.3 cases (range 5.6 to 20.2) per 3.65 million births"),
    "p_hsct_screen": d.beta_ess(21.0, C, "Ream 2025's 9.9 of 11.3; Beta with an effective sample size of 21, the 10 families and 11 infants behind it"),
    "p_hsct_none": d.est_prob(False, "Ream 2025's 1.1 of 11.3 (range 0 to 4.0)"),
    "m_hsct": d.beta_ess(7.0, C, "Ream 2025's 1.0 of 9.9; Beta with an effective sample size of 7, the observed series (1 of 7 died)"),
    "le": d.each(d.est_years(), d.est_years(), d.est_years(), prov=E, basis=d.CONVENTIONS["years"] + "; no lifetime figure after an early transplant is printed"),
    "utility": d.each(d.beta_range(0.490, 0.606, D, ""), d.beta_range(0.316, 0.430, D, ""), prov=D, after=d.descending,
                      basis="Simon's bootstrapped 95% CIs as Ream 2025 prints them: 0.490 to 0.606 and 0.316 to 0.430"),
    "genome_sensitivity": d.est_prob(False, "an estimate with a copy-number caller; the common deletion is in 24% to 66% of alleles"),
    "genome_in_time": d.est_prob(False, "a day-38 result leaves almost no time; 0.9 for a rapid genome is the scenario"),
    "screen_fp": d.beta_counts(2, 3_550_000, C, "Ream 2025: 2 false positives in more than 3.55 million screened"),
    "genome_fp": GENOME_FP,
    "c_hsct": d.est_cost("Broder's mean $585,300 against its median $445,916 (2013), not an interval"),
    "c_survivor_year": d.est_cost("Pompe's severe-symptom care stands in"),
    "c_untreated_year": d.est_cost("Pompe's severe-symptom care stands in"),
    "c_test": d.est_cost("Pompe's screen stands in"),
    "c_confirm": d.est_cost("Pompe's confirmation stands in"),
}

BESSEY18 = "Bessey 2018, Table 1 and appendix AF1"
XALD = {
    "prevalence_male": d.beta_counts_scaled(95, 1_854_631, C, "California's 95 boys among 1,854,631 screened: the counts' relative spread"),
    "male_share": d.fixed("a demographic convention used to turn a per-male rate into a per-birth one"),
    "p_ccald": d.beta_ess(34.0, P, BESSEY18 + ": 0.53 (0.36 to 0.69), Dirichlet(18, 11, 5), whose margin is Beta(18, 16); re-centered"),
    "age_onset": d.each(d.gamma_sd(0.13, P, ""), d.gamma_sd(0.13, P, ""), prov=P, basis=BESSEY18 + ": Normal(7, 0.13) and Normal(1.6, 0.13) (a Gamma of the same SD)"),
    "le_untreated": d.gamma_range(16.8, 21.0, D, BESSEY18 + ": 19 years (16.8 to 21)"),
    "p_family": d.beta_ess(86.0, P, BESSEY18 + ": Beta(28, 58), 0.23 to 0.43; re-centered"),
    "p_hsct_screen": d.fixed("1.0 in the base case; 60% and 80% are scenarios (Bessey)"),
    "m_hsct": d.beta_ess(25.0, P, BESSEY18 + ": Beta(2, 23), 0.01 to 0.21"),
    "drs": d.dirichlet((8.0, 3.0, 1.0, 1.0), P, BESSEY18 + ": Dirichlet(8, 3, 1, 1); the printed shares sum to 1.01 and are normalized"),
    "utility": d.each(d.est_prob(True), d.est_prob(True), d.est_prob(True), d.est_prob(True), prov=E, after=d.descending,
                      basis=d.CONVENTIONS["prob_published"] + "; Bessey prints no interval on the state utilities (only on the EQ-5D-5L level decrements)",
                      note="each utility capped at the one before it"),
    "screen_fp": d.est_rate("North Carolina's single-tier rate, no counts read"),
    "screen_sensitivity": d.fixed("0.995, held fixed in Bessey's own PSA"),
    "genome_sensitivity": _genome_sens(),
    "genome_fp": GENOME_FP,
    "c_screen": d.est_transfer("Bessey's GBP 0.50, fixed in its PSA"),
    "c_diag_screen": d.est_transfer("fixed in Bessey's PSA"),
    "c_diag_symptomatic": d.est_transfer("fixed in Bessey's PSA"),
    "c_monitor": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + "; one multiplier on both monitoring costs"),
    "c_surveillance": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + "; one multiplier on the three surveillance costs"),
    "c_hsct": d.est_transfer("Bessey's weighted GBP 98,147, fixed in its PSA"),
    "c_ccald_year": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + "; one multiplier on both cerebral-ALD care costs"),
}

CHEN = "Chen 2021, Table 1"
PKU = {
    "incidence": d.beta_range(5.3e-5, 7.4e-5, D, "Chen 2021's introduction: 5.3 to 7.4 per 100,000 US births (its three factors each carry a range)"),
    "screen_positive": d.beta_range(0.0001308, 0.0003097, D, CHEN + ": 0.0001308 to 0.0003097"),
    "shares_screen": d.dirichlet(None, E, "an estimate (the transitions are in an unread supplement); Dirichlet(base x 30)", concentration=30.0),
    "shares_late": d.dirichlet(None, E, "Geelhoed 2005's modeling assumption via Grosse 2015; Dirichlet(base x 30)", concentration=30.0),
    "shares_genome": d.dirichlet(None, E, "an estimate; Dirichlet(base x 30)", concentration=30.0),
    "utility": d.each(d.each(d.beta_range(0.581, 0.696, D, ""), d.beta_range(0.762, 0.852, D, ""), prov=D, basis=""),
                      d.each(d.beta_range(0.506, 0.623, D, ""), d.beta_range(0.628, 0.730, D, ""), prov=D, basis=""),
                      prov=D, basis="Chen 2021, Table 3: Simon 2019's 95% CIs (child mild 0.581 to 0.696, adult mild 0.762 to 0.852, child moderate/severe "
                                    "0.506 to 0.623, adult 0.628 to 0.730)",
                      after=lambda r: (r[0], (min(r[1][0], r[0][0]), min(r[1][1], r[0][1]))), note="a moderate/severe utility capped at the mild one"),
    "genome_sensitivity": _genome_sens(),
    "genome_fp": GENOME_FP,
    "c_test": d.gamma_range(1.31, 14.00, D, "Chen 2021, Table 2: $1.31 to $14.00 (2017), rescaled", paper_base=4.87),
    "c_confirm": d.est_cost("Chen prints no range"),
    "c_diet_year": d.scale(d.CV_COST, E, d.CONVENTIONS["cost"] + "; one multiplier on the child and adult diet costs (Chen prints no range)"),
    "c_labs_year": d.scale(d.CV_COST, E, d.CONVENTIONS["cost"] + "; one multiplier on the three monitoring costs (Chen prints no range)"),
    "c_severe_life": d.est_cost("the CDC's point figure"),
}

VDP = "van der Ploeg 2015, Table 1"
CF = {
    "incidence": d.est_rate("a Dutch incidence; van der Ploeg prints only a lower alternative, 1 in 5,500"),
    "mi_share": d.beta_range(0.15, 0.19, D, VDP + ": 15% to 19%"),
    "sens_irt": d.beta_range(0.90, 1.00, D, VDP + ": 90% to 100%"),
    "sens_dna": d.beta_range(0.95, 1.00, D, VDP + ": 95% to 100%"),
    "spec_irt": d.beta_range(0.9894, 0.9904, D, VDP + ": 98.94% to 99.04%"),
    "screen_positive": d.beta_counts(105, 145_499, C, "105 referrals among 145,499 screened"),
    "carriers": d.beta_counts(88, 185_000, C, "88 carriers per 185,000"),
    "mortality_5": d.each(d.beta_range(0.03, 0.10, D, ""), d.est_prob(True), prov=D,
                          basis=VDP + ": deaths by 5 without screening 6% (3% to 10%, triangular); the 25% reduction has only an upper alternative (50%)"),
    "le_cf": d.each(d.gamma_range(35.0, 45.0, D, ""), d.est_years(), prov=D,
                    basis=VDP + ": 35 to 45 life-years per prevented death; the age at death is estimated"),
    "u_cf": d.fixed("1.0 counts life-years as the paper does; 0.8 is the scenario"),
    "genome_sensitivity": _genome_sens(),
    "genome_fp": GENOME_FP,
    "c_irt": d.est_transfer("no range printed"),
    "c_dna": d.est_transfer("no range printed"),
    "c_sweat": d.each(d.est_transfer(), d.est_years(), prov=E, basis="a sweat test's cost (transfer, CV 40%) and the tests per child (CV 25%); no range printed"),
    "c_carrier": d.each(d.est_transfer(), d.est_transfer(), d.beta_range(0.40, 0.90, D, ""), d.beta_range(0.50, 0.90, D, ""), prov=D,
                        basis=VDP + ": the two shares 40% to 90% and 50% to 90%; the two costs are transfers with no range (CV 40%)"),
    "c_clinical": d.gamma_range(8_000.0, 12_000.0, D, VDP + ": EUR 8,000 to 12,000 (2009), rescaled", paper_base=10_000.0),
    "non_cf_sweat": d.each(d.est_years(), d.gamma_range(10.0, 100.0, D, ""), prov=D,
                           basis=VDP + ": with screening 10% to 100% of the 100 tests without; the 100 is estimated (CV 25%)"),
    "c_organization": d.gamma_range(100_000.0, 200_000.0, D, VDP + ": EUR 100,000 to 200,000 (2009), rescaled", paper_base=153_744.0),
}

BESSEY19 = "Bessey 2019, Table 1 and supplement S2"
SCID = {
    "incidence": d.beta_ess(82.0 + 4_012_522.0, P, BESSEY19 + ": Beta(82; 4,012,522), 1 in 39,857 to 1 in 61,527; re-centered"),
    "tcl": d.each(d.beta_ess(7.2 + 325_208.0, P, ""), d.beta_ess(2.5 + 325_213.0, P, ""), d.beta_ess(3.3 + 325_212.0, P, ""), d.beta_ess(3.3 + 325_212.0, P, ""),
                  prov=P, basis=BESSEY19 + ": Beta(7.2; 325,208), Beta(2.5; 325,213), Beta(3.3; 325,212) twice (denominators 10% of births, to widen them)"),
    "presumptive": d.beta_ess(2.096 + 5_079.0, P, BESSEY19 + ": Beta(2.096; 5,079), 0.0035% to 0.1018%"),
    "sensitivity": d.beta_ess(1_567.17 + 15.83, P, BESSEY19 + ": Beta(1,567.17; 15.83), 0.985 to 0.998"),
    "family_history": d.beta_ess(82.0, P, BESSEY19 + ": Beta(25; 57), 0.21 to 0.41"),
    "mortality": d.each(d.each(d.beta_range(0.0011, 0.0763, D, ""), d.beta_range(0.0179, 0.234, D, ""), prov=D, basis=""),
                        d.each(d.beta_ess(48.0, P, ""), d.beta_ess(31.0, P, ""), prov=P, basis=""), prov=P,
                        basis=BESSEY19 + ": early deaths 0.11% to 7.63% and 1.79% to 23.4% (printed as lognormal odds ratios; drawn as Beta on the CIs), "
                                         "late Beta(17; 31) and Beta(12; 19), re-centered"),
    "utility": d.each(d.beta_ess(212.39 + 6.62, P, ""), d.beta_ess(165.35 + 21.89, P, ""), prov=P, after=d.descending,
                      basis=BESSEY19 + ": Beta(212.39; 6.62) and Beta(165.35; 21.89), re-centered on 0.95 and 0.82 (their means are 0.970 and 0.883)"),
    "age_death": d.each(d.est_years(), d.est_years(), prov=E, basis=d.CONVENTIONS["years"] + "; no ages printed"),
    "genome_sensitivity": d.est_prob(False, "more than a dozen genes; some cases have no monogenic cause found"),
    "genome_in_time": d.est_prob(False, "SCID infections usually begin after two months"),
    "genome_fp": GENOME_FP,
    "c_test": d.est_transfer("Bessey's GBP 3.50; GBP 1.50 to 4.50 are scenarios, not an interval"),
    "c_presumptive": d.est_transfer("no range printed"),
    "c_dx": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + "; one multiplier on both diagnosis costs"),
    "c_tcl_follow": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + "; one multiplier on the four follow-up costs"),
    "c_hsct": d.each(d.gamma_cv(0.22, D, ""), d.gamma_cv(0.134, D, ""), prov=D,
                     basis=BESSEY19 + ": no range on the cost; the non-critical stays drive it, 82.6 days (50.3 to 122.8) early and 144 (108.6 to 184.3) late, "
                                      "whose relative spreads are applied"),
    "c_death_pre": d.est_transfer("no range printed"),
    "c_follow_year": d.scale(d.CV_COST_TRANSFER, E, d.CONVENTIONS["transfer"] + "; one multiplier on the three yearly follow-up costs"),
}

_BUILT: dict[str, dict[str, d.Dist]] = {}


class _Tables(dict):  # type: ignore[type-arg]
    def __missing__(self, model: str) -> dict[str, d.Dist]:
        if model == "sma":
            self[model] = _sma()
            return self[model]
        raise KeyError(model)


TABLES: dict[str, dict[str, d.Dist]] = _Tables(mcad=MCAD, pompe=POMPE, krabbe=KRABBE, xald=XALD, pku=PKU, cf=CF, scid=SCID)

__all__ = ["CF", "KRABBE", "MCAD", "PKU", "POMPE", "SCID", "TABLES", "XALD"]
