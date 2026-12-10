# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Economist's models for pediatric pathways (first pass 2026-10-05; researched models added 2026-10-07).

Per CARRIER IDENTIFIED AT BIRTH by genomic screening, against usual care, with
the sequencing already paid for (the engine's sunk-test convention). Every
parameter is tagged: `published` (printed in a source, key in the registry
inputs), `derived` (arithmetic on printed numbers) or `assumption` (nobody
printed it; the value is the modeler's and is varied). QALYs and costs are
discounted at 3%. Nothing here is a measured screening effect: these are
structured bounds that show which unknown decides the sign.

`python3 -m econ.pediatric_models` prints the tables; `python3 -m tools.build_pediatric_models`
regenerates data/pediatric_registry/economist_models.json and the registry slots.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pediatric_models` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pediatric_models"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pediatric_models", _sys.modules[__name__])

import json
import pathlib
import re
import sys

from econ.parameters.params import price_year as _price_year
from econ.research.pediatric_models_base import _P, LAMBDA, R, _disc, annuity, nmb

# `pediatric_models_base` holds the helpers this module shares with the wave-1 and hemochromatosis modules: they import them from
# there, never from here (no import cycle), and each name stays importable from here.
OUT = pathlib.Path(__file__).resolve().parents[2] / "data" / "pediatric_registry" / "economist_models.json"

COST_YEAR = _price_year()
#: The year of the CMS 2024 payment tables (physician, outpatient, inpatient) and the Medicaid 2024 prices the 2026-10-15 research
#: records were typed from. Those values are stamped with it, and `restate` carries them to COST_YEAR.
CMS_PRICE_YEAR = 2024
def cost_factor(year: int | None) -> float:
    """Factor restating a cost from `year` dollars to COST_YEAR dollars with the engine's BLS CPI-U medical-care index.
    None (an assumption stated in current dollars) is not restated; any year the index does not cover is an error, never a
    silent 1.0."""
    if year is None:
        return 1.0
    # ONE INDEX (P2.0, 2026-11-30): the shared `data/econ/currency_conversion.json` now holds 1990-2004 at the BLS's 3 decimals; this
    # module's own pre-2006 table (the same series rounded to 1 decimal) is gone, so a year restates the same way everywhere
    from econ.totals.modeled_total import CPI_MEDICAL_CARE as table
    if year not in table:
        raise ValueError(f"no medical-care price index for {year}; add the year or state the cost in a covered year")
    return table[COST_YEAR] / table[year]


def _to_cms_year(year: int) -> float:
    """Factor from `year` dollars to CMS_PRICE_YEAR dollars: a CMS 2024 floor stored in an older source's dollars divides by it."""
    return cost_factor(year) / cost_factor(CMS_PRICE_YEAR)


def restate(params: dict) -> dict:
    """Parameters with every price_year-tagged cost restated to COST_YEAR dollars. The model functions run on this, so
    the stored `value` stays the number printed in the source and the restatement is visible, not baked in."""
    out = {}
    for k, v in params.items():
        py = v.get("price_year")
        if py is None or py == COST_YEAR:
            out[k] = v
        else:
            out[k] = {**v, "value": v["value"] * cost_factor(py)}
    return out


def evaluate(name: str, params=None):
    """(qaly, cost) of a model with its costs restated to COST_YEAR dollars."""
    fn, base, _ = MODELS[name]
    return fn(restate(base if params is None else params))


def sources_of(basis: str) -> list[str]:
    """Citation ids named in a parameter's basis: PMIDs and [web:...] tokens."""
    ids = []
    for m in re.finditer(r"PMID ((?:\d{6,9}(?:,? ?(?:and )?)?)+)", basis):
        ids += re.findall(r"\d{6,9}", m.group(1))
    ids += re.findall(r"\[(web:[a-z0-9-]+)\]", basis)
    return list(dict.fromkeys(ids))


# ── retinoblastoma (non-familial RB1 carriers; familial infants are screened already) ──
def retinoblastoma(p):
    pen = p["penetrance"]["value"]
    d_enuc = p["enucleation_unscreened"]["value"] - p["enucleation_screened"]["value"]
    qaly = pen * (d_enuc * p["qaly_loss_per_enucleation"]["value"]
                  + p["rb_death_risk"]["value"] * p["death_preventable_share"]["value"]
                  * p["qaly_loss_per_death"]["value"])
    cost = p["surveillance_cost"]["value"] + p["counselling_cost"]["value"]
    return qaly, cost


RB_BASE = {
    "penetrance": _P(0.75, "published", "PMID 33767345 modeled 75.3% by age 20; UK Biobank 25% is a lower bound (PMID 42760334)"),
    "enucleation_unscreened": _P(0.59, "derived", "Michigan RB1-carrier cases: surgery in 40 of 68 (PMID 42586985), taken as enucleation"),
    "enucleation_screened": _P(0.087, "published", "Paris familial series: 2 of 23 screened (PMID 21921957)"),
    "qaly_loss_per_enucleation": _P(2.0, "assumption", "discounted lifetime vision-health loss of an enucleated child with a seeing fellow eye; no RB-specific utility exists"),
    "rb_death_risk": _P(0.044, "derived", "3 RB deaths among 68 RB1-carrier cases (PMID 42586985)"),
    "death_preventable_share": _P(0.5, "assumption", "share of RB deaths an exam schedule from birth would prevent"),
    "qaly_loss_per_death": _P(25.0, "assumption", "0.9 x discounted life expectancy of a young child (about 28 years at 3%)"),
    "surveillance_cost": _P(12_000.0, "assumption", "about 33 exams to age 8 (Yeh 2021 schedule, PMID 33767345), some under anesthesia; no unit cost found"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── congenital long QT (genotype-first carriers, unselected) ──
def long_qt(p):
    ev = (p["penetrance_multiplier"]["value"] * p["untreated_event_risk_18"]["value"] * p["lifetime_multiplier"]["value"]
          * p["not_treated_before_event"]["value"] * p["beta_blocker_rrr"]["value"] * p["adherence"]["value"])
    qaly = ev * p["qaly_loss_per_event"]["value"]
    cost = (p["surveillance_cost_year"]["value"] * annuity(p["surveillance_years"]["value"])
            * (1 - p["diagnosed_anyway"]["value"]) + p["counselling_cost"]["value"])
    return qaly, cost


LQT_BASE = {
    "penetrance_multiplier": _P(0.3, "assumption", "genotype-first carriers versus tertiary-referred patients; no screen-detected penetrance is printed"),
    "untreated_event_risk_18": _P(0.183, "derived", "(7.3% ACA + 1.3% SCD before 18 on therapy, PMID 40599130) / (1 - 0.53 beta-blocker reduction)"),
    "lifetime_multiplier": _P(2.0, "assumption", "events after 18 as a multiple of events before 18, so benefits and the lifelong surveillance cost cover the same years (Priori 2003, PMID 12736279: 30-46% cumulative event risk before 40 in proband families)"),
    "not_treated_before_event": _P(0.313, "published", "31.3% of pediatric LQTS present with symptoms (PMID 40599130)"),
    "beta_blocker_rrr": _P(0.53, "published", "53% reduction in ACA/SCD in children (Goldenberg 2008, PMID 18427136; a registry association, not a screening effect)"),
    "adherence": _P(0.8, "assumption", "uptake and adherence of a treatment started after a birth result"),
    "qaly_loss_per_event": _P(20.0, "assumption", "SCD loses about 27 discounted QALYs; survivors of arrest lose part"),
    "surveillance_cost_year": _P(1819.5, "published", "median first-year reimbursement after genetic counseling, a proxy (PMID 39400486); price year not stated"),
    "surveillance_years": _P(70.0, "assumption", "lifelong surveillance"),
    "diagnosed_anyway": _P(0.2, "assumption", "carriers who would be found by cascade testing under usual care"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── neonatal diabetes (KCNJ11/ABCC8 activating) ──
def neonatal_diabetes(p):
    pdm = p["penetrance"]["value"]
    weeks = p["weeks_saved"]["value"]
    qaly = pdm * (p["switch_success"]["value"] * (weeks / 52) * p["utility_gain_su"]["value"]
                  + p["dka_share_usual"]["value"] * p["dka_avoided_share"]["value"] * p["qaly_loss_dka"]["value"])
    cost = (p["monitoring_cost"]["value"] + p["counselling_cost"]["value"]
            - pdm * p["dka_share_usual"]["value"] * p["dka_avoided_share"]["value"] * p["dka_cost"]["value"])
    return qaly, cost


NDM_BASE = {
    "penetrance": _P(0.654, "published", "crude proportion of KATP-variant carriers with diabetes (PMID 17446535); not an age curve"),
    "weeks_saved": _P(10.0, "published", "median delay from clinical diagnosis to genetic referral (PMID 26231457)"),
    "switch_success": _P(0.9, "published", "44 of 49 stop insulin on sulfonylurea (PMID 16885550)"),
    "utility_gain_su": _P(0.10, "published", "sulfonylurea increment used by Greeley 2011 (PMID 21273495), borrowed from type 1/2 data"),
    "dka_share_usual": _P(0.3, "assumption", "share presenting in ketoacidosis under usual care; no figure found"),
    "dka_avoided_share": _P(0.5, "assumption", "share of those a birth result prevents by glucose monitoring"),
    "qaly_loss_dka": _P(0.02, "assumption", "one admission"),
    "dka_cost": _P(20_000.0, "assumption", "one pediatric ICU admission"),
    "monitoring_cost": _P(500.0, "assumption", "early glucose monitoring"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── cerebrotendinous xanthomatosis (biallelic CYP27A1): a PRICE bound ──
#: sex-averaged median weight (kg) at the middle of each year of age 0-17: WHO standards under 2, CDC 2000 charts from 2
#: [web:cdc-who-wtage] [web:cdc-growth-wtage]; an adult takes the adult dose
CTX_CHILD_WEIGHT_KG = (7.6, 10.6, 13.2, 14.9, 17.0, 19.2, 21.6, 24.1, 27.0, 30.4, 34.3, 38.6, 43.2, 47.8, 52.1, 55.7, 58.6, 60.8)


def _ctx_dose_share(age: int, mg_per_kg: float) -> float:
    """A child's chenodiol dose as a share of the adult 750 mg/day (decision D-017): mg_per_kg x the median weight, in whole 250 mg
    tablets at or below that maximum, as the EU label doses children [web:ema-chenodiol-2017]; below one tablet, the exact dose."""
    if age >= len(CTX_CHILD_WEIGHT_KG):
        return 1.0
    mg = mg_per_kg * CTX_CHILD_WEIGHT_KG[age]
    return min(750.0, 250.0 * (mg // 250.0) if mg >= 250.0 else mg) / 750.0


def ctx(p):
    start = p["start_age"]["value"]
    usual = p["usual_start_age"]["value"]
    price = p["annual_price"]["value"]
    # the drug years from the start to the usual start, each weighted by the dose share at that age (present value at birth)
    years, a = 0.0, start
    while a < usual - 1e-9:
        b = min(usual, int(a) + 1.0)
        years += _ctx_dose_share(int(a), p["child_mg_per_kg"]["value"]) * (annuity(b) - annuity(a))
        a = b
    return p["qaly_gain"]["value"], price * years + p["counselling_cost"]["value"]


CTX_BASE = {
    "annual_price": _P(697_663.0, "derived", "SingleCare discount listing $57,342 per 90 x 250 mg tablets, 3 a day (price year not stated); the only price found [web:singlecare-ctexli]"),
    "start_age": _P(5.0, "assumption", "age at which treatment would start after a birth result; the label is adults only and a payer policy needs symptoms"),
    "usual_start_age": _P(32.0, "published", "US mean age at diagnosis (PMID 30017468)"),
    "horizon": _P(75.0, "assumption", "treated to age 75"),
    "qaly_gain": _P(6.0, "assumption", "discounted QALYs from stabilized neurologic disability when started early (Dutch cohort: 100% vs 58% stabilized, PMID 30530799)"),
    "counselling_cost": _P(500.0, "assumption", "confirmation (sterol profile) and counseling"),
    "child_mg_per_kg": _P(15.0, "proxy_published", "a child's chenodiol dose: up to 15 mg/kg/day in whole 250 mg tablets, starting at 5 "
                                                   "mg/kg/day (EU label, children from 1 month [web:ema-chenodiol-2017]; the US label is adults "
                                                   "only), so the median child takes one tablet a day at ages 4-9 and two at 10-13 and the adult "
                                                   "750 mg from 14 (decision D-017; WAS the adult dose from the start)"),
}

# ── familial adenomatous polyposis (APC, genotype-first carriers) ──
def apc(p):
    classic = p["share_classic_polyposis"]["value"]
    unknown = p["share_not_otherwise_known"]["value"]
    loss = p["utility"]["value"] * annuity(p["life_expectancy"]["value"], p["age_at_crc_death"]["value"])
    qaly = classic * unknown * p["crc_death_unscreened"]["value"] * p["share_prevented"]["value"] * loss
    colon = p["n_colonoscopies"]["value"] * p["colonoscopy_cost"]["value"] * (1 + R) ** -p["colonoscopy_age"]["value"]
    # the avoided treatment is a cost at the age the cancer is found, discounted to birth like the QALYs (decision D-020)
    offset = classic * unknown * p["crc_at_diagnosis_unscreened"]["value"] * p["crc_treatment_cost"]["value"] \
        * (1 + R) ** -p["age_at_crc_diagnosis"]["value"]
    # the screened arm's prophylactic colectomy, against usual care's colectomy at diagnosis for the probands without cancer; for those
    # with cancer the resection is inside the first-year cancer cost, so it is not charged twice (decision D-022)
    colectomy = classic * unknown * p["colectomy_cost"]["value"] * (
        (1 + R) ** -p["colectomy_age"]["value"]
        - (1 - p["crc_at_diagnosis_unscreened"]["value"]) * (1 + R) ** -p["usual_dx_age"]["value"])
    return qaly, colon + colectomy + p["counselling_cost"]["value"] - offset


APC_BASE = {
    "share_classic_polyposis": _P(0.08, "published", "clinical polyposis in 8% of genotype-first APC P/LP carriers (PMID 37542411, 24 carriers)"),
    "share_not_otherwise_known": _P(0.3, "derived", "21.2% de novo (PMID 39932215) plus an assumed 9% of families never reached by cascade testing"),
    "crc_at_diagnosis_unscreened": _P(0.69, "published", "colorectal cancer already present at diagnosis in 142 of 205 probands (PMID 8545620)"),
    "crc_death_unscreened": _P(0.35, "assumption", "about half of presenting cancers fatal; 9 of 10 CRC deaths were in people never diagnosed with FAP (PMID 39932215)"),
    "share_prevented": _P(0.9, "assumption", "share of those deaths prevented by prophylactic colectomy after early diagnosis"),
    "age_at_crc_death": _P(49.6, "published", "mean age at death in FAP (PMID 39932215)"),
    "life_expectancy": _P(80.0, "assumption", "age to which the lost years are counted"),
    "utility": _P(0.85, "assumption", "average utility of the years lost"),
    "n_colonoscopies": _P(3.0, "assumption", "colonoscopies in adolescence before the phenotype is settled"),
    "colonoscopy_cost": _P(3_000.0, "assumption", "US colonoscopy with sedation; the only printed unit cost is a Japanese 2020 model"),
    "colonoscopy_age": _P(14.0, "assumption", "mean age at those colonoscopies (testing offered from about 10, colonoscopy from about 12)"),
    "crc_treatment_cost": _P(17_000.0, "published", "first-year CRC treatment cost, stages I-IV averaged from 12,367-25,178 USD (2020, PMID 37649281)"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
    "age_at_crc_diagnosis": _P(43.0, "published", "median age at colorectal cancer diagnosis in 161 FAP patients treated 1980-1995 (Bertario 1999, PMID "
                                                  "9935197); the avoided treatment cost is discounted to birth from this age (decision D-020; WAS "
                                                  "undiscounted). Range 35 to 49.6, the mean age at death in FAP (PMID 39932215)"),
    "colectomy_cost": _P(24_827.94, "derived", "one prophylactic colectomy episode in a young FAP carrier at CY2024 Medicare prices: the national "
                                               "average payment for MS-DRG 331 (major small and large bowel procedures without CC or MCC), $15,961.12, "
                                               "per admission [web:cms-inpatient-by-drg-2024], plus the surgeon's national average allowed amount "
                                               "[web:cms-physician-by-service-2024]: colectomy with ileorectal anastomosis (44210) $17,408.57, a "
                                               "two-stage ileal pouch-anal anastomosis (44211, then 44620) $34,246.45, proctocolectomy with "
                                               "ileostomy (44212) $17,676.10, weighted by the screened-patient mix of 52%, 44% and 4% (Koskenvuo "
                                               "2020, PMID 32441460). Low $18,923.98 (91% ileorectal, Anele 2020, PMID 33093367); high $34,696.85 "
                                               "(every admission in DRG 330, with a CC). Two IPAA admissions is an assumption (decision D-022)",
                         price_year=2024),
    "colectomy_age": _P(24.0, "proxy_published", "median age at prophylactic colectomy for classical FAP diagnosed after 2000, Leiden (Vasen 2019, PMID "
                                                 "31401889; 19 before 2000); Finnish screened relatives 25.2 (Koskenvuo 2020, PMID 32441460); "
                                                 "range 19 to 27 (IPAA, Bouchiba 2024, PMID 39787348). Ages of the patients operated so far, so "
                                                 "probably low (decision D-022)"),
    "usual_dx_age": _P(35.8, "proxy_published", "age at diagnosis, and so at colectomy, of usual-care probands without cancer: the average age at "
                                                "diagnosis of FAP patients presenting with symptoms in the St Mark's registry, 35.8 (range 4-72; ACG "
                                                "guideline, Syngal 2015, PMID 25645574, which lists significant symptoms as an indication for "
                                                "immediate surgery); Finnish probands 36.8 (Heiskanen 2000, PMID 11199368), Swedish 39 (Bjork 1999, "
                                                "PMID 10636071), the high. All probands, so probably high for those without cancer; the low of 30 "
                                                "is an assumption (decision D-022)"),
}


# ── catecholaminergic polymorphic VT (RYR2 genotype-first carriers) ──
def cpvt(p):
    first_event = p["penetrance_multiplier"]["value"] * p["event_by_18_relatives"]["value"] * p["lifetime_multiplier"]["value"]
    fatal = first_event * p["fatal_given_event"]["value"] * p["found_only_after_event"]["value"] \
        * p["therapy_rrr"]["value"] * p["adherence"]["value"]
    qaly = fatal * p["qaly_loss_per_death"]["value"]
    cost = (p["surveillance_cost_year"]["value"] * annuity(p["surveillance_years"]["value"])
            * (1 - p["diagnosed_anyway"]["value"]) + p["counselling_cost"]["value"])
    return qaly, cost


CPVT_BASE = {
    "event_by_18_relatives": _P(0.14, "published", "event-free survival 86% at 15 years in relatives of probands (PMID 34333088); family-ascertained, so an upper bound"),
    "penetrance_multiplier": _P(0.3, "assumption", "genotype-first carriers versus relatives of probands; no screen-detected penetrance is printed"),
    "lifetime_multiplier": _P(1.5, "assumption", "events after 18 as a multiple of events before 18 (onset can reach the fourth decade, PMID 20301466)"),
    "fatal_given_event": _P(0.15, "derived", "about 30% of untreated affected have an arrest (PMID 20301466); about half of arrests fatal without resuscitation"),
    "found_only_after_event": _P(0.7, "derived", "61% (NSW) to 71% (Japan) of pediatric probands are de novo and so not found by cascade testing (PMID 40562455, PMID 35135837)"),
    "therapy_rrr": _P(0.7, "assumption", "reduction in fatal events on beta-blocker or flecainide; 25% treatment failure on therapy (PMID 25713214)"),
    "adherence": _P(0.8, "assumption", "adherence to treatment started after a birth result; 4 of 7 sudden deaths were non-compliant (PMID 38588993)"),
    "qaly_loss_per_death": _P(22.0, "assumption", "discounted QALYs lost by a death in childhood or youth"),
    "surveillance_cost_year": _P(1819.5, "published", "median first-year cardiology reimbursement, a proxy (PMID 39400486); price year not stated"),
    "surveillance_years": _P(70.0, "assumption", "lifelong surveillance"),
    "diagnosed_anyway": _P(0.3, "assumption", "carriers who would be found by cascade testing under usual care"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── GLUT1 deficiency (SLC2A1, mostly de novo): diet started before symptoms ──
def glut1(p):
    gain = p["penetrance"]["value"] * p["years_earlier"]["value"] * p["qaly_per_year_earlier"]["value"] * p["efficacy_share"]["value"]
    start = p["years_earlier"]["value"]
    diet = (p["diet_food_extra_year"]["value"] + p["diet_support_year"]["value"]) * start * (1 + R) ** -(start / 2)
    offset = p["penetrance"]["value"] * p["avoided_cost_year"]["value"] * start * (1 + R) ** -(start / 2)
    return gain, diet - offset + p["counselling_cost"]["value"]


GLUT1_BASE = {
    "penetrance": _P(0.9, "assumption", "share of reportable SLC2A1 variants that cause disease; no penetrance is printed (not found)"),
    "years_earlier": _P(4.1, "derived", "median diagnostic delay 49 months in Argentina (Armeno 2026, PMID 41626780); US delay not found"),
    "qaly_per_year_earlier": _P(0.10, "assumption", "utility lost per year of untreated seizures and developmental harm"),
    "efficacy_share": _P(0.5, "assumption", "share of that loss a presymptomatic diet prevents; age at diet start did not correlate with seizure control in 44 patients (Klepper 2026)"),
    "diet_food_extra_year": _P(1_100.0, "derived", "ketogenic food cost in GLUT1 patients $143-185 a month, 1.75-3.5 times the USDA liberal plan (nine patients, Children's Mercy 2019 [web:childrens-mercy-2019]): extra = $61-132 a month, 2019 USD, midpoint annualized"),
    "diet_support_year": _P(2_000.0, "assumption", "dietitian visits, supplements and monitoring for a ketogenic diet; no cost found"),
    "avoided_cost_year": _P(6_000.0, "assumption", "antiseizure drugs, admissions and the diagnostic work-up avoided in the delay years"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}


# ── X-linked hypophosphatemia (PHEX): NOT wired, no X-linked state reading exists ──
def xlh(p):
    gain = p["share_no_family_history"]["value"] * p["height_sds_gain"]["value"] * p["share_attributable"]["value"] * p["qaly_per_sds"]["value"]
    years = p["usual_start_age"]["value"] - p["early_start_age"]["value"]
    cost = p["share_no_family_history"]["value"] * p["therapy_cost_year"]["value"] * years * (1 + R) ** -p["early_start_age"]["value"] \
        + p["counselling_cost"]["value"]
    return gain, cost


XLH_BASE = {
    "share_no_family_history": _P(0.334, "published", "116 of 347 children had no known family history (PMID 41185884): a birth result is new information only for them"),
    "height_sds_gain": _P(1.0, "derived", "predicted adult height SDS -0.2 treated before age 1 versus -1.2 after (PMID 12915641, 19 patients, p=0.06, confounded)"),
    "share_attributable": _P(0.5, "assumption", "share of that difference due to timing rather than severity"),
    "qaly_per_sds": _P(0.3, "assumption", "discounted QALYs per SDS of adult height, standing for mobility, pain and surgery; the only pediatric utility is 0.83 (China, PMID 40050024)"),
    "usual_start_age": _P(2.7, "published", "mean age at diagnosis without family history (PMID 41185884)"),
    "early_start_age": _P(0.5, "assumption", "age at treatment start after a birth result and confirmation"),
    "therapy_cost_year": _P(2_000.0, "assumption", "conventional phosphate and calcitriol; burosumab is CAD 129,780 to 1,168,196 a year (CADTH 2020) and would make this strongly negative"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── Wilson disease (biallelic ATP7B): zinc from birth for every genotype-positive child ──
def wilson(p):
    pen = p["penetrance"]["value"]
    qaly = pen * p["share_prevented"]["value"] * (p["death_or_transplant"]["value"] * p["qaly_loss_death_or_tx"]["value"]
                                                   + p["neurologic_share"]["value"] * p["neuro_qaly_loss"]["value"])
    zinc = p["zinc_cost_year"]["value"]
    life, usual = p["horizon"]["value"], p["usual_start_age"]["value"]
    # the avoided transplant is a cost at the age it would happen, discounted to birth like the QALYs (decision D-025)
    cost = zinc * annuity(life) - pen * zinc * annuity(life, usual) \
        - pen * p["death_or_transplant_tx_share"]["value"] * p["share_prevented"]["value"] * p["transplant_cost"]["value"] \
        * (1 + R) ** -p["transplant_age"]["value"] + p["counselling_cost"]["value"]
    return qaly, cost


WILSON_BASE = {
    "penetrance": _P(0.23, "derived", "clinical prevalence 1:30,000 over genotype frequency 1:7,026 (PMID 23518715, 32248359); AASLD: not fully penetrant"),
    "share_prevented": _P(0.8, "assumption", "share of symptomatic outcomes prevented by treatment from birth; 0 of 24 presymptomatic children became symptomatic on zinc (PMID 28452067, single arm)"),
    "death_or_transplant": _P(0.15, "derived", "7.4% died and 8% needed a liver transplant over about 15 years (PMID 24076416)"),
    "death_or_transplant_tx_share": _P(0.08, "published", "8% required liver transplant (PMID 24076416)"),
    "qaly_loss_death_or_tx": _P(7.0, "assumption", "mean discounted QALYs lost by death (about 8.6) or by transplant morbidity (about 3)"),
    "neurologic_share": _P(0.4, "assumption", "share presenting with neurologic disease (mean age 28.8 vs 21.2 for hepatic, PMID 24076416)"),
    "neuro_qaly_loss": _P(1.5, "assumption", "discounted QALYs lost to residual neurologic disability"),
    "zinc_cost_year": _P(1_575.0, "published", "mean annual pharmacy cost of zinc, adherent US patients (PMID 41718944); price year not stated"),
    "horizon": _P(80.0, "assumption", "lifelong treatment"),
    "usual_start_age": _P(25.0, "derived", "diagnosis at a mean of 21.2 (hepatic) and 28.8 (neurologic) years (PMID 24076416)"),
    "transplant_cost": _P(350_000.0, "assumption", "liver transplant episode; no US transplant cost was retrieved"),
    "counselling_cost": _P(500.0, "assumption", "confirmation (ceruloplasmin, copper) and counseling visit"),
    "transplant_age": _P(21.2, "proxy_published", "age at which an avoided transplant would happen: a transplant follows hepatic decompensation at or "
                                                  "near diagnosis, and hepatic presentations were diagnosed at 21.2 +/- 12.0 years in the Austrian "
                                                  "cohort (Beinhardt 2013, PMID 24076416); 156 of 671 US Wilson transplants were in children (UNOS "
                                                  "1987-2016, Ismail 2020, PMID 32314442). Range one SD either side, 9.2 to 33.2. The avoided "
                                                  "transplant cost is discounted to birth from this age (decision D-025; WAS undiscounted)"),
}


# ── Von Hippel-Lindau (VHL): surveillance from childhood for carriers not known through family ──
def vhl(p):
    pen = p["penetrance"]["value"]
    unknown = p["share_not_otherwise_known"]["value"]
    life_loss = p["utility"]["value"] * annuity(p["life_expectancy"]["value"], p["age_at_death"]["value"])
    qaly = pen * unknown * p["share_prevented"]["value"] * (p["vhl_death_share"]["value"] * life_loss + p["morbidity_qaly_loss"]["value"])
    surv = p["surveillance_cost_year"]["value"]
    cost = unknown * surv * (annuity(p["horizon"]["value"], p["surveillance_start_age"]["value"])
                              - annuity(p["horizon"]["value"], p["usual_diagnosis_age"]["value"])) + p["counselling_cost"]["value"]
    return qaly, cost


VHL_BASE = {
    "penetrance": _P(0.87, "published", "87% by age 60 (Denmark, PMID 27966541)"),
    "share_not_otherwise_known": _P(0.4, "assumption", "carriers not found through family: de novo plus incomplete cascade testing"),
    "share_prevented": _P(0.4, "assumption", "share of VHL mortality and morbidity avoided by surveillance from childhood; no comparison was found"),
    "vhl_death_share": _P(1.0, "derived", "79% of deaths VHL-related (PMID 27539272); counted as the whole mean life-expectancy gap"),
    "age_at_death": _P(60.0, "published", "mean life expectancy 60 (female) to 67 (male) for carriers born in 2000 (PMID 27539272)"),
    "life_expectancy": _P(78.0, "assumption", "age to which the lost years are counted"),
    "utility": _P(0.85, "assumption", "average utility of the years lost"),
    "morbidity_qaly_loss": _P(1.0, "assumption", "discounted QALYs lost to vision, CNS and renal morbidity before death"),
    "surveillance_cost_year": _P(3_500.0, "assumption", "annual eye exam, metanephrines and MRI every two years with sedation in childhood; no unit cost found"),
    "surveillance_start_age": _P(5.0, "published", "metanephrines from age 5, ophthalmology from age 1 (GeneReviews PMID 20301636)"),
    "usual_diagnosis_age": _P(34.5, "published", "mean age at diagnosis, Korea claims (PMID 42448726)"),
    "horizon": _P(75.0, "assumption", "lifelong surveillance"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── SCN1A Dravet (severe loss-of-function or de novo missense; GEFS+ NOT priced) ──
def dravet(p):
    yrs = p["years_earlier"]["value"]
    deaths = p["mortality_per_year"]["value"] * p["years_at_risk"]["value"] * p["preventable_share"]["value"]
    qaly = p["penetrance"]["value"] * (yrs * p["utility_gain_per_year"]["value"] + deaths * p["qaly_loss_per_death"]["value"])
    cost = (p["confirmation_cost"]["value"] + p["monitoring_cost"]["value"] + p["drug_cost_year"]["value"] * yrs
            - p["penetrance"]["value"] * p["avoided_cost_share"]["value"] * p["seizure_cost_year"]["value"] * yrs)
    return qaly, cost


DRAVET_BASE = {
    "penetrance": _P(0.9, "assumption", "share of reportable severe SCN1A variants that cause Dravet; the yield is phenotype-ascertained, so near 1"),
    "years_earlier": _P(3.0, "derived", "Dravet diagnosis at 1.6 to 9.2 years across studies (PMID 38252068), first seizure in year 1; midpoint-range assumption of years gained"),
    "utility_gain_per_year": _P(0.08, "assumption", "utility gained per year of earlier syndrome-specific therapy and avoided aggravating drugs; seizure-state utilities span 0.171 to 0.778 (PMID 34774333)"),
    "mortality_per_year": _P(0.01584, "published", "15.84 deaths per 1000 person-years (PMID 27810515)"),
    "years_at_risk": _P(20.0, "assumption", "years over which that mortality applies"),
    "preventable_share": _P(0.03, "assumption", "share of deaths an earlier diagnosis and emergency plan prevent"),
    "qaly_loss_per_death": _P(25.0, "assumption", "discounted QALYs lost by a death in childhood or youth"),
    "confirmation_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
    "monitoring_cost": _P(2_000.0, "assumption", "baseline EEG and neurology visits after a birth result"),
    "drug_cost_year": _P(8_000.0, "assumption", "syndrome-specific drugs started earlier (they are given after diagnosis anyway)"),
    "seizure_cost_year": _P(31_278.0, "published", "direct cost per patient-year, lower bound, USD 2017 (PMID 30831405)"),
    "avoided_cost_share": _P(0.1, "assumption", "share of seizure-related cost avoided in the years gained"),
}

# ── tuberous sclerosis complex (TSC1/TSC2): serial EEG and preventive vigabatrin ──
def tsc(p):
    inc = p["share_unrecognised"]["value"] * p["penetrance"]["value"]
    dre_avoided = inc * p["epilepsy_share"]["value"] * p["dre_reduction"]["value"] * p["trial_weight"]["value"]
    spasms_avoided = inc * p["spasms_reduction"]["value"] * p["trial_weight"]["value"]
    qaly = dre_avoided * p["qaly_per_dre_avoided"]["value"] + spasms_avoided * p["qaly_per_spasms_avoided"]["value"]
    cost = (p["share_unrecognised"]["value"] * (p["eeg_monitoring_cost"]["value"]
            + p["penetrance"]["value"] * p["vigabatrin_cost"]["value"])
            - dre_avoided * p["dre_cost_pv"]["value"] + p["counselling_cost"]["value"])
    return qaly, cost


TSC_BASE = {
    "share_unrecognised": _P(0.5, "assumption", "genotype-positive infants not recognized (prenatal cardiac or skin findings, family) before the EEG window; not published"),
    "penetrance": _P(0.46, "derived", "33 of 61 genotype-first carriers had no recorded manifestation (PMID 42151584), so about 46% manifest or are diagnosed"),
    "epilepsy_share": _P(0.75, "assumption", "share of manifest infants who develop epilepsy"),
    "dre_reduction": _P(0.36, "derived", "EPISTOP drug-resistant epilepsy 28% vs 64% (PMID 33180985, Table 4)"),
    "trial_weight": _P(0.5, "assumption", "weight on the EPISTOP effect given PREVeNT (PMID 37638552) found none on cognition or drug-resistant epilepsy and a different primary endpoint"),
    "spasms_reduction": _P(0.40, "derived", "infantile spasms 0% vs 40% (EPISTOP, PMID 33180985)"),
    "qaly_per_dre_avoided": _P(3.0, "assumption", "about 0.15 utility over about 20 discounted years; seizure-state utilities span 0.17 to 0.78 (Lo 2022)"),
    "qaly_per_spasms_avoided": _P(0.3, "assumption", "short-term harm of infantile spasms"),
    "eeg_monitoring_cost": _P(15_000.0, "assumption", "about ten EEGs and neurology visits in the first two years; no unit cost found"),
    "vigabatrin_cost": _P(5_000.0, "assumption", "preventive vigabatrin and vision monitoring per treated infant"),
    "dre_cost_pv": _P(180_000.0, "assumption", "present value of excess cost of drug-resistant epilepsy (Betts 2020 reports excess charges, price year not stated)"),
    "counselling_cost": _P(500.0, "assumption", "confirmation and counseling visit"),
}

# ── Leber congenital amaurosis, biallelic RPE65: timing of voretigene versus symptom-led diagnosis ──
def _rpe65_gain(p, start):
    """Discounted-to-birth QALYs gained by treating from age `start` to 80 versus never treating, lifelong: the sum over ages
    start, start+1, ... of v^age x durability x (utility of treated moderate vision loss - untreated utility at that age), the untreated
    utility following the natural-history bands of Lloyd 2019 (EQ-5D-5L, PMID 30658988, Table 1): moderate under 10, severe 10-19,
    profound 20-29, counting fingers 30-39, hand motion or worse from 40. Computed here so that a utility cannot be mistyped."""
    g = lambda n: p[n]["value"]
    v = 1 / (1 + g("disc"))
    bands = ((10, g("u_mod")), (20, g("u_sev")), (30, g("u_prof")), (40, g("u_cf")), (999, g("u_hm")))
    total, age = 0.0, float(start)
    while age < g("horizon"):
        untreated = next(u for top, u in bands if age < top)
        total += v ** age * g("durability") * (g("u_mod") - untreated)
        age += 1.0
    return total


def rpe65(p):
    g = lambda n: p[n]["value"]
    v = 1 / (1 + g("disc"))
    f_act = g("p_confirm") * g("p_accept")
    treated_s = f_act * g("p_ind")
    resc = treated_s * (1 - g("p_u_treat"))            # treated only because of screening, if usual care never treats them
    acc = treated_s * g("p_u_treat")                   # treated in both arms, earlier with screening
    resc_late = resc * g("p_late_treat")               # of the missed children, those usual care treats late (label runs to 65)
    dA = g("a_u") - g("a_s")
    forgone = min(1.0, g("k_vf_loss") * g("w_vf") * dA)
    q_s = _rpe65_gain(p, g("a_s"))
    q_late = _rpe65_gain(p, g("a_late"))
    timing = dA * g("d_child") * v ** ((g("a_s") + g("a_u")) / 2) + forgone * q_s - g("harm_early")
    # adverse events are netted in both arms: screening treats every rescued child, usual care treats the late-treated share
    qaly = (resc * (q_s - g("ae_qaly_loss")) - resc_late * (g("f_late") * q_late - g("ae_qaly_loss"))
            + acc * timing - g("anxiety_qaly_loss"))
    drug = g("price_drug") + g("c_admin")
    s_med_late = g("s_med_pv") * g("f_late") * q_late / q_s
    cost = (g("c_workup")
            + treated_s * drug * (v ** g("a_s") - g("p_u_treat") * v ** g("a_u"))
            - resc_late * drug * v ** g("a_late")
            + resc * (g("c_ae") - g("s_med_pv")) - resc_late * (g("c_ae") - s_med_late))
    return qaly, cost


RPE65_BASE = {
    'disc': _P(0.03, 'published', '3% annual discount rate on costs and QALYs, to birth (decision point); same rate used by the voretigene models (PMID 31318398 Table 1)'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon in years; US life tables are used in the published model but the life expectancy was not looked up here (PMID 31318398); used in the lifelong treatment gain (_rpe65_gain) and s_med_pv, which are stored as numbers'),
    'assay_sensitivity': _P(0.87, 'derived', 'probability a true biallelic RPE65 newborn is reported as biallelic P/LP by short-read genome sequencing: 0.945 per-allele share judged function-affecting, 864 of 914 published alleles (PMID 26626312), squared and times 0.97 non-structural share (structural variants 3% of predicted-pathogenic carriers, PMID 40879297) = 0.87; generic newborn rWGS sensitivity 88.8% (PMID 36007526). NOT used inside the per-carrier function: the engine multiplies yield x assay_sensitivity x screen_uptake to get reported carriers'),
    'screen_uptake': _P(0.72, 'proxy_published', '4000 of 5555 approached families consented to genome screening (72.0%) in GUARDIAN, NYC (PMID 39446378); not RPE65-specific; not used inside the per-carrier function'),
    'p_confirm': _P(0.95, 'assumption', 'technical and phasing confirmation only: share of screen-reported biallelic RPE65 results confirmed as a true call with the two variants in trans on parental or long-read testing; short reads cannot phase (variant class structure PMID 40879297; generic newborn rWGS specificity 99.7%, PMID 36007526); no published RPE65 false-positive rate; mild-allele discount is carried in p_ind only'),
    'p_accept': _P(0.85, 'assumption', 'share of confirmed families that complete ophthalmic referral and accept subretinal gene therapy at about 1-1.5 years; no uptake study found; screening consent was 72% (PMID 39446378) and children are treated routinely at expert centers (PMID 41481309)'),
    'p_ind': _P(0.9, 'assumption', 'share of confirmed biallelic genotypes with a treatment indication (clinically significant disease and sufficient viable retina at 12-24 months); 91% of patients with a truncating allele have onset by age 1 vs 60% of missense/missense (PMID 34492281); mild partial-function phenotypes exist (PMID 41251530); viable-retina criteria vary (PMID 38627549); this is the only place where mild or hypomorphic alleles (2 gnomAD P/LP homozygotes vs 0.07 expected, own query; PMID 41251530) are discounted'),
    'p_u_treat': _P(0.8, 'assumption', 'share of indicated children whom usual care diagnoses genetically and treats while the retina is viable; US tertiary center completed genetic testing in 74% of patients with genetic eye disorders (PMID 42358619, adult-dominated), 25.7% of a launch-era RPE65 cohort were first diagnosed at 18 or older (PMID 30268864), 8 of 9 pediatric RPE65 patients were genetically diagnosed by age 6 in a German tertiary center (PMID 39596324)'),
    'a_s': _P(1.5, 'assumption', 'age at treatment after a birth result: label floor 12 months (FDA label; GeneReviews PMID 31725251), youngest child in the GOSH series treated at 15 months (PMID 41481309), plus about 0.25 years for confirmation and surgical scheduling'),
    'a_u': _P(6.88, 'published', 'median age at treatment of 14 children treated at Great Ormond Street, IQR 3.27-8.83 (PMID 41481309); real-world mean 19.5 years in launch-era PERCEIVE (PMID 38254722) is the upper bound; a UK single-center pediatric median, not a US incident cohort'),
    'k_vf_loss': _P(0.066, 'assumption', "VF-preservation SCENARIO parameter, not a measured effect: ratio of the natural-history III4e decline 25 degrees/year (PMID 30268864) to the trial treatment effect 378.7 degrees (PMID 28712537 Table 3) = 0.066 (RCT control-arm decline 76.7 degrees gives 0.203). The ratio is arithmetic on printed numbers; reading it as 'effect forgone per year of delay' assumes VF lost while waiting is permanent, which the RCT does not establish (treated patients regained about 300 degrees from a mean baseline of 333, PMID 28712537) and which the model's own utility bands contradict for ages under 10 (untreated 0.709 = treated)"),
    'w_vf': _P(0.0, 'assumption', 'weight on the VF-preservation scenario; base 0 = band-consistent (earlier treatment in children treated anyway gains almost nothing in VA/VF-defined utility states, PMID 30658988, because vision is relatively stable in the first decade, PMID 31725251); 1 = full scenario (waiting permanently forfeits a fixed share of the effect). Younger age predicted progressive chorioretinal atrophy (PMID 42117798) and early treatment of mild disease did well (PMID 40757766); no comparative evidence on timing exists'),
    'd_child': _P(0.02, 'assumption', 'utility gain per year of earlier treatment from night-vision/mobility improvement that the VA/VF-defined states (all moderate VI in young children, 0.709, PMID 30658988) do not capture; MLMT improved by 1.6 light levels (PMID 28712537); no pediatric utility for this found'),
    'q_treat_all': _P(5.37, 'derived', "discounted QALYs (to birth, 3%) gained by treating at 1.5 years vs never treating, lifelong: sum over ages 1.5-80 of v^age x 0.75 x (0.709 - untreated utility), untreated utility by decade 0.709 (age <10), 0.615 (10-19), 0.515 (20-29), 0.254 (30-39), 0.152 (40+) taken from Lloyd EQ-5D-5L states (PMID 30658988) mapped by natural history (VF about 865 degrees young, 85-90 degrees by 20, PMID 30268864; legally blind by 20 in half, all by the fourth decade, PMID 31725251) and Johnson 'HM or worse by early to mid 30s' (PMID 31318398); 0.75 is a durability factor (assumption; effect measured to 4 years, PMID 33798654). Cross-check: Johnson 9.5 and Zimmermann 1.3 QALY undiscounted-to-birth, listed not pooled (PMID 31318398, PMID 30711060)"),
    'harm_early': _P(0.045, 'assumption', 'QALY loss from earlier-treatment harm = 0.15 extra risk of progressive chorioretinal atrophy x 0.3 QALY per case; younger age and LCA diagnosis were associated with progressive atrophy, 9 of 25 treated (PMID 42117798); atrophy 27% (PMID 42486371) and 12.6% (PMID 38254722) overall'),
    'ae_qaly_loss': _P(0.1, 'assumption', 'QALY loss from surgical and drug adverse events in children treated only because of screening (cataract 20%, retinal tear 10%, endophthalmitis 2% in the label trials; 95% any TEAE, PMID 42486371); effect on utility not measured (PMID 38254722)'),
    'anxiety_qaly_loss': _P(0.002, 'assumption', 'parental/child anxiety from a presymptomatic result; no measure in the genomic screening abstracts read (PMID 39446378); NOT_FOUND'),
    'price_drug': _P(850000.0, 'published', 'US list price both eyes, 2 x 425,000 wholesale acquisition cost, price year 2017-2018 (PMID 30711060; PMID 31318398 Table 1); current price not verified; payer cost'),
    'c_admin': _P(25000.0, 'assumption', 'administration, anesthesia, facility, steroids and follow-up for bilateral subretinal surgery in a child; Medicare 2018 rates for the vitrectomy plus outpatient APC were only 4,535.33 (PMID 31318398), a floor; no US pediatric cost found'),
    'c_workup': _P(2000.0, 'assumption', 'net extra cost per screen-positive child of confirmatory/parental phasing test, counseling and infant ophthalmic work-up over what symptom-led diagnosis would cost anyway; no cost found (PROGRAM costs NOT_FOUND; CMS CLFS not queried; PMID 39446378 and PMID 36007526 print no per-infant cost)'),
    'c_ae': _P(10000.0, 'assumption', 'expected USD cost of treatment complications per patient treated only because of screening (cataract, tear, atrophy surveillance); incidences from label trial and registries (PMID 42486371, PMID 38254722); no cost source found'),
    's_med_pv': _P(66800.0, 'proxy_published', 'PV (3%, to birth) of annual direct medical cost difference between the untreated trajectory (8,818 -> 11,573 -> 12,655 -> 13,737 per year by state) and the treated trajectory (8,818, 0.75 durability) from age 1.5 to 80, per patient treated who would otherwise not be treated; adult neovascular AMD cost data via Johnson (PMID 31318398; primary PMID 26428606); all-IRD average US health-system cost is only about 5,100-5,200 per person-year (PMID 34234408)'),
    'indirect_saving_pv': _P(919600.0, 'proxy_published', 'REPORTED APART, NOT IN COST: PV of annual indirect costs (education, productivity, caregiver, government programs) difference, untreated vs treated trajectory, per rescued patient: child 10,005 / 56,883 / 74,877 and adult 24,191 / 60,226 / 95,184 per year by state, 0.75 durability (Jensen 2018 via Johnson Table 1, PMID 31318398)'),
}


# ── Li-Fraumeni syndrome (TP53): Toronto-type surveillance from a newborn result, childhood and adult blocks ──
def _pv_years(start, n, r=R):
    """Present value at birth of 1 per year for n years starting at age `start` (start-of-year)."""
    return sum((1 + r) ** -(start + t) for t in range(int(round(n))))


def tp53(p, adult_block=True):
    v = lambda k: p[k]["value"]
    unrec = 1 - v("usual_care_known")
    deaths_child = v("uptake_child") * unrec * v("p_child_cancer") * v("adv_share_child") * v("surv_gain_localized") * v("stage_shift")
    qaly_child = deaths_child * _pv_years(v("age_child_cancer_death"), v("years_lost_child_cancer_death")) \
        * v("utility_survivor") * v("future_cancer_life_factor")
    p_adult = v("p_adult_cancer") * v("adult_solid_share")
    deaths_adult = v("uptake_adult") * unrec * p_adult * v("case_fatality_adult_usual") * v("rrr_adult") * v("adult_effect_retained")
    qaly_adult = deaths_adult * _pv_years(v("age_adult_cancer_death"), v("years_lost_adult_cancer_death")) * v("utility_survivor") if adult_block else 0.0
    pv_child, pv_a1, pv_a2 = _pv_years(0, 18), _pv_years(18, 13), _pv_years(31, v("horizon_age") - 31)
    harm = unrec * (v("result_anxiety_qaly") + v("uptake_child") * v("surveillance_disutility_year") * pv_child
                    + ((v("uptake_adult") * v("surveillance_disutility_year") * (pv_a1 + pv_a2)) if adult_block else 0))
    fp = v("fp_rate_year") * v("fp_workup_cost")
    c_conf = v("confirm_test_cost") + v("parent_test_cost") + v("counselling_cost")
    c_surv_child = unrec * v("uptake_child") * (v("surv_cost_0_17") + fp) * pv_child
    c_surv_adult = (unrec * v("uptake_adult") * ((v("surv_cost_18_30") + fp) * pv_a1 + (v("surv_cost_31_plus") + fp) * pv_a2)) if adult_block else 0.0
    if adult_block:
        # USUAL CARE ALSO SURVEILS AFTER A FIRST CANCER: an unrecognized carrier who develops a cancer is tested then and starts the same
        # surveillance for the years that remain, so those years are NOT incremental. Netted from both the surveillance cost and the
        # surveillance harm, which the first version counted in the screening arm only.
        # only a SOLID cancer in someone who SURVIVES it prompts testing and the surveillance that follows (hematological and background cancers
        # do not trigger Li-Fraumeni testing, and the dead are not under surveillance)
        p_ever = min(1.0, v("p_child_cancer") + v("p_adult_cancer") * v("adult_solid_share") * (1 - v("case_fatality_adult_usual")))
        after = _pv_years(v("age_adult_cancer_dx"), v("horizon_age") - v("age_adult_cancer_dx"))
        harm -= unrec * p_ever * v("uptake_adult") * v("surveillance_disutility_year") * after
        c_surv_adult -= unrec * p_ever * v("uptake_adult") * (v("surv_cost_31_plus") + fp) * after
    dc, da = (1 + R) ** -v("age_child_cancer_dx"), (1 + R) ** -v("age_adult_cancer_dx")
    save_child = unrec * v("uptake_child") * v("p_child_cancer") * v("adv_share_child") * v("stage_shift") * (v("tx_late_child") - v("tx_early_child")) * dc
    over_child = unrec * v("uptake_child") * v("p_child_cancer") * v("overdx_ratio") * v("tx_early_child") * dc
    save_adult = (unrec * v("uptake_adult") * p_adult * (1 - v("early_share_adult_usual")) * v("stage_shift")
                  * (v("tx_late_adult") - v("tx_early_adult")) * da) if adult_block else 0.0
    over_adult = (unrec * v("uptake_adult") * p_adult * v("overdx_ratio") * v("tx_early_adult") * da) if adult_block else 0.0
    cost = c_conf + c_surv_child + c_surv_adult - save_child - save_adult + over_child + over_adult
    return qaly_child + qaly_adult - harm, cost


TP53_BASE = {
    'birth_yield': _P(0.0002235, 'derived', '894 genotype-positive per 4,000,000 simulated US births, 827 per 3.7 million in the 11-gene model (PMID 35043946; PMID 33767345); only used if the shared test cost is allocated to carriers'),
    'usual_care_known': _P(0.22, 'derived', 'share of identified carriers who are still cancer-free when identified in usual care: 93 of 415 French carriers (415 minus 322 affected) (PMID 26014290); UK series 24 of 57 had predictive testing (PMID 40840234); both are clinic series and overstate usual-care recognition'),
    'uptake_child': _P(0.66, 'derived', '59 of 89 carriers underwent surveillance after crossover (PMID 27501770); R337H newborn program participation 347 of 699 = 0.496 (PMID 23733769); SWEP53 pediatric adherence 77-97% (PMID 42417139)'),
    'uptake_adult': _P(0.5, 'assumption', 'lifelong adult adherence lower than childhood: participation 0.496 in the Paraná program (PMID 23733769) and falling adherence over time in a US clinic survey (PMID 39530238)'),
    'adv_share_child': _P(0.62, 'derived', 'penetrance-weighted share diagnosed with advanced disease: ACC 0.631, CPC 0.250, OS 0.667, RMS 0.679 (SEER, CPC expert opinion) over carrier cancer cases, arithmetic on printed inputs of the PreEMPT model (PMID 35043946 Table 1; PMID 33767345)'),
    'surv_gain_localized': _P(0.359, 'derived', 'penetrance-weighted 5-year survival gain of localized over advanced disease: ACC 1.0 vs 0.291, CPC 0.701 vs 0.304, OS 0.840 vs 0.617, RMS 0.885 vs 0.551 (SEER; PMID 35043946 Table 1); PreEMPT output deaths averted 14 of 894 carriers (0.0157) cross-checks the product 0.0775*0.620*0.359=0.0172'),
    'stage_shift': _P(0.53, 'proxy_published', 'fraction of otherwise-advanced cancers found at a localized stage because of surveillance = (0.78-0.53)/(1-0.53) from the Tak model inputs, which were taken from breast, colorectal and similar surveillance studies, NOT LFS (PMID 30719841); PreEMPT assumes 1.0 (PMID 35043946); Toronto cohort: 40 asymptomatic tumors found, 2 interval cancers (PMID 27501770); CNS high-grade lesions mostly symptomatic (PMID 36609372); imaging error (PMID 35391548)'),
    'age_child_cancer_death': _P(5, 'assumption', 'a childhood cancer death occurs about 2 years after the Michigan median diagnosis age of 35 months (PMID 42586985)'),
    'years_lost_child_cancer_death': _P(75, 'assumption', 'remaining life if the death is averted, 80 minus 5 years; cross-check: PreEMPT 361 discounted life-years for 14 deaths averted = 25.8 (PMID 35043946) versus 26.4 computed here'),
    'adult_solid_share': _P(0.57, 'derived', '63 of 110 cancers in genotype-first carriers were solid (47 hematological, 43%, likely partly clonal) (PMID 37777824)'),
    'adult_effect_retained': _P(0.4, 'assumption', 'retention of the raw observational Toronto survival contrast (adult cases, PMID 27501770; PMID 30719841) given lead-time and selection bias, and background cancers (prostate, bladder, melanoma) in genotype-first adults that surveillance does not target (PMID 37777824)'),
    'early_share_adult_usual': _P(0.53, 'proxy_published', 'probability of early-stage cancer without surveillance 0.53 in the Tak model from non-LFS surveillance studies (PMID 30719841)'),
    'p_child_cancer': _P(0.0775, 'derived', 'carrier cases of four index cancers per 894 carriers (ACC 18.7*0.501, CPC 18.0*0.441, OS 433.1*0.040, RMS 145.4*0.238 per 4 million) = 0.0775 by age 20, published as 7.7% (4.2-13.0) in a gnomAD-ClinVar genotype-first population (PMID 35043946; PMID 33767345); Michigan newborn spots give 24 early cancers in 3,554,464 births (PMID 42586985) = about 3% by age 8 at the base carrier frequency; family-ascertained NCI carriers derive 15.5% by 18 (PMID 27496084)'),
    'utility_survivor': _P(0.77, 'published', 'SF-6D 0.769 in adult childhood cancer survivors vs 0.809 population (PMID 27102402); HUI3 brain-tumor survivor deficit -0.188 (PMID 34224073)'),
    'future_cancer_life_factor': _P(0.8, 'assumption', 'a childhood cancer survivor with a TP53 variant keeps a shortened life expectancy from later cancers: Tak model 23 discounted life-years without surveillance (PMID 30719841); second primary in 49% of carriers after median 10 years (PMID 27496084)'),
    'p_adult_cancer': _P(0.45, 'proxy_published', 'cancer-affected adult carriers 44% UK Biobank to 88% Penn Medicine Biobank at median age 61-71 including hematological and background cancers (PMID 37777824); family-ascertained NCI cumulative incidence near 100% by 70 (PMID 27496084); lower-penetrance alleles enriched in biobanks (PMID 42607671)'),
    'case_fatality_adult_usual': _P(0.51, 'derived', '1 minus 0.49 survival without surveillance (Tak input from Villani, PMID 30719841; PMID 27501770); UK series 42% died of cancer (PMID 40840234)'),
    'rrr_adult': _P(0.686, 'derived', '(0.51-0.16)/0.51 from survival 0.84 with vs 0.49 without surveillance (PMID 30719841; PMID 27501770); observational, adults and children mixed'),
    'age_adult_cancer_death': _P(50, 'assumption', 'NCI median first cancer 33.7 y (women) and 45 y (men) (PMID 37777824 citing NCI cohort; PMID 27496084); death later than diagnosis'),
    'years_lost_adult_cancer_death': _P(28, 'assumption', 'discounted-in-model remaining years of life lost at the age of an adult cancer death, shortened for LFS (PMID 40059635 median survival 9.7 y after second cancer with radiotherapy and 29.2 y without; PMID 30719841)'),
    'age_child_cancer_dx': _P(3, 'derived', 'median age at diagnosis 35 months (IQR 19.5-48) in Michigan TP53 carriers (PMID 42586985)'),
    'age_adult_cancer_dx': _P(40, 'assumption', 'midpoint of NCI median first-cancer ages 33.7 and 45 y (PMID 37777824; PMID 27496084)'),
    'horizon_age': _P(80, 'assumption', 'lifetime horizon in years of surveillance (US life-table not retrieved); Tak lifetime model (PMID 30719841)'),
    'surv_cost_0_17': _P(2279, 'published', 'annual Toronto-protocol surveillance cost 0-17 y, 2015 USD, CMS rates (PMID 30719841)'),
    'surv_cost_18_30': _P(3465, 'published', 'annual surveillance cost 18-30 y, 2015 USD (PMID 30719841)'),
    'surv_cost_31_plus': _P(2316, 'published', 'annual surveillance cost 31+ y, 2015 USD (PMID 30719841)'),
    'fp_rate_year': _P(0.12, 'published', 'false-positive rate 12% per person-year in children on quarterly clinical examination, ultrasound and urine steroids; 35% had at least one (PMID 42417139); 29.6% false-positive rate at adult baseline WB-MRI screening (PMID 28772286)'),
    'fp_workup_cost': _P(1500, 'assumption', 'USD, price year assumed 2026 (none in sources); cost per false-positive work-up (extra imaging or specialist referral); 19-20% of pediatric whole-body MRI screens triggered further imaging or procedures (PMID 37428016); no unit cost found'),
    'confirm_test_cost': _P(329.51, 'published', 'Medicare CLFS CY2026 CPT 81352 TP53 targeted sequence analysis $329.51 (CMS database record; confirmation of the screen result); related TP53 sequencing literature PMID 29070607'),
    'parent_test_cost': _P(308.0, 'published', 'Medicare CLFS CY2026 CPT 81353 TP53 known familial variant $308.00 (CMS database record) for one parent; de novo frequency 7-20% (PMID 20301488; PMID 29070607)'),
    'counselling_cost': _P(400, 'assumption', 'USD, price year assumed 2026 (none in sources); genetic counseling and result-disclosure visit; no US price retrieved; parental anxiety falls by 4 months after counseling (PMID 35740610)'),
    'tx_early_child': _P(71872, 'proxy_published', 'initial-year treatment cost, early stage, age 0-17, 2015 USD, derived from adult SEER-Medicare phase costs (PMID 30719841; PMID 21228314)'),
    'tx_late_child': _P(149680, 'proxy_published', 'late-stage (last-year-of-life phase) treatment cost age 0-17, 2015 USD (PMID 30719841; PMID 21228314); Medicaid children with cancer $3,706 per member-month in 2014 (PMID 28417587)'),
    'tx_early_adult': _P(46209, 'proxy_published', 'early-stage treatment cost age 18+, 2015 USD (PMID 30719841; PMID 21228314)'),
    'tx_late_adult': _P(120369, 'proxy_published', 'late-stage treatment cost age 18+, 2015 USD (PMID 30719841; PMID 21228314)'),
    'overdx_ratio': _P(0.15, 'assumption', 'extra tumors found and treated because of surveillance per surveillance-sensitive cancer; Tak scenario used 31% excess incidence from breast screening (PMID 30719841); 40 asymptomatic tumors in 19 of 59 under surveillance incl. low-grade lesions and 2 non-neoplastic biopsies (PMID 27501770)'),
    'result_anxiety_qaly': _P(0.02, 'assumption', 'one-time QALY loss from a positive result for child and family; maternal HADS anxiety 8.5-9.2 vs 6.8-6.9 and falling by 4 months (PMID 35740610); LFS adults SF-12 mental component 42.3 (PMID 38348940)'),
    'surveillance_disutility_year': _P(0.005, 'assumption', 'annual QALY decrement from burden of surveillance (sedation, scans, scheduling, financial stress); 85% report barriers (PMID 39530238); parents judge burdens outweighed by benefits (PMID 42303221)'),
    'test_cost_per_newborn': _P(5, 'proxy_published', '$5 per newborn for the TP53 gene assumed within a screening program (PMID 35043946); $55 for an 11-gene panel in 2018 dollars (PMID 33767345); GBP 1,208 whole-genome micro-costing (PMID 42153368)'),
    'panel_cost_share_to_tp53': _P(0.0, 'assumption', 'share of the newborn screening test cost charged to TP53 results; 0 because the sequencing is shared across conditions (registry rule: avoid double counting shared panel cost); PMID 33767345'),
}


# ── Gorlin syndrome (PTCH1 and SUFU modeled apart; the registry row is their birth-yield-weighted mean) ──
def _ann(n, start=0.0):
    """PV at birth of 1 per year for n years beginning at age `start` (end-of-year), 3 percent."""
    return (1 - (1 + R) ** -n) / R * (1 + R) ** -start


def _gv(p, k): return p[k]["value"]

def _gl_pmb_sufu(p,mode="population"):
    if mode=="family": return _gv(p,"p_mb_sufu_family")
    return min(_gv(p,"p_mb_sufu_family"),_gv(p,"mb_incidence_sufu_per_birth")/_gv(p,"yield_sufu"))
def _gl_pmb_ptch1(p,mode="population"):
    if mode=="family": return _gv(p,"p_mb_ptch1_family")
    return min(_gv(p,"p_mb_ptch1_family"),_gv(p,"mb_incidence_ptch1_per_birth")/_gv(p,"yield_ptch1"))
def _gl_pbcc_ptch1(p,mode="population"):
    if mode=="family": return _gv(p,"p_bcc_ptch1_clinical")
    return min(_gv(p,"p_bcc_ptch1_clinical"),_gv(p,"clin_incidence_ptch1")/_gv(p,"yield_ptch1"))

def _gl_unknown_only(p, qaly, cost):
    """Only a child NOT already known through an affected parent gains from the result: a known child is under surveillance in both
    arms, so neither the benefit nor the surveillance cost is incremental. The confirmation and counseling visit is incurred for
    every reported result."""
    unknown = 1 - _gv(p, "share_known_family")
    return qaly * unknown, cost * unknown + _gv(p, "counselling_cost")


def _gorlin_sufu(p,mode="population"):
    pmb=_gl_pmb_sufu(p,mode)
    d_os=_gv(p,"p_mplus_sufu")*_gv(p,"shift_to_localised")*_gv(p,"os_gap_localised_vs_metastatic")
    surv=pmb*d_os*_gv(p,"qaly_loss_mb_death")
    ann=_ann(_gv(p,"horizon")-5,5)
    morb=pmb*_gv(p,"mb_survival_5y_sufu")*_gv(p,"mb_survivor_disutility")*_gv(p,"morbidity_reduction_earlier_detection")*ann
    rt=pmb*_gv(p,"p_rt_avoidable_per_mb")*_gv(p,"qaly_loss_rt_exposure")
    bccann=_ann(_gv(p,"horizon")-_gv(p,"bcc_start_age"),_gv(p,"bcc_start_age"))
    bcc=_gv(p,"p_bcc_sufu")*_gv(p,"bcc_disutility_per_year")*bccann*_gv(p,"bcc_early_effect_sufu")
    sed=-_gv(p,"mri_count")*_gv(p,"p_sedation")*_gv(p,"sedation_harm_qaly")
    qaly=surv+morb+rt+bcc+sed
    mri=_gv(p,"mri_count")*(_gv(p,"mri_cost_unsedated")+_gv(p,"p_sedation")*(_gv(p,"mri_cost_sedated")-_gv(p,"mri_cost_unsedated")))*(1+R)**-2.5
    save=pmb*_gv(p,"p_mplus_sufu")*_gv(p,"shift_to_localised")*_gv(p,"cost_late_minus_early")*(1+R)**-1.5
    derm_years=max(_gv(p,"usual_derm_start_age")-_gv(p,"derm_start_age_sufu"),0)
    derm=_gv(p,"derm_visit_cost")*_ann(derm_years,_gv(p,"derm_start_age_sufu"))
    nyrs=_gv(p,"horizon")-_gv(p,"bcc_start_age")
    bcccost=-_gv(p,"p_bcc_sufu")*_gv(p,"bcc_count_sufu")*_gv(p,"cost_per_bcc")*(bccann/nyrs)*_gv(p,"bcc_early_effect_sufu")
    cost=mri-save+derm+bcccost
    return _gl_unknown_only(p, qaly, cost)

def _gorlin_ptch1(p,mode="population"):
    pmb=_gl_pmb_ptch1(p,mode)
    pbcc=_gl_pbcc_ptch1(p,mode)
    rt=pmb*_gv(p,"p_rt_avoidable_per_mb")*_gv(p,"qaly_loss_rt_exposure")
    bccann=_ann(_gv(p,"horizon")-_gv(p,"bcc_start_age"),_gv(p,"bcc_start_age"))
    bcc=pbcc*_gv(p,"bcc_disutility_per_year")*bccann*_gv(p,"bcc_early_effect")
    qaly=rt+bcc+_gv(p,"jaw_qaly_gain")
    derm_years=max(_gv(p,"usual_derm_start_age")-_gv(p,"derm_start_age_ptch1"),0)
    derm=_gv(p,"derm_visit_cost")*_ann(derm_years,_gv(p,"derm_start_age_ptch1"))
    dent_years=max(_gv(p,"usual_jaw_age")-8,0)
    dent=_gv(p,"dental_cost_per_year")*_ann(dent_years,8)
    nyrs=_gv(p,"horizon")-_gv(p,"bcc_start_age")
    bcccost=-pbcc*_gv(p,"bcc_count_ptch1")*_gv(p,"cost_per_bcc")*(bccann/nyrs)*_gv(p,"bcc_early_effect")
    cost=derm+dent+bcccost
    return _gl_unknown_only(p, qaly, cost)


def gorlin(p, mode="population"):
    """Per P/LP carrier, weighted by the two genes' birth yields (SUFU's medulloblastoma risk and PTCH1's skin burden
    are different diseases; each gene's own value is in gorlin_by_gene)."""
    yp, ys = _gv(p, "yield_ptch1"), _gv(p, "yield_sufu")
    qp, cp = _gorlin_ptch1(p, mode)
    qs, cs = _gorlin_sufu(p, mode)
    w = yp / (yp + ys)
    return w * qp + (1 - w) * qs, w * cp + (1 - w) * cs


def gorlin_by_gene(p, mode="population"):
    """{gene: (qaly, cost)} for the two genes, for reporting."""
    return {"PTCH1": _gorlin_ptch1(p, mode), "SUFU": _gorlin_sufu(p, mode)}


GORLIN_BASE = {
    'yield_ptch1': _P(5.4466e-05, 'derived', 'gnomAD v4 ClinVar P/LP carriers per person 1 in 18,360 (database record, my arithmetic); clinical birth incidence 1 in 14,963 PMID 20082463; SIOPE gnomAD figure 1 in 3,356 PMID 33860896; Michigan cases PMID 42586985'),
    'yield_sufu': _P(2.4158e-05, 'published', '1 in 41,395 from gnomAD, PMID 33860896; my gnomAD v4 ClinVar P/LP >=2-star 1 in 24,134; Michigan-derived about 1 in 79,000, PMID 42586985'),
    'p_mb_sufu_family': _P(0.133, 'published', "FAMILY-BASED cap: cumulative incidence of medulloblastoma in SUFU relatives 13.3% (95% CI 6-20.1), PMID 35768194; GeneReviews 33% PMID 20301330. Used as a cap and in the 'family' scenario, which must be paired with a carrier frequency of about 1 in 80,000"),
    'mb_incidence_sufu_per_birth': _P(1.6628e-06, 'derived', 'SUFU-related childhood medulloblastoma 1 in 601,400 (Manchester MB registry 9.6 per 100,000 x 1.73% SUFU), PMID 33860896; Michigan 6 cases in 3,554,464 births = 1.69e-6 (lower bound), PMID 42586985. Base-case SUFU MB penetrance = this / yield_sufu = 6.9% (SIOPE 7-9.2%), the consistent pairing'),
    'p_mb_ptch1_family': _P(0.017, 'published', 'FAMILY-BASED cap: 2/115 PTCH1 carriers developed medulloblastoma, PMID 25403219'),
    'mb_incidence_ptch1_per_birth': _P(1.1e-06, 'derived', 'PTCH1-related childhood medulloblastoma about 1 in 905,000 (9.6 per 100,000 x 1.15% PTCH1 in Manchester MB registry; equals SIOPE 0.37% x 1/3,356), PMID 33860896; Michigan 4 PTCH1 cases per 3,554,464 births = 1.1e-6, PMID 42586985'),
    'clin_incidence_ptch1': _P(4.64e-05, 'derived', 'clinical Gorlin birth incidence 1 in 14,963 (PMID 20082463) x PTCH1 share 134/193 = 0.694 (PMID 33860896) = 1 in 21,560; used to cap BCC penetrance so that yield x penetrance does not exceed clinically observed PTCH1 Gorlin incidence'),
    'p_bcc_ptch1_clinical': _P(0.8, 'published', 'BCC cumulative incidence by age 50 about 80% in males 76.5% females (Manchester via SIOPE), PMID 33860896; 80% of whites in NIH series, PMID 9096761'),
    'p_bcc_sufu': _P(0.285, 'published', 'BCC cumulative incidence by age 50 28.5% (95% CI 13.4-40.9) in SUFU relatives, PMID 35768194'),
    'p_mplus_sufu': _P(0.0909, 'derived', '2 of 22 SUFU medulloblastomas metastatic at diagnosis, PMID 29186568 (PMC full text)'),
    'os_gap_localised_vs_metastatic': _P(0.25, 'derived', '5-year OS 77% localized vs 52% disseminated in children <10 y with medulloblastoma on Head Start III, PMID 32304218 (all histologies, not SUFU-specific)'),
    'shift_to_localised': _P(0.5, 'assumption', 'share of would-be metastatic-at-diagnosis SUFU medulloblastomas found while localized by 3-4-monthly MRI; no comparative evidence; only 1 of 86 MBs was found by surveillance in PMID 35768194'),
    'p_rt_avoidable_per_mb': _P(0.045, 'derived', '1 of 22 SUFU medulloblastoma patients got first-line craniospinal radiotherapy, PMID 29186568; HIT-MED 0/16 first-line, 2/16 later RT stopped once Gorlin was diagnosed, PMID 34888241'),
    'qaly_loss_rt_exposure': _P(2.0, 'assumption', 'discounted lifetime QALY loss attributable to craniospinal RT in a toddler with Gorlin syndrome (radiation-field BCC 16/18 survivors in case reports, PMID 1931625; neurocognitive late effects, HUI3 deficit 0.188 in brain tumor survivors, PMID 34224073)'),
    'qaly_loss_mb_death': _P(28.0, 'assumption', 'about 78 years of remaining life at 3% (annuity 30.2) times mean utility about 0.93; life expectancy assumed'),
    'mb_survivor_disutility': _P(0.188, 'published', 'HUI3 deficit 0.188 (95% CI 0.140-0.237) in brain tumor survivors vs general population, proxy-reported, PMID 34224073'),
    'morbidity_reduction_earlier_detection': _P(0.05, 'assumption', 'share of MB-survivor disutility avoided by detecting smaller tumors (resection complete in 14/20 printed cases, partial 5, biopsy 1, PMID 29186568; 29/30 without residual tumor stayed in remission, PMID 21636711)'),
    'mb_survival_5y_sufu': _P(0.76, 'published', '5-year OS 76% (95% CI 64-85) after SUFU-associated MB, PMID 35768194'),
    'bcc_disutility_per_year': _P(0.03, 'assumption', 'average utility decrement while BCC burden is active; advanced BCC states 0.67-0.94 on TTO (PMID 23621505) are for advanced disease; Gorlin QoL surveys give no utilities (PMID 28328109, PMID 21342158)'),
    'bcc_early_effect': _P(0.15, 'assumption', 'fraction of lifetime BCC disutility and treatment cost avoided by early skin surveillance from age 10 plus sun protection; no effect size found (not a trial outcome); vismodegib effect PMID 27838224 is treatment of adults, not screening'),
    'bcc_count_ptch1': _P(17.5, 'published', 'median number of BCC 17.5 (IQR 3-70) in 19 Victorian Gorlin patients, PMID 28328109; median 8 in NIH, PMID 9096761; mean 207 in Zurich, PMID 27054559'),
    'bcc_count_sufu': _P(5.0, 'assumption', 'SUFU BCC burden far lower than PTCH1 (BCC 28.5% by age 50, PMID 35768194); count per affected carrier not published'),
    'bcc_start_age': _P(20.0, 'derived', 'first BCC mean age 23 (PMID 9096761) and 24 (PMID 27054559); median 33 (PMID 33860896); BCC years counted from age 20 to 80'),
    'cost_per_bcc': _P(1222.0, 'published', 'mean fee per excised NMSC lesion $1,222 (ED&C $463, Mohs $2,085), 2007 Medicare fee schedule applied to 1999/2000 lesions, PMID 22145798'),
    'derm_start_age_ptch1': _P(10.0, 'published', 'dermatological examination from age 10 for PTCH1 carriers, SIOPE, PMID 33860896'),
    'derm_start_age_sufu': _P(20.0, 'published', 'dermatological examination from age 20 for SUFU carriers, SIOPE, PMID 33860896'),
    'usual_derm_start_age': _P(25.0, 'derived', 'usual care starts skin review after first BCC at mean age 23-24, PMID 9096761, PMID 27054559'),
    'derm_visit_cost': _P(150.0, 'assumption', 'annual dermatology review per year; no price found'),
    'mri_count': _P(14.0, 'derived', '3-4-monthly MRI for 3 years (about 10) then 6-monthly to age 5 (4), PMID 33860896; PMID 35768194 Table 3'),
    'mri_cost_sedated': _P(842.0, 'published', "mean base-case cost of sedated outpatient noncontrast brain MRI $842 (range 775-924), three US children's hospitals, PMID 36541593; direct health-system cost, price year not in abstract"),
    'mri_cost_unsedated': _P(262.0, 'published', 'nonsedated brain MRI $262 (range 240-285), PMID 36541593'),
    'p_sedation': _P(0.6, 'assumption', 'share of surveillance MRIs under sedation/anesthesia at ages 0-5 (about 21-28% across ages 0-18 in a pediatric ACO, PMID 28325486)'),
    'sedation_harm_qaly': _P(0.0001, 'assumption', 'expected QALY loss per sedated MRI from anesthetic adverse events'),
    'cost_late_minus_early': _P(77808.0, 'proxy_published', 'pediatric cancer care cost $149,680 (late/death phase) minus $71,872 (initial phase) in a Li-Fraumeni model, 2015 USD, from Mariotto 2011 (PMID 21228314), PMID 30719841; not medulloblastoma-specific'),
    'counselling_cost': _P(500.0, 'assumption', 'confirmatory test and counseling visit; no US price found'),
    'jaw_qaly_gain': _P(0.01, 'assumption', 'earlier detection of odontogenic keratocysts (orthopantogram from age 8, PTCH1 only, PMID 33860896); no outcome evidence'),
    'dental_cost_per_year': _P(150.0, 'assumption', 'annual dental/orthopantogram review per year from age 8 to usual detection at about 16 (first jaw cyst mean age 15.6, PMID 27054559)'),
    'usual_jaw_age': _P(16.0, 'derived', 'first jaw cyst mean age 15.6, PMID 27054559; first tumor by age 20 in 80%, PMID 9096761'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon in years'),
    'uptake': _P(0.72, 'proxy_published', '4000 of 5555 approached families consented to genomic newborn screening (GUARDIAN), PMID 39446378'),
    'sens_short_variant': _P(0.9, 'derived', 'about 1 in 10 PTCH1/SUFU P/LP variants are large deletions or duplications, PMID 16909134, PMID 22508808, PMID 25403219'),
}


# ── Marfan syndrome (FBN1): genotype-first carriers, aortic events averted by diagnosis before dissection ──
def marfan(p, r=R):
    v = lambda k: p[k]["value"]
    remaining = max(v("life_expectancy") - v("event_age"), 0)
    q_death = v("utility_baseline") * annuity(remaining) * _disc(v("event_age"))          # discounted-to-birth QALYs lost by an aortic death at event_age
    q_surv_loss = v("post_dissection_decrement") * annuity(remaining) * _disc(v("event_age"))  # decrement for surviving dissection vs elective root surgery
    n_avoid = v("manifest_fraction") * v("dissection_prediagnosis") * (1 - v("residual_dissection")) * v("adherence") * v("ppv")   # dissections avoided per reported carrier
    dq_per = v("case_fatality") * q_death + (1 - v("case_fatality")) * q_surv_loss - v("elective_mortality") * q_death            # net QALY per dissection converted to elective surgery
    qaly = n_avoid * dq_per - v("screening_qaly_harm")
    per_year = v("visits_per_year") * (v("echo_cost") + v("clinic_visit_cost"))
    surv = v("adherence") * per_year * ((1 - v("manifest_fraction")) * annuity(v("life_expectancy")) + v("manifest_fraction") * annuity(v("usual_dx_age")))
    drug = v("manifest_fraction") * v("adherence") * v("drug_cost_year") * annuity(v("usual_dx_age"))
    offset = n_avoid * (v("cost_emergency") - v("cost_elective")) * _disc(v("event_age"))
    # a child already known through an affected parent is under surveillance in BOTH arms, so only the unknown share of the SURVEILLANCE cost is
    # incremental. The benefit is NOT scaled: the pre-diagnosis dissection rate (44/412) is an average over diagnosed patients that already includes
    # family-screened ones, so scaling it again would discount the benefit twice. The confirmation visit is incurred for every reported result.
    unknown = 1 - v("share_known_family")
    cost = v("counselling_cost") + (surv + drug) * unknown - offset
    return qaly, cost


MARFAN_BASE = {
    'manifest_fraction': _P(0.34, 'derived', '14 of 41 biobank carriers of FBN1 P/LP variants had a Marfan diagnosis (9 of 41, 22%) or strongly suggestive features (5 of 41, 12%); all 5 carriers with aortic aneurysm/surgery among 15 echoes were diagnosed, none of 10 undiagnosed echoed carriers had aortic involvement (PMID 32989268, full text); 58% of All of Us carriers had no Marfan diagnosis, i.e. 42% diagnosed (PMID 41277540). Also used as the share under surveillance in usual care. Genotype-first, adult, EHR-based; includes misclassified variants.'),
    'dissection_prediagnosis': _P(0.1068, 'derived', '44 of 412 Ghent-diagnosed Danish patients dissected before diagnosis: 70 dissections, 53 diagnosed after first event of which 44 dissections (PMID 27550511); mean follow-up about 16 years (6,669 patient-years, PMID 30149886). Per diagnosed patient, not per carrier; counts only people who were eventually diagnosed.'),
    'residual_dissection': _P(0.25, 'assumption', 'residual fraction of that dissection risk after diagnosis and standardized care; interpolated between 0.06 (Jondeau 2 dissections in about 4,831 patient-years = 0.041%/yr, PMID 22133496) and 0.37 (26 of 70 Danish dissections occurred after diagnosis, PMID 27550511). No comparative study measures this. Danish post-diagnosis dissections already include real-world non-adherence, so multiplying by the adherence parameter partly double-counts non-adherence on the benefit side (conservative).'),
    'adherence': _P(0.68, 'derived', '32% of Norwegian Marfan adults were not followed up as recommended, so 0.68 adherent (PMID 30393980); no pediatric or screen-detected figure.'),
    'ppv': _P(0.99, 'assumption', "ANALYTIC positive predictive value only (a reported variant is truly present in the child: sequencing/calling error excluded); label misclassification (benign variants curated as P/LP) is NOT applied here because it is already inside manifest_fraction (the 66% of biobank carriers with no diagnosis include misclassified variants; PMID 32989268). Panel specificity 99.7% in UK Biobank simulation (PMID 36007526). One-way range 0.6-1.0 stands in for a wholesale misclassification scenario; Groth 2016 found 23 common 'Marfan' variants unsupported (PMID 25812041)."),
    'case_fatality': _P(0.3, 'assumption', '30-day mortality 19.5% among Marfan patients who reached surgery for acute type A dissection (PMID 34446289) plus unknown deaths before surgery; Danish aorta-disease mortality HR 194.6 (PMID 30149886). No population case-fatality for Marfan dissection was found.'),
    'elective_mortality': _P(0.04, 'published', 'operative death 4% (10/223) after elective root replacement in Marfan syndrome, 2-8% by technique (PMID 37554715); US NIS perioperative mortality 4% teaching vs 6% non-teaching hospitals for Marfan/EDS aneurysm repair (PMID 30287287).'),
    'event_age': _P(43.0, 'derived', 'mean age 42.9 years of Marfan patients with operated acute type A dissection (PMID 34446289); median event-free age 49.6 years (PMID 27550511); mean age of Marfan aortic procedures 45.8 years in US NIS (PMID 32423364).'),
    'life_expectancy': _P(78.4, 'published', 'US life expectancy at birth 78.4 years in 2023 (PMID 41661677); used both as the surveillance horizon and (conservatively) as age at death in a general US male/female average; Marfan life expectancy is reduced (SMR 5.24, PMID 30393980) but is a mixture of treated and untreated.'),
    'utility_baseline': _P(0.87, 'proxy_published', 'EQ-5D-5L crosswalk index 86.97 (read as 0.870) in 102 German adults with Marfan syndrome (PMID 33968637, Table 4); German value set; assumed applied for life.'),
    'post_dissection_decrement': _P(0.05, 'assumption', 'annual utility decrement for survivors of dissection vs elective root replacement; EQ-VAS 73/100 and 22% moderate-or-greater problems in 45 survivors (PMID 39997512); SF-12 below norms, PTSD risk 27-31.5% (PMID 29474555). No preference-based utility found.'),
    'screening_qaly_harm': _P(0.005, 'assumption', 'one-off QALY harm from carrier label, parental anxiety and activity restriction; childhood PedsQL is lower than norms but unrelated to aortic severity (PMID 30270167); no study measures the harm of a presymptomatic result.'),
    'visits_per_year': _P(1.0, 'published', 'annual transthoracic echocardiography in Marfan syndrome after the first year if the aorta is stable (2022 ACC/AHA Aortic Disease Guideline, PMID 36322642); one-way range allows every 3 years for carriers with a normal root.'),
    'echo_cost': _P(173.1, 'assumption', '2024 Medicare allowed amount for CPT 93306 complete TTE, non-facility setting (CMS data.cms.gov dataset 6fea9d79-0129-4e4c-b1b8-23cd86a4f435, queried 2026-10-07); no PMID; price year 2024 USD; Medicare not commercial price; professional-only 66.89, submitted charge 690.55.'),
    'clinic_visit_cost': _P(150.0, 'assumption', 'cardiology/genetics visit paired with each annual echocardiogram; assumed in roughly 2024 USD; no unit cost retrieved, no PMID.'),
    'usual_dx_age': _P(19.0, 'published', 'median age at diagnosis 19.0 years (range 0-74), Danish Ghent-II registry 1977-2014 (PMID 26631233).'),
    'drug_cost_year': _P(100.0, 'assumption', 'NADAC acquisition cost of generic atenolol/losartan 9.6-15.5 USD per year (data.medicaid.gov NADAC 2026 dataset, no PMID) plus assumed dispensing fees; drug effect on hard outcomes not valued (surrogate only, PMID 36049495).'),
    'counselling_cost': _P(1500.0, 'assumption', 'assumed in roughly 2024 USD: confirmatory targeted FBN1 testing, genetic counseling, parental testing and a first cardiology visit after a positive result; no US unit price found; UK whole-program cost per newborn GBP 1,208 (PMID 42153368) is shared across conditions and not used.'),
    'cost_emergency': _P(85000.0, 'proxy_published', 'index hospital cost of surgical repair of acute type A dissection USD 80,082-90,637 (US NRD 2013-2014, price year not stated, PMID 34331934); Medicare DRG 219 average payment USD 82,051 in 2024 (CMS record, no PMID); excludes 29.6% 90-day readmission.'),
    'cost_elective': _P(55000.0, 'proxy_published', 'median hospitalization cost of Marfan vascular procedures USD 57,084 (US NIS 2010-2014, price year not stated, PMID 32423364); Medicare DRG 220 average payment USD 54,391 and DRG 221 USD 44,816 in 2024 (CMS record, no PMID); surgeon fees not included.'),
    'assay_sensitivity': _P(0.86, 'proxy_published', 'short-variant NGS detected 75 of 87 FBN1 mutations in Ghent-criteria patients; 92% with MLPA and Sanger (PMID 21542060); WES detected 9 of 10 (PMID 24501682); 4 of 78 FBN1 findings were multi-exon deletions (PMID 33059708). Informational: scales program yield, not per-result value.'),
    'uptake': _P(0.72, 'proxy_published', '72.0% (4000 of 5555) consented to genomic newborn screening in the GUARDIAN study (PMID 39446378); BabySeq research enrollment 6.7% (PMID 30209271). Informational: not inside the per-result function.'),
    'programme_cost_per_newborn_gbp': _P(1208.0, 'proxy_published', 'Generation Study micro-costing GBP 1,208 per newborn (2025 GBP, England), GBP 963 without research recruitment (PMID 42153368). Informational and NOT used: a shared whole-panel cost, not an FBN1 marginal cost; not US dollars.'),
}


# ── AADC deficiency (DDC): gene therapy timing and access, newborn result vs symptom-led diagnosis ──
import math


def _aadc_pv(u, t0, t1, h, s0, r):
    """Discounted-to-birth integral of u * S(t) from t0 to t1 where S(t0)=s0 and hazard h applies."""
    if t1 <= t0:
        return 0.0
    k = r + h
    return u * s0 * math.exp(-r * t0) * (1.0 - math.exp(-k * (t1 - t0))) / k


def _aadc_path(p, a, treated):
    """Expected discounted QALY, supportive-care cost, and drug-related cost for one child from birth.
    treated=False: best supportive care for life. treated=True: gene therapy at age a (if alive)."""
    g = lambda n: p[n]["value"]
    r, H = g("disc"), g("horizon")
    hu, ht = g("h_u"), g("h_t")
    w = g("w_uk")
    u_bsc = (1 - w) * g("u_bsc") + w * g("u_bsc_uk")
    u_treat = (1 - w) * g("u_treat") + w * g("u_treat_uk")
    u_cap = (1 - w) * g("u_cap") + w * g("u_cap_uk")
    ub = u_bsc - g("w_care") * g("d_care_bsc")
    cb = g("c_bsc_year")
    if not treated:
        q = _aadc_pv(ub, 0.0, H, hu, 1.0, r)
        c = _aadc_pv(cb, 0.0, H, hu, 1.0, r)
        return q, c
    lag = g("lag")
    # age-dependent treated utility: gain over BSC at the trial reference age, scaled by k_age per year, capped
    gain = (u_treat - u_bsc) * (1.0 + g("k_age") * (g("a_ref") - a))
    gain = max(0.0, gain)
    ut = min(u_cap, u_bsc + gain) - g("w_care") * g("d_care_treat")
    s_a = math.exp(-hu * a)
    q = _aadc_pv(ub, 0.0, a, hu, 1.0, r) + _aadc_pv(ub, a, a + lag, ht, s_a, r)
    s_l = s_a * math.exp(-ht * lag)
    q += _aadc_pv(ut, a + lag, H, ht, s_l, r)
    q -= g("ae_qaly_loss") * s_a * math.exp(-r * a)
    c = _aadc_pv(cb, 0.0, a, hu, 1.0, r) + _aadc_pv(cb, a, a + lag, ht, s_a, r) + _aadc_pv(cb * g("f_c_treat"), a + lag, H, ht, s_l, r)
    c += (g("price_drug") + g("c_admin") + g("c_ae")) * s_a * math.exp(-r * a)
    return q, c


def aadc(p):
    g = lambda n: p[n]["value"]
    elig = g("p_confirm") * g("p_ind")            # reported carriers with confirmed, treatable (classic severe) AADC deficiency
    qb, cb = _aadc_path(p, 0.0, False)
    qs, cs = _aadc_path(p, g("a_s"), True)
    qu, cu = _aadc_path(p, g("a_u"), True)
    p_s = g("p_accept")                            # treated under screening
    p_u = g("p_dx") * g("p_accept")                # treated under usual care (must be diagnosed first)
    q_screen = p_s * qs + (1 - p_s) * qb
    q_usual = p_u * qu + (1 - p_u) * qb
    c_screen = p_s * cs + (1 - p_s) * cb
    c_usual = p_u * cu + (1 - p_u) * cb
    qaly = elig * (q_screen - q_usual) - g("anxiety_qaly_loss")
    cost = elig * (c_screen - c_usual) + g("c_workup") - elig * g("p_dx") * g("c_odyssey")
    return qaly, cost


AADC_BASE = {
    'disc': _P(0.03, 'published', '3% discount rate to birth (task specification; Zhang US model also 3%, PMID 40991122)'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon in years (US and UK models use lifetime horizons, PMID 40991122, PMID 37803205); model hazards are constant so survival to 80 y is approximate'),
    'p_confirm': _P(0.9, 'assumption', 'share of screen-reported biallelic P/LP DDC results confirmed as true biallelic AADC deficiency by CSF neurotransmitter metabolites, plasma AADC activity and 3-OMD; consensus requires biochemical confirmation because most DDC variants are missense VUS (PMID 42563827); no published false-positive rate for genomic DDC calls'),
    'p_ind': _P(0.8, 'assumption', 'judgment between the two printed anchors 0.70 and 0.94, not arithmetic: share of confirmed biallelic children with the classic severe phenotype eligible under the EU label and trials: 94% severe in Taiwan (72 of 77, PMID 37701332) and 70% profound motor impairment with 17% mild in an international cohort (PMID 32369189); screening-detected mild genotypes exist (3 asymptomatic of 77, PMID 37701332)'),
    'p_accept': _P(0.8125, 'derived', 'share of screened candidates who proceed to infusion: 13 of 16 children screened in trial GT-002 were treated (2 failed anti-AAV2 titer, 1 consent withdrawn), PMID 41724580; trial-selected, so likely optimistic'),
    'p_dx': _P(0.56, 'derived', 'share of clinically severe cases recognized in usual care before death or loss: Taiwan clinical incidence 1:66,491 versus newborn-screen incidence 1:31,997 to 1:42,662 gives 0.48 to 0.64 diagnosed (PMID 37701332); Taiwan has trial-driven awareness so a US share could be lower'),
    'a_s': _P(1.5, 'derived', 'age at gene therapy after a newborn result: EU label 18 months (PMID 41724580), trial GT-002 minimum 16 months, closed skull required (PMID 41724580); FDA indication has no age floor (PMID 40072415) but surgery needs skull maturity'),
    'a_u': _P(3.8, 'derived', 'mean age at gene therapy in the trials under symptom-led diagnosis: 3.8 y mean (median 2.8, IQR 2.0 to 5.8), n=30, PMID 37803205 Table 1; Taiwan trial patients 3.76 y (PMID 37701332); diagnosis median 2.3 y (IQR 0.7 to 4.4) in the natural-history database (PMID 37803205)'),
    'h_u': _P(0.0447, 'proxy_published', 'annual mortality hazard with supportive care only = ln2/15.5 y median survival from the Simons model that used cerebral palsy as the proxy (PMID 37803205); survival 87.2% at 5 y, 61.9% at 12 y, 36.8% at 20 y; Taiwan untreated deaths at mean 3.9 y (PMID 37701332)'),
    'h_t': _P(0.0173, 'proxy_published', 'annual mortality hazard after gene therapy = ln2/40 y median survival in the Simons model (PMID 37803205); the Zhang US model gives median 61 y (PMID 40991122); two deaths in 26 treated patients over mean 5.4 y (PMID 34763085)'),
    'u_bsc': _P(-0.232, 'derived', 'mean utility with supportive care: 97.1% no motor function, 1.45% sitting, 1.45% walking with assistance at the end of development (PMID 40991122, from the natural-history review) times US time-trade-off utilities -0.258, 0.452, 0.796 (PMID 39849575) = -0.232; UK vignette study gives 0.49 for bedridden (PMID 34897562)'),
    'u_treat': _P(0.597, 'derived', 'mean utility after gene therapy at the trial reference age: end-of-development distribution 12.9% head control, 21.4% sitting, 15.8% standing, 49.9% walking with assistance (PMID 40991122) times US utilities -0.155, 0.452, 0.775, 0.796 (PMID 39849575) = 0.597; UK-utility equivalent about 0.68 (PMID 34897562)'),
    'u_bsc_uk': _P(0.496, 'derived', 'UK-valuation equivalent of u_bsc: 97.1% bedridden 0.49, 1.45% sitting 0.63, 1.45% walking with assistance 0.73 (UK TTO, PMID 34897562) weighted by the supportive-care milestone mix (PMID 40991122) = 0.496'),
    'u_treat_uk': _P(0.676, 'derived', 'UK-valuation equivalent of u_treat: 12.9% head control 0.54, 21.4% sitting 0.63, 15.8% standing 0.68, 49.9% walking with assistance 0.73 (UK TTO, PMID 34897562) on the treated milestone mix (PMID 40991122) = 0.676'),
    'u_cap_uk': _P(0.73, 'derived', 'UK-valuation ceiling = walking with assistance 0.73 (PMID 34897562)'),
    'w_uk': _P(0.0, 'assumption', 'weight on the UK valuation set (0 = US time-trade-off set of PMID 39849575, 1 = UK set of PMID 34897562); the two published valuation studies disagree strongly for severe states and are blended rather than pooled by judgment'),
    'u_cap': _P(0.8, 'derived', 'ceiling on treated utility = walking with assistance 0.796, the best state valued (PMID 39849575); no utility valued for near-normal function'),
    'a_ref': _P(4.1, 'published', 'mean age at treatment of the 26 pooled trial patients, 4.1 y (PMID 34763085); the treated utility above refers to this age'),
    'k_age': _P(0.05, 'assumption', 'fractional change in the treatment utility gain per year earlier than the reference age; age at treatment alone predicted 1- and 2-year PDMS-2 (p=0.004, 0.008) in non-randomized data with later trials restricted to under 6 y (PMID 34763085) but no slope is printed; Kojima older patients improved less (PMID 30689738); confounded with severity (pre-treatment HVA also predicted response)'),
    'lag': _P(0.5, 'assumption', 'years after infusion before the treated utility is reached; PDMS-2 rose within 12 months (PMID 34763085) and most milestones at 24 to 48 weeks (PMID 41724580)'),
    'w_care': _P(0.0, 'assumption', 'weight on caregiver disutility; 0 because the perspective is the individual child; scenario 1 uses the proxy caregiver disutilities of PMID 40991122'),
    'd_care_bsc': _P(0.166, 'proxy_published', 'caregiver disutility with supportive care (0.170 no motor function, 0.153 head control, mixture weighted) proxied from Duchenne caregivers and scaled by health state in the US model (PMID 40991122)'),
    'd_care_treat': _P(0.032, 'proxy_published', 'caregiver disutility after treatment (state-weighted 0.153, 0.055, 0.003, 0.000 on the end-of-development distribution; PMID 40991122)'),
    'ae_qaly_loss': _P(0.02, 'assumption', 'expected QALY loss from procedure and treatment adverse events (dyskinesia disutility 0.067 for months, PMID 40991122; CSF leak, serious procedural events in the label population PMID 40072415); no direct estimate'),
    'anxiety_qaly_loss': _P(0.005, 'assumption', 'parental anxiety and surveillance burden from a positive result; no published estimate for AADC (genomic screening acceptability context PMID 39446378)'),
    'price_drug': _P(3950000.0, 'published', 'wholesale acquisition cost $3,950,000 per vial (Red Book 2024 as cited in the US economic evaluation, PMID 40991122); one vial per patient (dose 1.8e11 vg); price year 2024'),
    'c_admin': _P(106030.0, 'proxy_published', 'stereotactic neurosurgical administration modeled as mean hospital charges for selective dorsal rhizotomy age 18 or younger (Optum360), 2024 USD, charges not costs (PMID 40991122)'),
    'c_ae': _P(15000.0, 'assumption', 'expected adverse-event management per treated child; trial events mostly dyskinesia and fever (PMID 34763085, PMID 41724580); no unit cost found'),
    'c_bsc_year': _P(25000.0, 'published', 'mean annual direct healthcare cost with supportive care in 5 US patients, about $25,000 per year (range 6,163 to 49,044; 2020 USD, Medicare rates and chargemaster conversions), PMID 42563967'),
    'f_c_treat': _P(0.57, 'derived', 'annual supportive-care cost after gene therapy relative to supportive care only: discounted disease-management cost per discounted life-year $121,604/24.60 = 4,943 versus $110,873/12.75 = 8,696 (PMID 40991122)'),
    'c_workup': _P(6000.0, 'assumption', 'per reported carrier: CSF neurotransmitter panel with lumbar puncture, plasma AADC activity, 3-OMD dried blood spot, parental testing, counseling; three core tests are required for gene-therapy eligibility (PMID 42563827); no unit costs retrieved'),
    'c_odyssey': _P(15000.0, 'assumption', 'diagnostic odyssey cost avoided for children diagnosed in usual care (genetic panels, CSF, MRI, EEG, specialist visits); no published US figure; Southern European clinicians report care from more than 16 specialist types (PMID 35575170)'),
}


# ── Pyridoxine-dependent epilepsy (ALDH7A1): earlier pyridoxine and lysine reduction in the late-diagnosed minority ──
def _pde_pv(n, r):
    """Present value of 1 per year for n years, mid-year timing, discount rate r."""
    import math
    full = int(math.floor(n))
    s = sum((1.0 + r) ** -(t + 0.5) for t in range(full))
    frac = n - full
    if frac > 0:
        s += frac * (1.0 + r) ** -(full + 0.5 * frac)
    return s


def _pde_ncdf(x):
    import math
    return 0.5 * (1.0 + math.erf(x / math.sqrt(2.0)))


def _pde_dw_mean(mu, sd, p):
    """Expected GBD-type disability weight when IQ ~ Normal(mu, sd); bands: <20 profound, 20-34 severe,
    35-49 moderate, 50-69 mild, 70-84 borderline (ICD-10 / GBD lay bands)."""
    c = lambda x: _pde_ncdf((x - mu) / sd)
    pr = c(20.0)
    sv = c(35.0) - c(20.0)
    md = c(50.0) - c(35.0)
    ml = c(70.0) - c(50.0)
    bd = c(85.0) - c(70.0)
    w = (pr * p["dw_prof"]["value"] + sv * p["dw_sev"]["value"] + md * p["dw_mod"]["value"]
         + ml * p["dw_mild"]["value"] + bd * p["dw_bord"]["value"])
    return w * p["dw_scale"]["value"]


def _pde_p_id(mu, sd):
    return _pde_ncdf((70.0 - mu) / sd)


def pde(p):
    v = lambda k: p[k]["value"]
    r = v("disc")
    vv = 1.0 / (1.0 + r)
    pv_life = _pde_pv(v("horizon"), r)
    pen = v("pen")
    f_fast, f_mid = v("f_fast"), v("f_mid")
    f_slow = max(0.0, 1.0 - f_fast - f_mid)
    # IQ shift by delay group: slow = LRT started after 6 months (or never) under usual care
    mu_u, sd = v("iq0"), v("sd_iq")
    d_slow = v("w_causal") * v("d_early") * v("p_adh_s")
    d_mid = v("w_causal") * v("d_mid")
    dq_slow = (_pde_dw_mean(mu_u, sd, p) - _pde_dw_mean(mu_u + d_slow, sd, p)) * pv_life
    dq_mid = (_pde_dw_mean(mu_u, sd, p) - _pde_dw_mean(mu_u + d_mid, sd, p)) * pv_life
    qaly_iq = pen * (f_slow * dq_slow + f_mid * dq_mid)
    # seizures before pyridoxine starts (usual care) that a screened infant does not have
    qaly_seiz = pen * v("seiz_disutil") * (f_slow * v("delay_slow") * vv ** (v("delay_slow") / 2.0)
                                           + f_mid * v("delay_mid") * vv ** (v("delay_mid") / 2.0))
    qaly_death = pen * (f_slow + f_mid) * v("p_death_pre_dx") * v("u_life") * pv_life
    # extra children on lysine reduction: slow-group manifest infants (early instead of late/never, uptake p_adh_s vs p_lrt_u)
    # plus non-manifest carriers treated after a positive biomarker; fast/mid manifest infants get LRT at the usual-care rate in both arms
    extra_lrt = pen * f_slow * (v("p_adh_s") - v("p_lrt_u")) + (1.0 - pen) * v("p_treat_nonpen") * v("p_adh_s")
    qaly_diet = extra_lrt * v("diet_disutil") * _pde_pv(v("years_lrt"), r)
    qaly = qaly_iq + qaly_seiz + qaly_death - qaly_diet - v("anx_qaly")
    # costs (payer view; USD, mixed price years, see parameter bases)
    c_confirm = v("c_confirm_child") + v("c_confirm_parents") + v("c_biomarker")
    # the usual-care panel and biomarker are saved only for infants NOT already diagnosed clinically before the result arrives
    c_usual_dx = pen * (1 - v("f_fast")) * (v("p_panel_usual") * v("c_panel_usual") + v("c_biomarker"))
    c_pyr = v("c_pyr_year") * pv_life
    extra_pyr = (1.0 - pen) * v("p_treat_nonpen")
    pyr_timing = pen * c_pyr * (f_slow * (vv ** v("a_screen") - vv ** v("a_slow_dx"))
                                + f_mid * (vv ** v("a_screen") - vv ** v("a_mid_dx")))
    c_lrt_year = v("c_formula_year") + v("c_arg_year") + v("c_dietitian_year")
    c_lrt = extra_lrt * c_lrt_year * _pde_pv(v("years_lrt"), r)
    c_hosp = pen * f_slow * v("hosp_ep_slow") * v("c_hosp_ep")
    dpid = pen * (f_slow * (_pde_p_id(mu_u, sd) - _pde_p_id(mu_u + d_slow, sd)) + f_mid * (_pde_p_id(mu_u, sd) - _pde_p_id(mu_u + d_mid, sd)))
    c_id = dpid * v("c_id_direct_pv") * v("share_nonedu")
    cost = c_confirm - c_usual_dx + extra_pyr * c_pyr + pyr_timing + c_lrt - c_hosp - c_id
    return qaly, cost


PDE_BASE = {
    'disc': _P(0.03, 'assumption', 'brief: 3% discounting to birth; also the rate used in the MMWR lifetime-cost analysis (PMID 14749614)'),
    'horizon': _P(80, 'assumption', 'lifetime horizon in years; adults to age 53 y reported stable on pyridoxine in Norway (PMID 36731270) but no PDE life-expectancy study found'),
    'pen': _P(0.8, 'assumption', 'share of reported biallelic carriers who manifest PDE; no genotype-first study; ascertained fraction clinical incidence/genotype frequency = 0.08-0.16 against the 1 in 64,352 estimate (PMID 30043187, 16159904, 10519720) but 0.7-1.3 against the ClinVar-keyed yield, so base 0.8 with range 0.16-1.0'),
    'f_fast': _P(0.5, 'derived', 'share of manifest infants whose usual-care diagnosis comes before a newborn genomic result (about 3 weeks): 4 of 8 diagnosed within 21 days (PMID 39729892 Table 1); Norway median delay 11 days (PMID 36731270) supports a higher share'),
    'f_mid': _P(0.125, 'derived', 'share diagnosed between 3 weeks and 6 months under usual care: 1 of 8 (PMID 39729892 Table 1); 3 of 14 Dutch patients had pyridoxine after month 1 and up to 8 months (PMID 22804844); slow share = 1 - f_fast - f_mid = 0.375 (3 of 8 after 183 days)'),
    'p_lrt_u': _P(0.69, 'derived', 'share of PDE-ALDH7A1 patients managed with lysine restriction (107 of 155 in a 40-respondent dietitian survey, selected metabolic centers; PMID 38736635); only 8 of 60 scored registry participants had LRT started in the first 6 months (PMID 36008148)'),
    'p_adh_s': _P(0.85, 'assumption', 'probability a screen-detected infant is on pyridoxine plus lysine reduction in the first 6 months; adherence is easier under 6 months of age (PMID 40680317), no adherence percentage published'),
    'd_early': _P(21.9, 'published', 'IQ-point difference for pyridoxine + LRT started in the first 6 months vs pyridoxine alone or LRT after 6 months (the usual-care slow-group mix, so no further netting of late LRT), 95% CI 1.7-42.0, observational Class IV, 8 early-treated children (PMID 36008148)'),
    'w_causal': _P(0.5, 'assumption', 'weight on the observational early-LRT effect to approximate a causal effect: Class IV, 8 children, younger at testing (3.6 vs 8.3 y), confounding by late onset/residual enzyme activity and by LRT being added to children with poor trajectories (PMID 36008148); sibling pairs point the same way but are qualitative (PMID 35279367)'),
    'd_mid': _P(0.0, 'assumption', 'IQ points gained by starting pyridoxine + LRT at about 3 weeks instead of 1-6 months; no published age-gradient inside the first 6 months (PMID 36008148 compares <6 months against later only)'),
    'iq0': _P(73.8, 'published', 'mean standardized developmental score of participants NOT treated with LRT in the first 6 months, i.e. the same comparator mix (pyridoxine alone or LRT after 6 months) against which the +21.9 is measured (PMID 36008148); Dutch cohort median IQ 72 (PMID 22804844) supports it'),
    'sd_iq': _P(18.5, 'published', 'standard deviation of the 112 developmental scores, mean 75.5 (SD 18.5) (PMID 36008148); cross-check against 11/24 with IQ<70 and 7/24 borderline in PMID 34153871'),
    'dw_prof': _P(0.2, 'proxy_published', 'GBD 2015 disability weight, profound intellectual disability (PMID 29866119 Table 1)'),
    'dw_sev': _P(0.16, 'proxy_published', 'GBD 2015 disability weight, severe intellectual disability (PMID 29866119 Table 1)'),
    'dw_mod': _P(0.1, 'proxy_published', 'GBD 2015 disability weight, moderate intellectual disability (PMID 29866119 Table 1)'),
    'dw_mild': _P(0.043, 'proxy_published', 'GBD 2015 disability weight, mild intellectual disability (PMID 29866119 Table 1)'),
    'dw_bord': _P(0.011, 'proxy_published', 'GBD 2015 disability weight, borderline intellectual functioning (PMID 29866119 Table 1)'),
    'dw_scale': _P(1.0, 'proxy_published', 'multiplier on the GBD 2015 weights; 1 = general-population weights; 2004 health-professional weights are 6.7 x (mild), 4.3 x (moderate), 5.1 x (severe) higher (PMID 29866119), which the commentary argues are closer to the lifelong burden, hence upper bound 5'),
    'seiz_disutil': _P(0.3, 'assumption', 'utility loss per year of uncontrolled neonatal-infantile seizures before pyridoxine; TTO vignettes span -0.234 to 0.725 (PMID 34524653) so 0.1-0.9'),
    'delay_slow': _P(0.64, 'derived', 'mean years from first seizure to pyridoxine in the three patients diagnosed after 183 days: (225+395+76)/3 = 232 days (PMID 39729892 Table 1)'),
    'delay_mid': _P(0.08, 'derived', 'years from first seizure to pyridoxine in the one patient diagnosed at 31 days: 29 days (PMID 39729892 Table 1)'),
    'p_death_pre_dx': _P(0.0, 'assumption', "probability of death before diagnosis among delayed-diagnosis infants; only qualitative case reports ('in rare circumstances patients have died', PMID 39729892; fatal status epilepticus, PMID 40832147): not credited in base"),
    'u_life': _P(0.8, 'assumption', 'average lifetime utility used to value a death avoided; approximate UK/US adult EQ-5D level (no PDE source); applied only when p_death_pre_dx > 0 (PMID 39373091 epilepsy median EQ-5D-5L 0.87 as context)'),
    'p_treat_nonpen': _P(0.5, 'assumption', 'share of reported carriers who do NOT manifest (1 - pen) but are still started on pyridoxine and lysine reduction after a positive biomarker; no guideline for asymptomatic carriers (PMID 33200442)'),
    'diet_disutil': _P(0.02, 'assumption', 'utility loss per year on lysine-restricted diet (burden of diet, formula, blood draws); no PDE value (PMID 38736635 describes the diet; PMID 40680317 adherence)'),
    'years_lrt': _P(8, 'assumption', 'years on lysine reduction therapy; guidelines advise continuing; older children may stop the lysine-free protein substitute (PMID 38736635)'),
    'anx_qaly': _P(0.005, 'assumption', 'one-off QALY loss from a positive result in a carrier (parental anxiety, extra visits); no PDE-specific data (PMID 39446378 reports a 3.7% screen-positive rate for the panel overall)'),
    'c_confirm_child': _P(282.88, 'published', 'CMS CLFS CY2026 CPT 81406 ALDH7A1 full-gene sequence (database record; Medicare rate); sequence analysis is the confirmatory test per PMID 40832147'),
    'c_confirm_parents': _P(370.4, 'published', '2 x CLFS CY2026 CPT 81403 known familial variant $185.20 (parental phasing of compound heterozygotes, database record); biallelic variants are found in 182 of 185 tested patients (PMID 30043187)'),
    'c_biomarker': _P(48.2, 'published', 'CLFS CY2026 CPT 82542 $24.09 + CPT 83789 $24.11 biomarker confirmation; database record; biomarker assays are the PDE-ALDH7A1 diagnostic markers (PMID 33200442)'),
    'p_panel_usual': _P(0.8, 'assumption', 'share of manifest infants whose usual-care work-up uses the epilepsy gene panel CPT 81419 rather than biomarker or single-gene testing; sequence analysis is the accepted confirmation (PMID 40832147)'),
    'c_panel_usual': _P(2448.56, 'published', 'CMS CLFS CY2026 CPT 81419 epilepsy genomic sequence panel including ALDH7A1 (database record; Medicare rate); genetic testing is first-tier for epileptic encephalopathies per PMID 30043187'),
    'c_pyr_year': _P(120.0, 'assumption', 'pyridoxine 100-500 mg/day retail OTC cost per year; pyridoxine alone is not in the NADAC file (query run); minor cost (PMID 40832147 treatment dosing)'),
    'a_screen': _P(0.04, 'assumption', 'age in years (about 2 weeks) at which a newborn screen result and confirmatory biomarker return and treatment starts; genomic reporting takes days to weeks (PMID 39446378: sequencing completed in 99.6% of enrolled infants, turnaround not given in abstract)'),
    'a_slow_dx': _P(0.915, 'derived', 'mean age in years at diagnosis of the three patients diagnosed after 183 days: (228+374+401)/3 = 334 days (PMID 39729892 Table 1)'),
    'a_mid_dx': _P(0.085, 'derived', 'age in years at diagnosis of the one patient diagnosed at 31 days (PMID 39729892 Table 1)'),
    'c_formula_year': _P(6000.0, 'assumption', 'lysine-free protein substitute (GA1 formula) per year; one fetched retail listing $117.98 per 400 g can containing 1,892 kcal (WellBefore, accessed 2026-10-07); dose undocumented: if the formula supplies 25-100% of a 500 kcal/day infant intake, 0.25-1.0 x 500/1,892 x 365 x $117.98 = $2,900-$11,400 per year; 81% of LRD patients receive a lysine-free protein substitute (PMID 38736635)'),
    'c_arg_year': _P(600.0, 'assumption', 'arginine 200 mg/kg/day supplement per year (dose from PMID 38736635), retail price not found'),
    'c_dietitian_year': _P(600.0, 'assumption', 'about 6 metabolic dietitian visits per year at about $100; no unit price retrieved (PMID 38736635 describes dietitian monitoring)'),
    'hosp_ep_slow': _P(1.0, 'assumption', "hospital episodes (status epilepticus or ICU stay) avoided per delayed-diagnosis infant; delayed diagnosis 'can result in multiple hospitalizations' (PMID 39729892 discussion, no count)"),
    'c_hosp_ep': _P(10000.0, 'proxy_published', "USD per hospital episode of pediatric status epilepticus: 'regularly more than $10,000' (PMID 30270121, price year not stated)"),
    'c_id_direct_pv': _P(243600.0, 'derived', 'lifetime direct cost per person with mental retardation, 2003 dollars, 3% discounted: $12.3e9 direct / (51.2e9 / 1.014e6 persons) (PMID 14749614)'),
    'share_nonedu': _P(0.4, 'assumption', 'share of the direct ID cost that is health-system relevant (not special education); MMWR prints special education as 42-82% of direct costs but that range spans all four disabilities, and the MR-specific table is an image I could not read, so 0.4 with range 0.1-0.8 (PMID 14749614)'),
}


# ── Congenital hyperinsulinism, biallelic inactivating ABCC8/KCNJ11: result-return day against presentation day ──
def _chi_pv(rate, n):
    # present value of 1 per year for n years, first payment at t=0 (discounted to birth)
    return sum((1.0 + rate) ** -t for t in range(int(round(n))))


def _chi_exp(x):
    return 2.718281828459045 ** (-x)


def chi(p):
    v = lambda k: p[k]["value"]
    disc, hor = v("disc"), v("horizon")
    # infants whose care is brought forward: delay to expert HI care ~ exponential with median m; the genomic result
    # (day R) caps the delay at R; risk of impairment rises linearly with delay up to Dsat (Helleskov contrast = full gradient)
    lam = 0.6931471805599453 / v("median_days_expert_care")
    R, Ds = v("result_return_day"), v("delay_saturation_days")
    if R >= Ds:
        gain_delayed = 0.0
    else:
        gain_delayed = (_chi_exp(lam * R) - _chi_exp(lam * Ds)) / (lam * Ds)     # expected fraction of the full risk gradient removed
    gain_late = (1.0 - _chi_exp(lam * Ds)) / (lam * Ds)                       # first hypoglycemia after the result: genotype pre-empts delay
    gain = (1.0 - v("p_onset_after_return")) * gain_delayed + v("p_onset_after_return") * gain_late
    affected = v("penetrance") * v("p_confirm")                       # true biallelic and clinically affected
    ndi_avoided = affected * v("p_act") * gain * v("rd_ndi") * v("w_causal")
    dec = v("sev_share") * v("dec_severe") + (1.0 - v("sev_share")) * v("dec_mild")
    qaly_ndi = dec * _chi_pv(disc, hor)
    # optional branch: subtotal pancreatectomy avoided (base 0, no evidence)
    dm_years = _chi_pv(disc, hor) - _chi_pv(disc, v("dm_onset_age"))
    sub = affected * v("p_subtotal_avoided")
    qaly = ndi_avoided * qaly_ndi + sub * v("p_diabetes") * v("dec_diabetes") * dm_years - v("anxiety_qaly_loss")
    cost = (v("c_confirm") + v("c_counsel")
            + affected * v("p_act") * _chi_exp(lam * R) * v("c_early_action")
            - ndi_avoided * v("c_ndi_pv")
            - sub * (v("c_surgery") + v("p_diabetes") * v("c_dm_year") * dm_years))
    return qaly, cost


CHI_BASE = {
    'disc': _P(0.03, 'assumption', '3% annual discount rate on costs and QALYs to birth, set by the brief (the neonatal hypoglycemia model PMID 33546675 used 3.5%)'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon in years; used only for present values of quality-of-life decrements and costs (Glasgow used 80 years, PMID 33546675)'),
    'median_days_expert_care': _P(5.0, 'assumption', 'median days from first hypoglycemia to expert HI-center care in the US usual-care pathway, delay taken as exponential; bracketed by PMID 28740482 Table (Scandinavian median 0 d, referred non-Scandinavian 33 d, overall median 11 d); no US figure found'),
    'result_return_day': _P(13.0, 'derived', 'genomic newborn screening result day: average 13 days (PMID 41068466, BabyScreen+); Early Check median 38 days from consent (PMID 40913169); rapid in-hospital sequencing not a published newborn-screening figure'),
    'delay_saturation_days': _P(30.0, 'assumption', 'delay (days) at which the impairment risk reaches the >5-day group level of Helleskov (PMID 28740482); the 60-child >5-day group includes delays up to 2,519 days, no dose-response printed'),
    'p_onset_after_return': _P(0.03, 'assumption', 'share of biallelic infants whose first hypoglycemia comes after the result day (so genotype pre-empts rather than shortens delay); Lord diffuse median presentation 0 months (PMID 24057290) and KCNJ11 median 1 day (PMID 23345197) imply few late presenters; late onset (>30 d) was 25/75 in an all-type mixed cohort (PMID 28740482)'),
    'penetrance': _P(0.9, 'assumption', 'clinically significant CHI given a true biallelic K-ATP P/LP genotype; biallelic genotypes with mild or diazoxide-responsive course exist (3 of 10 avoided surgery in PMID 21378087; one responsive compound heterozygote in PMID 23275527); no genotype-first estimate'),
    'p_confirm': _P(0.9, 'assumption', "reported 'biallelic' call confirmed in trans by parental testing; allelic false positives are the main error of genomic newborn screening (all 3 ABCC8 positives were single variants, PMID 40913169); no biallelic false-positive rate published"),
    'p_act': _P(0.8, 'assumption', 'share of affected infants whose care is actually brought forward by the result (monitoring, referral to an expert HI center); not measured; GUARDIAN consent 72% (PMID 39446378) is handled as uptake outside this function'),
    'rd_ndi': _P(0.25, 'derived', 'risk difference in neurodevelopmental impairment between prompt and delayed expert care: 3/15 (20%) vs 32/60 (53%) = 0.33 (PMID 28740482) and 20.5% vs 40% = 0.195 (PMID 38792494); 0.25 lies between the two, it is not a pooled estimate'),
    'w_causal': _P(0.4, 'assumption', 'fraction of the observed association treated as causal (confounding by severity, country and ascertainment; adjusted OR rests on n=31 in PMID 28740482; OR 10.7 delay-brain injury in PMID 33424766)'),
    'sev_share': _P(0.5, 'derived', 'severe share of impairment: 15 of 30 (PMID 33424766) and 18 of 26 (PMID 23730298)'),
    'dec_severe': _P(0.5, 'proxy_published', 'utility decrement for severe impairment relative to an age norm of 0.90: catalog utilities 0.28 (severe learning disability) and 0.35 (cerebral palsy) (PMID 28990449 via PMID 33546675)'),
    'dec_mild': _P(0.15, 'assumption', 'decrement for mild impairment; catalog cognitive impairment 0.48 (PMID 33546675) is probably too severe for mild CHI sequelae; the only generic HRQoL study in CHI found no deficit (PMID 31632349)'),
    'anxiety_qaly_loss': _P(0.002, 'assumption', 'discounted QALY lost to parental anxiety and labeling per reported carrier; no CHI estimate'),
    'p_subtotal_avoided': _P(0.0, 'assumption', 'share of affected infants spared a subtotal pancreatectomy by the birth genotype; no study measures it; usual care already uses rapid K-ATP testing and PET (PMID 21378087, PMID 30343978)'),
    'p_diabetes': _P(0.84, 'published', '84% of near-total pancreatectomy patients developed diabetes (PMID 33475139); 91% by 14 years (PMID 22190679)'),
    'dec_diabetes': _P(0.06, 'proxy_published', 'utility decrement for diabetes: children with T1D 0.91 (PMID 37915225) against an age norm of 0.90-0.95'),
    'dm_onset_age': _P(8.0, 'derived', 'median age at diabetes diagnosis 7.7 years after pancreatectomy in a US series (PMID 26327482)'),
    'c_confirm': _P(1401.87, 'derived', 'CMS CLFS CY2026 Q3: ABCC8 81407 $846.27 + KCNJ11 81403 $185.20 + two parental 81403 $370.40 (CMS CLFS database record) [web:cms-clfs-2026]'),
    'c_counsel': _P(400.0, 'assumption', 'one genetic counseling and expert-center visit; no source'),
    'c_early_action': _P(5000.0, 'assumption', 'extra cost of earlier expert-center transfer and monitoring per infant whose care is brought forward; scale from US claims $203,913 first-year charges and $5,388 derived day charge (ISPOR 2026 abstract, unindexed; PMID 30029695 for UK scale)'),
    'c_ndi_pv': _P(200000.0, 'proxy_published', 'present value of health-care cost per neurodevelopmental impairment case: NZD 291,440 x 0.6929 (Federal Reserve G.5A 2018 annual average, econ/currency.py; the rate typed here before matched no G.5A year) = about USD 201,900 in 2018 prices, derived from PMID 33546675, which discounted at 3.5% (not 3%) so the present value is slightly low for a 3% rate'),
    'c_surgery': _P(100000.0, 'assumption', 'subtotal pancreatectomy admission cost, no US figure found (UK cost model PMID 30029695 names it the dominant cost); only enters when p_subtotal_avoided > 0'),
    'c_dm_year': _P(8000.0, 'assumption', 'annual cost of pediatric/adult insulin-treated diabetes; UK GBP 2,183-2,925 (PMID 30029695); only enters when p_subtotal_avoided > 0'),
}


# ── Hereditary hemorrhagic telangiectasia (ENG, ACVRL1, SMAD4): PAVM and brain AVM screening in children, modeled per gene ──
def _hht_ann(n, start=0.0):
    """PV at birth of 1 per year for n years beginning at age `start`, 3% discounting (end-of-year)."""
    if n <= 0:
        return 0.0
    return (1 - (1 + R) ** -n) / R * (1 + R) ** -start


def _hht_df(age):
    return (1 + R) ** -age


def _hht_v(p, k):
    return p[k]["value"]


def _hht_u_share(p, pe):
    """Share of untreated events that usual care cannot prevent: undiagnosed carriers (with a severity discount,
    because carriers nobody has diagnosed are probably milder than registry patients) plus diagnosed carriers whose
    event comes before the usual diagnosis age (pe)."""
    f = _hht_v(p, "share_diagnosed_usual_care")
    return (1 - f) * _hht_v(p, "severity_undiagnosed") + f * pe


def _hht_sev_factor(p):
    """Expected AVM burden in the screened population relative to registry patients: diagnosed carriers (share f)
    look like registry patients, undiagnosed carriers are scaled by severity_undiagnosed. Used so that costs and
    harms scale with the same prevalence as the benefits."""
    f = _hht_v(p, "share_diagnosed_usual_care")
    return f + (1 - f) * _hht_v(p, "severity_undiagnosed")


def _hht_qaly_loss_pavm_event(p):
    """Discounted-to-birth QALYs lost per paradoxical stroke or brain abscess from a PAVM."""
    age = _hht_v(p, "age_event_pavm")
    rem = _hht_v(p, "years_after_event_pavm")
    dead = _hht_v(p, "p_death_pavm_event") * _hht_v(p, "u_baseline_adult") * _hht_ann(rem, age)
    surv = (1 - _hht_v(p, "p_death_pavm_event")) * _hht_v(p, "loss_per_year_pavm_survivor") * _hht_ann(rem, age)
    return dead + surv


def _hht_qaly_loss_ich(p):
    """Discounted-to-birth QALYs lost per intracranial hemorrhage from a brain AVM."""
    age = _hht_v(p, "age_ich")
    rem = _hht_v(p, "years_after_ich")
    a = _hht_ann(rem, age)
    dead = _hht_v(p, "p_death_ich") * _hht_v(p, "u_baseline_adult") * a
    sev = _hht_v(p, "p_severe_ich") * _hht_v(p, "loss_per_year_severe_ich") * a
    mod = (1 - _hht_v(p, "p_death_ich") - _hht_v(p, "p_severe_ich")) * _hht_v(p, "loss_per_year_other_ich") * a
    return dead + sev + mod


def _hht_gene(p, g):
    pen = _hht_v(p, "penetrance_clinical")
    f = _hht_v(p, "share_diagnosed_usual_care")
    dxa = _hht_v(p, "age_dx_usual_care")
    # PAVM pathway: treatable PAVM probability, events avoided by screening-led embolization
    p_pavm = pen * _hht_v(p, "p_pavm_" + g) * _hht_v(p, "share_pavm_treatable")
    u_pavm = _hht_u_share(p, _hht_v(p, "p_event_before_dx_pavm"))
    ev_pavm = p_pavm * _hht_v(p, "p_event_untreated_pavm") * u_pavm * _hht_v(p, "eff_embolization")
    q_pavm = ev_pavm * _hht_qaly_loss_pavm_event(p)
    c_pavm_ev = ev_pavm * _hht_v(p, "cost_event_pavm") * _hht_df(_hht_v(p, "age_event_pavm"))
    # brain AVM pathway
    p_bavm = pen * _hht_v(p, "p_bavm_" + g)
    u_bavm = _hht_u_share(p, _hht_v(p, "p_ich_before_dx"))
    ev_ich = p_bavm * _hht_v(p, "p_ich_untreated") * u_bavm * _hht_v(p, "p_treat_bavm") * _hht_v(p, "eff_bavm_treatment")
    q_ich = ev_ich * _hht_qaly_loss_ich(p)
    c_ich_ev = ev_ich * _hht_v(p, "cost_event_ich") * _hht_df(_hht_v(p, "age_ich"))
    # earlier medical management of epistaxis and anemia: diagnosed carriers gain during the diagnostic delay, never-diagnosed carriers (milder, severity-scaled) over the rest of life
    fs = _hht_v(p, "age_first_symptom")
    q_early = (pen * _hht_v(p, "util_decrement_hht") * _hht_v(p, "share_recoverable_early_mgmt")
               * (f * _hht_ann(dxa - fs, fs) + (1 - f) * _hht_v(p, "severity_undiagnosed") * _hht_ann(_hht_v(p, "horizon") - fs, fs)))
    # harms
    sf = _hht_sev_factor(p)
    n_ct = _hht_v(p, "ct_false_positive_per_carrier") + _hht_v(p, "ct_per_pavm") * pen * _hht_v(p, "p_pavm_" + g) * sf
    n_mri = _hht_v(p, "n_brain_mri")
    harm = (n_ct * _hht_v(p, "harm_qaly_per_child_ct")
            + n_mri * _hht_v(p, "p_sedation_mri") * _hht_v(p, "harm_qaly_per_sedated_mri")
            + _hht_v(p, "harm_qaly_result_anxiety")
            + p_pavm * sf * _hht_v(p, "harm_qaly_embolization")
            + p_bavm * sf * _hht_v(p, "p_treat_bavm") * _hht_v(p, "p_worsening_bavm_treatment") * _hht_v(p, "qaly_loss_bavm_worsening"))
    qaly = q_pavm + q_ich + q_early - harm
    # costs, discounted to birth. Screening arm pays at the screening ages; usual care pays the same bundle at the
    # usual diagnosis age for the share f who are ever diagnosed (offset, so the cost shown is incremental).
    n_ttce_uc = _hht_v(p, "n_ttce_usual_care")
    n_mri_uc = _hht_v(p, "n_brain_mri_usual_care")
    c_ttce = _hht_v(p, "cost_ttce") * (_hht_v(p, "n_ttce") * _hht_df(_hht_v(p, "mean_age_screens")) - f * n_ttce_uc * _hht_df(dxa))
    c_ct = _hht_v(p, "cost_chest_ct") * n_ct * (_hht_df(_hht_v(p, "mean_age_ct")) - f * _hht_df(dxa))
    mri_unit = _hht_v(p, "cost_brain_mri") + _hht_v(p, "p_sedation_mri") * _hht_v(p, "cost_sedation")
    mri_unit_uc = _hht_v(p, "cost_brain_mri")
    c_mri = n_mri * mri_unit * _hht_df(_hht_v(p, "mean_age_mri")) - f * n_mri_uc * mri_unit_uc * _hht_df(dxa)
    emb = p_pavm * sf * _hht_v(p, "embol_sessions") * _hht_v(p, "cost_pavm_embolization")
    c_emb = emb * (_hht_df(_hht_v(p, "mean_age_embolization")) - f * _hht_df(dxa))
    bav = p_bavm * sf * _hht_v(p, "p_treat_bavm") * _hht_v(p, "cost_bavm_treatment")
    c_bav = bav * (_hht_df(_hht_v(p, "mean_age_bavm_treatment")) - f * _hht_df(dxa))
    cv = _hht_v(p, "cost_annual_visit")
    kids = _hht_v(p, "child_follow_years")
    adult_freq = _hht_v(p, "adult_visit_per_year")
    c_visit = (cv * _hht_ann(kids)
               + cv * adult_freq * _hht_ann(dxa - kids, kids)
               + (1 - f) * cv * adult_freq * _hht_ann(_hht_v(p, "horizon") - dxa, dxa))
    c_other = _hht_v(p, "cost_confirmation_counselling") + pen * _hht_v(p, "cost_early_mgmt_shift")
    # a child already known through an affected parent gets the same SCREENS in both arms: only the unknown share of the screening and visit cost
    # is incremental. Treatment costs, the events averted and the QALYs are NOT scaled (the event shares are registry averages that already mix known
    # and unknown families, so scaling them would discount the benefit twice).
    unknown = 1 - _hht_v(p, "share_known_family")
    cost = (c_ttce + c_ct + c_mri + c_visit) * unknown + c_emb + c_bav + c_other - c_pavm_ev - c_ich_ev
    return qaly, cost


def hht_eng(p):
    return _hht_gene(p, "eng")


def hht_acvrl1(p):
    return _hht_gene(p, "acvrl1")


def hht_smad4(p):
    return _hht_gene(p, "smad4")


def hht(p):
    """Yield-weighted per-carrier QALY and cost across ENG, ACVRL1, SMAD4 (assay sensitivity applies to the yield)."""
    ys = {g: _hht_v(p, "yield_" + g) for g in ("eng", "acvrl1", "smad4")}
    tot = sum(ys.values())
    q = c = 0.0
    for g, fn in (("eng", hht_eng), ("acvrl1", hht_acvrl1), ("smad4", hht_smad4)):
        qq, cc = fn(p)
        q += ys[g] / tot * qq
        c += ys[g] / tot * cc
    return q, c


HHT_BASE = {
    'yield_eng': _P(0.000100117, 'derived', 'gnomAD v4 ClinVar P/LP ENG carriers per person with >=1 review star, 2 x sum(AC/AN) = 1 in 9,988 (database record, my arithmetic 2026-10-07); all-star 1 in 5,702 includes two 0-star variants (p.Asp578Glu) that supply 3.8e-5 of the 8.8e-5 allele frequency; Gaetani 2026 reports 1.753-2.555 per 5,000 for ENG+ACVRL1 P/LP in gnomAD, All of Us and RGC-ME (PMID 41610956); clinical prevalence 1 in 5,000-8,000 (PMID 11793473)'),
    'yield_acvrl1': _P(0.0001303, 'derived', 'gnomAD v4 ClinVar P/LP ACVRL1 carriers per person, >=1 review star, 1 in 7,675 (database record, my arithmetic); 2-star 1 in 12,158, all-star 1 in 7,149; same caveats and cross-check as ENG (PMID 41610956)'),
    'yield_smad4': _P(1.3691e-05, 'derived', 'gnomAD v4 ClinVar P/LP SMAD4 carriers, 1 in 73,039 (database record); includes juvenile-polyposis-only variants, so an upper bound for JP-HHT overlap (SMAD4 is under 2% of HHT referrals, PMID 25674101)'),
    'penetrance_clinical': _P(0.9, 'proxy_published', 'Clinically ascertained cohorts: maximum penetrance for at least one manifestation 97% (PMID 2729347), all symptomatic by age 40 (PMID 1518020), at least 95% develop recurrent epistaxis (PMID 25674101), CHORUS 95% (PMID 41843464). No genotype-first (biobank) penetrance for ENG/ACVRL1 was found; unselected carriers are likely milder'),
    'share_diagnosed_usual_care': _P(0.64, 'derived', 'Funen clinical prevalence 15.6 per 100,000 in 1995 (PMID 11016284) divided by gnomAD genotype frequency 2.44e-4 = 0.64; CHORUS says 63% of diagnoses come in mid-to-late adulthood (PMID 41843464); Sweden registry prevalence 9.3 per 100,000 (PMID 42410718) would give 0.38'),
    'age_dx_usual_care': _P(37.0, 'published', 'CHORUS mean age at formal diagnosis 37 years; 15% diagnosed by 13, 30% by 25 (PMID 41843464); Pierucci diagnostic age 40.1 years (PMID 22676497)'),
    'age_first_symptom': _P(16.0, 'published', 'CHORUS mean age of first HHT symptom or complication 16 years (PMID 41843464); Pierucci clinical onset 14.1 years (PMID 22676497)'),
    'severity_undiagnosed': _P(0.6, 'assumption', 'Carriers nobody has diagnosed are probably milder than registry patients; no genotype-first ENG/ACVRL1 AVM prevalence found. Scales the preventable-event share for the undiagnosed part. Range 0.2-1.0'),
    'p_pavm_eng': _P(0.634, 'published', 'CHORUS ENG carriers with a PAVM 102/161 = 63.4% (all ages, clinical centers; PMID 41843464); Lesca asymptomatic PAVM 54% plus symptomatic 34% in HHT1 (PMID 17224686)'),
    'p_pavm_acvrl1': _P(0.152, 'published', 'CHORUS ACVRL1 carriers with a PAVM 26/171 = 15.2% (PMID 41843464); Lesca asymptomatic 12.8%, symptomatic 5.2% in HHT2 (PMID 17224686)'),
    'p_pavm_smad4': _P(0.476, 'published', 'CHORUS SMAD4 carriers with a PAVM 10/21 = 47.6% (PMID 41843464); tiny n'),
    'share_pavm_treatable': _P(0.73, 'derived', 'CHORUS 195 of 268 participants with a PAVM had been treated = 73% (PMID 41843464); the rest have feeding arteries too small to embolize'),
    'p_event_untreated_pavm': _P(0.2, 'derived', 'Shovlin review: cross-sectional brain abscess 9.05% and ischemic stroke 11.3% after adjusting for ascertainment bias in 219 consecutive PAVM/HHT patients (PMID 25420112; primary PMID 17981912, full text paywalled); Danish abscess 7.8% among HHT with PAVM, 7 of 9 ENG (PMID 23962120); stroke 12.3% of 497 CT-proven PAVM (PMID 24586400). Sum of two events, some patients had both'),
    'p_event_before_dx_pavm': _P(0.45, 'assumption', "Among carriers who are eventually diagnosed, share whose stroke or abscess occurs before the usual diagnosis (age 37). Shovlin: events 'usually prior to the diagnosis of underlying PAVMs/HHT' (PMID 17981912, abstract); majority of strokes/abscess in people not yet diagnosed, median delay event to PAVM diagnosis 2 y (PMID 25420112); Faughnan children series 8/42 (19%) already had stroke or abscess at first assessment (PMID 15580209)"),
    'eff_embolization': _P(0.6, 'assumption', 'Observational: PAVM embolization reduced ischemic stroke rate (p=0.028) and no stroke or abscess followed obliteration of all visible PAVMs (PMID 17981912); screened-and-treated Dutch children had 0 PAVM complications in 7,102 patient-years (PMID 39789946). Discounted to 0.6 for selection (treated patients are healthier, immortal time), recanalization 15% of PAVMs (PMID 15580209), and PAVMs too small to treat; no randomized evidence'),
    'age_event_pavm': _P(45.0, 'assumption', 'Median age of PAVM-related ischemic stroke 52 years (IQR 41-63; PMID 24586400); abscess probably younger; no abscess recorded in children 15 or younger (PMID 37085327)'),
    'years_after_event_pavm': _P(35.0, 'derived', '80-year horizon minus age at event'),
    'p_death_pavm_event': _P(0.07, 'assumption', 'In-hospital case fatality 1.8% for PAVF-related ischemic stroke (PMID 34082575); brain abscess case fatality not found for HHT; composite assumption'),
    'loss_per_year_pavm_survivor': _P(0.27, 'derived', 'Post systematic review: utility 0.72 minor and 0.41 major stroke among survivors (TTO), EuroQol-mapped 0.71 and 0.32 (PMID 11387509). 70% minor at 0.68 and 30% major at 0.35 gives 0.58; baseline 0.85 less 0.58 = 0.27 per year'),
    'u_baseline_adult': _P(0.85, 'proxy_published', 'Spanish EQ-5D-3L social index: general population 0.89 (Catalonia) and 0.87 (Navarre), HHT adults 0.77 (PMID 28114930); 0.85 used as the baseline for an adult carrier before an event'),
    'p_bavm_eng': _P(0.15, 'derived', 'Meta-analysis brain AVM prevalence HHT1 13.4% (95% CI 9.5-17.4) (PMID 27767404); CHORUS ENG 42/161 = 26.1% (PMID 41843464); pediatric ENG 19.7% (PMID 35176532); Uppsala ENG carriers 35.8% brain AVM (PMID 41915210). Base set between meta-analysis and registries'),
    'p_bavm_acvrl1': _P(0.04, 'derived', 'Meta-analysis HHT2 2.4% (95% CI 1.0-3.8) (PMID 27767404); CHORUS ACVRL1 10/171 = 5.8% (PMID 41843464); pediatric ACVRL1 4.9% (PMID 35176532); Uppsala 3.6% (PMID 41915210)'),
    'p_bavm_smad4': _P(0.05, 'assumption', 'CHORUS SMAD4 2/21 = 9.5% brain AVM (PMID 41843464); pediatric SMAD4 0% (PMID 35176532); n very small'),
    'p_ich_untreated': _P(0.25, 'derived', 'Annual rupture risk of unruptured HHT brain AVM 0.43% (95% CI 0.11-1.73) over a long life, 1.02% overall, 14% presented with ICH (PMID 25858236); children about 0.7% per lesion per year (PMID 38816017 review); CHORUS 16 ICH among 81 brain AVMs (PMID 41843464). Lifetime untreated ICH probability around 0.25'),
    'p_ich_before_dx': _P(0.55, 'derived', 'CHORUS: 10 of 16 first ICH (63%) by age 25 while only 30% of participants were diagnosed with HHT by 25 and 56% of ICH patients had a known brain AVM (PMID 41843464); Saleh: 3 of 4 children presenting with ICH had not been diagnosed with HHT although each had an affected relative (PMID 24080277)'),
    'p_treat_bavm': _P(0.5, 'assumption', 'CHORUS: 30 of 81 (37%) with a brain AVM had treatment (PMID 41843464); screening-detected lesions in children are more often treated; decision is lesion-specific (PMID 38816017)'),
    'eff_bavm_treatment': _P(0.6, 'assumption', "Observational only. Treatment removes the lesion's rupture risk mechanistically, but ARUBA (adult sporadic AVM) favored medical management at 5 years and does not transfer to children (PMID 38816017 review); HHT surgical vs nonsurgical functional outcome not different (PMID 28973426). Net of procedure risk handled separately"),
    'age_ich': _P(18.0, 'derived', 'Mean age of HHT brain AVM ICH 26 +/- 18 years, ENG 26, ACVRL1 18 (PMID 22991266); 63% of first ICH by age 25 (PMID 41843464); pediatric ICH at 4.3-7.7 years (PMID 32718529)'),
    'years_after_ich': _P(62.0, 'derived', '80-year horizon minus age at event'),
    'p_death_ich': _P(0.1, 'assumption', 'Pediatric hemorrhagic stroke mortality estimated 4%-54% in the AHA statement as quoted in PMID 38816017; HHT-specific case fatality not found'),
    'p_severe_ich': _P(0.46, 'proxy_published', '46% (38/82) of children with hemorrhagic presentation of an untreated brain AVM were severely disabled, mRS above 3 (PMID 28241126; non-HHT AVMs)'),
    'loss_per_year_severe_ich': _P(0.5, 'derived', 'Post: major stroke utility 0.26-0.41 against baseline 0.85-0.9 (PMID 11387509), loss about 0.5 per year'),
    'loss_per_year_other_ich': _P(0.1, 'assumption', "Mild or moderate residual deficit after ICH; Post minor-stroke utilities 0.55-0.72 imply 0.15-0.30, halved for children's recovery (PMID 11387509)"),
    'cost_event_pavm': _P(114636.0, 'derived', 'Taylor lifetime cost of ischemic stroke in the US $90,981 in 1990 dollars, 58% of it indirect so direct 42% = $38,212 (PMID 8784113), times an assumed medical-inflation factor of 3.0 to 2026 (factor not sourced)'),
    'cost_event_ich': _P(155692.0, 'derived', 'Taylor lifetime cost of ICH $123,565 in 1990 dollars, direct 42% = $51,897 (PMID 8784113), times assumed inflation 3.0; pediatric acute ICH hospital cost $24,117 in 2003 dollars (PMID 19590056)'),
    'cost_ttce': _P(625.72, 'derived', 'CMS CY2026: OPPS October 2026 Addendum B CPT 93306 $558.25 (APC 5524) plus physician interpretation 2.02 RVU x CF 33.4009 = $67.47; Medicare price, 2026 dollars; no separate code for agitated saline (database record)'),
    'n_ttce': _P(6.0, 'assumption', "Initial contrast echo and re-screening about every 5 years (15 of 25 North American HHT centers rescreen children's lungs every 5 years, PMID 39522006; guideline repeat at least every 5 years, PMID 39254659), counted to about age 26"),
    'n_ttce_usual_care': _P(1.0, 'assumption', 'Usual-care diagnosed carriers get one initial PAVM screen at diagnosis within this comparison; later re-screens occur in both arms'),
    'mean_age_screens': _P(13.0, 'assumption', 'mean of screens at about 1, 6, 11, 16, 21, 26'),
    'cost_chest_ct': _P(156.24, 'derived', 'CMS CY2026: OPPS CPT 71250 $106.81 plus physician 1.48 RVU x 33.4009 = $49.43 (database record); pediatric low-dose protocols and sedation not priced'),
    'ct_false_positive_per_carrier': _P(0.3, 'assumption', 'Contrast echo has high sensitivity but low specificity in children, so grade 1 shunts lead to CT without a PAVM (PMID 29274888, abstract)'),
    'ct_per_pavm': _P(2.5, 'assumption', 'diagnostic CT plus post-embolization and later CT per carrier with a PAVM (guideline: CT 6-12 months after embolization then every 3 years, PMID 25420112)'),
    'mean_age_ct': _P(12.0, 'assumption', 'approximate mean age at chest CT (diagnostic and follow-up CT around childhood)'),
    'cost_brain_mri': _P(461.64, 'derived', 'CMS CY2026: OPPS CPT 70553 $356.43 plus physician 3.15 RVU x 33.4009 = $105.21 (database record); Medicare price'),
    'n_brain_mri': _P(2.0, 'assumption', 'Guideline: contrast MRI of the brain in children at HHT diagnosis (PMID 38816017); 21 of 25 centers rescreen children with enhanced MRI (PMID 39522006)'),
    'n_brain_mri_usual_care': _P(1.0, 'assumption', 'diagnosed usual-care carriers get one initial brain MRI at diagnosis'),
    'p_sedation_mri': _P(0.5, 'assumption', 'children under about 6 years need sedation or anesthesia; first scan in infancy often feed-and-wrap'),
    'cost_sedation': _P(900.0, 'assumption', 'anesthesia professional plus facility fee for sedated pediatric MRI; no US unit cost found'),
    'mean_age_mri': _P(6.0, 'assumption', 'first MRI in infancy or early childhood and a re-screen around 10 years (see n_brain_mri; PMID 39522006)'),
    'cost_pavm_embolization': _P(19142.19, 'derived', 'CMS CY2026: OPPS October 2026 Addendum B CPT 37242 $18,728.69 (APC 5194) plus physician facility 12.38 RVU x 33.4009 = $413.50 (database record); Medicare price, 2026 dollars'),
    'embol_sessions': _P(1.3, 'assumption', 'Children: reperfusion in 23 of 153 PAVMs (15%) with 18 retreated (PMID 15580209)'),
    'mean_age_embolization': _P(15.0, 'assumption', 'Dutch screened children PAVMs found at mean 8.7 years (PMID 19386691), embolized in childhood in 13% (PMID 39789946); adult re-screen finds more'),
    'cost_bavm_treatment': _P(60000.0, 'assumption', 'Neurovascular embolization, radiosurgery or surgery with admission; floor is CMS OPPS CPT 61624 $18,728.69 (database record); no HHT-specific US cost found'),
    'mean_age_bavm_treatment': _P(8.0, 'assumption', 'Screening-detected lesions are treated in childhood (PMID 38816017)'),
    'p_worsening_bavm_treatment': _P(0.09, 'published', '9% of HHT patients treated surgically for a brain AVM had worse functional status at follow-up, versus 16% in the nonsurgical group (PMID 28973426)'),
    'qaly_loss_bavm_worsening': _P(3.0, 'assumption', 'discounted QALYs lost per permanent functional worsening after neurovascular treatment in childhood'),
    'cost_annual_visit': _P(222.39, 'derived', 'CMS CY2026 CPT 99215 non-facility 5.76 RVU x 33.4009 = $192.39 plus a $30 laboratory allowance for hemoglobin and ferritin (allowance is an assumption)'),
    'child_follow_years': _P(18.0, 'assumption', 'annual HHT-expert review with hemoglobin from birth to 18 (registry childhood action)'),
    'adult_visit_per_year': _P(0.5, 'assumption', 'biennial review from 18 until the usual diagnosis age and for never-diagnosed carriers afterwards'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon in years'),
    'cost_confirmation_counselling': _P(640.0, 'assumption', 'confirmation visit CPT 99205 7.09 RVU x 33.4009 = $236.81 plus confirmatory targeted sequencing about $400 (assumption; no CLFS price retrieved) and genetic counseling'),
    'util_decrement_hht': _P(0.11, 'derived', 'EQ-5D-3L index HHT adults 0.77 (n=187) versus 0.89 and 0.87 in Spanish general populations, decrement about 0.10-0.12; by epistaxis impact mild 0.82, moderate 0.78, severe 0.61 (PMID 28114930)'),
    'share_recoverable_early_mgmt': _P(0.05, 'assumption', 'share of the HHT utility decrement that earlier recognition and treatment of epistaxis and iron deficiency would recover during the diagnostic delay (about 21 years, CHORUS, PMID 41843464; 25.7 years, PMID 22676497); no comparative evidence'),
    'cost_early_mgmt_shift': _P(4000.0, 'assumption', 'extra PV of earlier iron infusions, ENT hemostatic procedures and visits for carriers who become symptomatic; context: HHT claims about $19,000 per patient-year, $27,000 with anemia (PMID 40600700), IV ferric carboxymaltose $826.5 per infusion and ENT hemostatic procedure $8,501 (PMID 38537061)'),
    'harm_qaly_per_child_ct': _P(0.003, 'assumption', 'radiation risk of one chest CT in a young child; no HHT-specific estimate'),
    'harm_qaly_per_sedated_mri': _P(0.0005, 'assumption', 'sedation or anesthesia risk and recovery burden'),
    'harm_qaly_result_anxiety': _P(0.01, 'assumption', "parental and later personal anxiety from a positive result; 'increased anxiety' is an argument against screening raised in PMID 38816017"),
    'harm_qaly_embolization': _P(0.01, 'assumption', 'pleuritic chest pain in 24% of sessions and device complications in 3% of sessions, no long-term complications (PMID 15580209)'),
    'uptake': _P(0.77, 'derived', 'BabyScreen+ enrollment initiated by 1,288 parents, 23% did not complete or declined: 1 - 0.23 = 0.77 (PMID 41068466); opt-in volunteers in a public system, not a US population rate. Applies to the yield, outside hht()'),
    'sens_short_variant': _P(0.9, 'derived', '1 - share of ENG/ACVRL1 mutations that are large deletions or duplications (6-10%), less allowance for coverage and unlisted variants (PMID 25674101); clinical sensitivity 87% in probands meeting all four Curacao criteria (PMID 20414677). Applies to the yield, outside hht()'),
}


# ── OTC deficiency (X-linked): hemizygous neonatal-onset, late-onset males and heterozygous females, with result turnaround ──
_OTC_R = 0.03


def _otc_annuity(n, start=0.0):
    """PV at birth of 1 per year for n years beginning at age `start`, 3% discounting (end-of-year)."""
    if n <= 0:
        return 0.0
    return (1 - (1 + _OTC_R) ** -n) / _OTC_R * (1 + _OTC_R) ** -start


def _otc_v(p, k):
    return p[k]["value"]


def _otc_p_onset_after(p, day):
    """P(first crisis of a neonatal-onset proximal UCD male occurs after `day` days of life).
    Piecewise-uniform CDF through the registry onset split: <=2 d, 3-7 d, 8-28 d."""
    a, b, c = _otc_v(p, "onset_le2d"), _otc_v(p, "onset_3_7d"), _otc_v(p, "onset_gt7d")
    tot = a + b + c
    a, b, c = a / tot, b / tot, c / tot
    if day <= 0:
        return 1.0
    if day <= 2:
        return 1.0 - a * day / 2.0
    if day <= 7:
        return (b + c) - b * (day - 2.0) / 5.0
    if day <= 28:
        return c * (28.0 - day) / 21.0
    return 0.0


def _otc_loss(p, age, kind):
    """PV at birth of QALYs lost from `age` to horizon: kind 'death' (lose all) or 'ndi' (utility gap)."""
    h = _otc_v(p, "horizon")
    gap = _otc_v(p, "u_norm") if kind == "death" else _otc_v(p, "u_norm") - _otc_v(p, "u_ndi")
    return gap * _otc_annuity(h - age, age)


def _otc_groups(p):
    """Per genotype-positive child in each X-linked group: dict(group -> (yield_per_birth, qaly, cost, detail))."""
    h = _otc_v(p, "horizon")
    c = _otc_v(p, "clinical_incidence")
    mb = _otc_v(p, "male_birth_fraction")
    y_nm = c * _otc_v(p, "share_nm")
    y_lom = mb * _otc_v(p, "gnomad_male_freq")
    y_f = (1 - mb) * _otc_v(p, "gnomad_female_freq")
    pen_m = min(1.0, c * _otc_v(p, "share_lom") / y_lom)
    pen_f = min(1.0, c * _otc_v(p, "share_symf") / y_f)
    w = _otc_v(p, "causal_weight")
    out = {}

    # ---- neonatal-onset hemizygous males -------------------------------------------------
    f = _otc_v(p, "f_known_nm")
    result_day = _otc_v(p, "result_day")
    p_before = _otc_p_onset_after(p, result_day) * _otc_v(p, "p_act")
    m_u, d_u = _otc_v(p, "mort_usual_nm"), _otc_v(p, "ndi_usual_nm")
    m_e = m_u * (1 - _otc_v(p, "early_effect_death"))
    d_e = d_u * (1 - _otc_v(p, "early_effect_ndi"))
    Qd, Qn = _otc_loss(p, 0, "death"), _otc_loss(p, 0, "ndi")
    loss_u = m_u * Qd + (1 - m_u) * d_u * Qn
    loss_e = m_e * Qd + (1 - m_e) * d_e * Qn
    scale = (1 - f) * p_before * w
    q = scale * (loss_u - loss_e)
    d_surv = scale * (m_u - m_e)                       # extra survivors per positive child
    d_ndi_free = scale * ((1 - m_u) * d_u - (1 - m_e) * d_e)
    pv_scav = _otc_annuity(h)
    undiag = _otc_p_onset_after(p, result_day)   # share not yet ill (hence not yet diagnosed) when the result arrives
    cost = (1 - f) * undiag * (_otc_v(p, "confirm_cost") + _otc_v(p, "monitor_cost_year") * _otc_annuity(_otc_v(p, "monitor_years")))
    cost += _otc_v(p, "counselling_cost")              # one genetics visit per reported positive, as in the other two groups (F18)
    cost -= scale * _otc_v(p, "crisis_avoided_share") * _otc_v(p, "cost_crisis_neonatal")
    cost += d_surv * (_otc_v(p, "p_lt") * _otc_v(p, "cost_lt") + (1 - _otc_v(p, "p_lt")) * _otc_v(p, "cost_scav_year") * pv_scav)
    q -= (1 - f) * undiag * _otc_v(p, "anxiety_qaly")
    out["neonatal_male"] = (y_nm, q, cost, dict(p_before=p_before, deaths_avoided=d_surv))

    # ---- late-onset / attenuated hemizygous males and heterozygous females --------------------
    f = _otc_v(p, "f_known_other")
    for name, y, pen, e_start in (("late_male", y_lom, pen_m, _otc_v(p, "early_start_male")),
                                  ("female", y_f, pen_f, _otc_v(p, "early_start_female"))):
        age = _otc_v(p, "age_first_crisis")
        Qd, Qn = _otc_loss(p, age, "death"), _otc_loss(p, age, "ndi")
        fcd, fcn = _otc_v(p, "fc_death"), _otc_v(p, "fc_ndi")
        per_crisis = fcd * Qd + (1 - fcd) * fcn * Qn
        prev = _otc_v(p, "p_prevent_fc") * w
        q = (1 - f) * pen * prev * per_crisis
        # late-life crisis in the apparently non-penetrant (Sen 2024: about 4% at median age 50)
        a50 = _otc_v(p, "age_late_crisis")
        pc = fcd * _otc_loss(p, a50, "death") + (1 - fcd) * fcn * _otc_loss(p, a50, "ndi")
        q += (1 - f) * (1 - pen) * _otc_v(p, "p_late_crisis") * _otc_v(p, "p_prevent_late") * w * pc
        q -= (1 - f) * _otc_v(p, "anxiety_qaly")
        # treatment burden of early-started chronic therapy
        a_dx = _otc_v(p, "age_dx_usual")
        ptx = _otc_v(p, "p_tx_usual")
        q -= (1 - f) * e_start * _otc_v(p, "tx_disutility") * (_otc_annuity(h) - pen * ptx * _otc_annuity(h - a_dx, a_dx))
        cost = (1 - f) * (_otc_v(p, "confirm_cost") + _otc_v(p, "monitor_cost_year") * _otc_annuity(_otc_v(p, "monitor_years")))
        cost += _otc_v(p, "counselling_cost")
        cost += (1 - f) * _otc_v(p, "cost_scav_year") * e_start * (_otc_annuity(h) - pen * ptx * _otc_annuity(h - a_dx, a_dx))
        cost -= (1 - f) * pen * prev * _otc_v(p, "cost_crisis_late") * _otc_v(p, "crisis_avoided_share_late") * (1 + _OTC_R) ** -age
        out[name] = (y, q, cost, dict(pen=pen))
    return out


def otc(p):
    g = _otc_groups(p)
    tot = sum(v[0] for v in g.values())
    qaly = sum(v[0] * v[1] for v in g.values()) / tot
    cost = sum(v[0] * v[2] for v in g.values()) / tot
    return qaly, cost


OTC_BASE = {
    'clinical_incidence': _P(1.77e-05, 'published', 'US clinical incidence of OTC deficiency 1 in 56,500 (PMID 23972786, Summar 2013, Table 1; derived from ASS/ASL newborn-screening incidence times the UCDC registry share of OTC). Phenotype figure used only to anchor group penetrance, not as a genotype yield'),
    'share_nm': _P(0.24444444444444444, 'derived', '22 of 90 French OTC patients were neonatal-onset males (PMID 25958381, Brassier 2015, single center 1971-2011); share of clinically recognized OTC'),
    'share_lom': _P(0.28888888888888886, 'derived', '26 of 90 were late-onset males (21 aged 1 month-16 y, 5 adults) (PMID 25958381)'),
    'share_symf': _P(0.4666666666666667, 'derived', '42 of 90 were symptomatic heterozygous females (5 neonatal, 31 child, 6 adult) (PMID 25958381)'),
    'male_birth_fraction': _P(0.512, 'assumption', 'US male share of live births, standard demographic constant; no PMID'),
    'gnomad_male_freq': _P(3.92e-05, 'derived', 'gnomAD v4 exome, ClinVar P/LP OTC variants, sum of AF in XY samples (14 hemizygous males of about 355,000 males); database record queried 2026-10-07, no PMID. Adult cohort, attenuated alleles'),
    'gnomad_female_freq': _P(8.18e-05, 'derived', 'gnomAD v4 exome, ClinVar P/LP OTC variants, 2 x sum of AF in XX samples (about 367,000 females); database record 2026-10-07, no PMID. Cross-check: 3 females with P/LP OTC among 57,340 biobank participants (PMID 37593415, Gold 2023)'),
    'uptake': _P(0.72, 'published', '4000 of 5555 approached families consented to genomic newborn screening (72.0%) (PMID 39446378, Ziegler 2025, GUARDIAN, New York City)'),
    'sensitivity': _P(0.85, 'proxy_published', 'an OTC variant was identified in 59 of 68 clinically diagnosed patients tested (87%) (PMID 25958381); single-gene older methods, no newborn genome data; P/LP-only reporting and CNV calling uncertain'),
    'result_day': _P(34.0, 'derived', 'age in days when the result is back: collection at about 1.5 days plus mean 32.5 days enrollment-to-result in the last 1,000 GUARDIAN cases (PMID 39446378, value read from the PMC full text via a page summarizer). Rapid scenario 3.4 days (median rWGS turnaround, PMID 42637935; 3 days, PMID 34089648)'),
    'p_act': _P(0.9, 'assumption', 'probability the result is acted on (ammonia check, emergency regimen) before onset if it arrives in time'),
    'onset_le2d': _P(0.5526315789473685, 'derived', 'first admission at 2 days or less in 21 of 38 proximal-UCD neonatal-onset cases (CPS1D + OTCD pooled) (PMID 22901741, Ah Mew 2013, Table III; read via page summarizer on two fetches)'),
    'onset_3_7d': _P(0.2894736842105263, 'derived', 'first admission at 3-7 days in 11 of 38 (PMID 22901741)'),
    'onset_gt7d': _P(0.15789473684210525, 'derived', 'first admission after 7 days in 6 of 38 (PMID 22901741); mean onset 63 h in 74 OTC males (PMID 10064660, Maestri 1999)'),
    'f_known_nm': _P(0.2222222222222222, 'derived', '6 of 27 neonatal-presentation OTC patients were diagnosed antenatally after an index case and treated at birth (PMID 25958381)'),
    'f_known_other': _P(0.284, 'derived', 'diagnosis by high-risk family screening 24.7% plus prenatal testing 3.7% in 1095 UCD patients (PMID 30740724, Posset 2019); these are shares of DIAGNOSED patients from index-case families, so probably too high for genotype-first positives carrying hypomorphic alleles with no family history (a lower value scales benefit and cost up together)'),
    'mort_usual_nm': _P(0.32, 'proxy_published', 'mortality 32% in neonatal-presenting UCD hyperammonemia patients (US, 260 patients, mostly OTC) (PMID 18647279, Summar 2008); 24% in UCDC neonatal-onset (PMID 25135652); 5-year survival 86% in neonatal-onset OTC deficiency in Japan 1999-2009, i.e. mortality 14% (PMID 22167275); 74-90% in a single French center 1971-2011 (PMID 25958381)'),
    'ndi_usual_nm': _P(0.5, 'proxy_published', '47% of surviving CPS1D/OTCD neonatal-onset subjects had IQ or DQ below 70 (PMID 22901741); all but one survivor severely delayed in the older cohort (PMID 10064660)'),
    'early_effect_death': _P(0.9, 'derived', 'neonatal survival 100% (6 of 6 presymptomatic, antenatally diagnosed) vs 40% (PMID 25958381, p=0.06); discounted to 0.9 for sampling error before the causal weight'),
    'early_effect_ndi': _P(0.7, 'assumption', 'relative reduction in severe neurodevelopmental impairment with treatment started before the first coma; prenatally treated patients scored 0 on the neurological score (PMID 25958381); no controlled data'),
    'causal_weight': _P(0.5, 'assumption', 'weight on the observational early-treatment effect: antenatally diagnosed babies are family-history cases (lead-time, inherited and milder alleles, n=6, p=0.06, PMID 25958381); peak ammonia and outcome are associated (PMID 33840128) but not in every cohort (PMID 22901741) and dialysis or transplant did not change neurocognition (PMID 39299137, 38054409)'),
    'fc_death': _P(0.11, 'proxy_published', 'mortality 11% in late-onset UCD (PMID 25135652); 8 of 63 late-onset OTC patients died, 6 at their first crisis (PMID 25958381)'),
    'fc_ndi': _P(0.13, 'derived', '5 of 38 documented late-onset (1 month-16 y) OTC patients had no schooling because of severe neurodevelopmental disability (PMID 25958381)'),
    'age_first_crisis': _P(6.0, 'derived', 'mean age at diagnosis weighted over 52 childhood-onset (median 1.3 y) and 11 adolescent or adult-onset (median 28 y) late-form patients: (52x1.3+11x28)/63 about 6 y (PMID 25958381)'),
    'p_prevent_fc': _P(0.6, 'assumption', 'share of first crises averted by a known result (emergency letter, avoid fasting, valproate and catabolic triggers, ammonia testing); triggers were weaning, infection, protein load, valproate (PMID 25958381); no comparative study'),
    'p_late_crisis': _P(0.04, 'derived', 'risk of mild-to-severe hyperammonemia later in life for apparently asymptomatic females 5 of 133, median age 50 (PMID 38634223, Sen 2024)'),
    'age_late_crisis': _P(50.0, 'published', 'median age of first hyperammonemic crisis in apparently asymptomatic females 50 years (PMID 38634223)'),
    'p_prevent_late': _P(0.5, 'assumption', 'share of late-life crises averted by a known diagnosis (pregnancy monitoring PMID 40081191, avoidance of valproate and protein load)'),
    'age_dx_usual': _P(6.0, 'derived', 'usual-care diagnosis age for penetrant late forms, see age_first_crisis (PMID 25958381)'),
    'p_tx_usual': _P(0.6, 'assumption', 'share of penetrant late-onset patients on chronic scavenger therapy after diagnosis'),
    'early_start_male': _P(0.05, 'assumption', 'share of screen-detected attenuated males started on chronic scavenger at birth; no guidance for asymptomatic carriers (PMID 41108081 on Arg40Cys, Phe354Cys)'),
    'early_start_female': _P(0.0, 'assumption', 'heterozygous females: protein advice and emergency letter only; scavenger only after symptoms (PMID 25958381, 38634223)'),
    'tx_disutility': _P(0.01, 'assumption', 'annual disutility of lifelong diet and scavenger regimen (burden of drug treatment, PMID 34694515 qualitative); adults with UCD report normative HRQoL (PMID 41954389)'),
    'anxiety_qaly': _P(0.01, 'assumption', 'one-time QALY loss from a positive result in a child who stays well (parental anxiety, vulnerable-child effect); no OTC data'),
    'u_norm': _P(0.9, 'assumption', 'mean utility of a child and adult without disability; US norms about 0.85-0.92'),
    'u_ndi': _P(0.55, 'derived', 'severe mental retardation 0.59 (standard gamble) and 0.51 (time trade-off), parent preferences in 4016 US respondents; mean 0.55 (PMID 19394030, Carroll 2009)'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon, years'),
    'confirm_cost': _P(338.90, 'derived', 'confirmatory OTC sequencing CPT 81405 $301.35 plus ammonia $14.57 and quantitative amino acids $22.98 (CMS CLFS CY2026 Q2, no PMID) [web:cms-clfs-2026]; CPT assignment from a laboratory catalog. The genetics visit is NOT here: it is `counselling_cost`, charged once to every reported positive (review F18, 2026-10-16). Was an assumed $700 that also counted a visit, so the late-onset and female groups paid for the visit twice'),
    'monitor_cost_year': _P(400.0, 'assumption', 'one metabolic-clinic review with ammonia and amino acids per year in an asymptomatic child; no published unit cost'),
    'monitor_years': _P(18.0, 'assumption', 'years of pediatric metabolic follow-up of screen-detected children'),
    'counselling_cost': _P(300.0, 'assumption', 'genetic counseling visit including family counseling'),
    'cost_scav_year': _P(55600.0, 'derived', 'generic sodium phenylbutyrate POWDER (Par, NDC 49884-006-04, 0.94 g/g per openFDA; units are grams, about $13 per gram): mean Medicaid payment per prescription $4,632 x 12 assuming monthly fills (164 prescriptions, 2024 State Drug Utilization Data, before rebates, price year 2024; no PMID). Brand Buphenyl powder about $49 per gram and glycerol phenylbutyrate about $220 per unit in the same data'),
    'cost_crisis_neonatal': _P(150000.0, 'assumption', 'hospital cost of a neonatal hyperammonemic crisis with continuous renal replacement and 3-4 weeks of intensive care; anchors: median pediatric liver transplant hospital cost $150,836 (PMID 38535617), HCUP SB 163 newborn stay 31 days $55,000 (2011)'),
    'crisis_avoided_share': _P(0.7, 'assumption', 'share of the index neonatal crisis cost avoided by presymptomatic management'),
    'cost_crisis_late': _P(40000.0, 'assumption', 'hospitalization for a first late-onset hyperammonemic crisis with intensive care; anchors HCUP SB 250 pediatric stay $13,400 (2016) and intravenous scavenger'),
    'crisis_avoided_share_late': _P(1.0, 'assumption', 'an averted crisis avoids its admission'),
    'p_lt': _P(0.4, 'assumption', 'share of additional neonatal survivors who receive a liver transplant (46 of 231 UCD patients in Japan had one, PMID 34232532; 20 UK OTC transplants, PMID 38053940)'),
    'cost_lt': _P(150836.0, 'published', 'median hospital cost per pediatric liver transplant $150,836, PHIS 2010-2020, price year not stated (PMID 38535617); first-year Medicaid medical cost $211,863 (PMID 36747344)'),
}


YIELD = {  # genotype yield per birth
    'otc': (6.431546666666666e-05, 3.540666666666666e-05, 0.00015312666666666668, 'BIRTH genotype frequency of OTC (X-linked), per live birth, sexes combined = neonatal-onset hemizygous males 4.33e-06 (clinical US incidence 1 in 56,500 x 22/90, PMID 23972786 and PMID 25958381; numerator = clinically recognized neonatal-onset males, denominator = US live births, severe alleles are absent from adult gnomAD) + 0.512 x 3.92e-05 hemizygous males carrying a ClinVar P/LP variant (gnomAD v4 exome XY, about 355,000 males, global, adults) + 0.488 x 8.18e-05 heterozygous females (gnomAD v4 exome XX, about 367,000 females). Males alone 4.8e-05 per male birth (1 in 20,900), females 8.2e-05 per female birth (1 in 12,200). Low/high replace the gnomAD frequencies by 1.4e-05/4.9e-05 (Pathogenic-only) and 1.0e-04/2.0e-04 (upper, filtered variants included). The phenotype figure 1 in 56,500 (1.77e-05 per birth) is NOT the yield; it anchors penetrance.'),
    'hht': (0.00024411, 0.0001735, 0.000511, 'BIRTH-GENOTYPE frequency per person, ENG+ACVRL1+SMAD4 combined: ENG 1.001e-4 (1 in 9,988) + ACVRL1 1.303e-4 (1 in 7,675) + SMAD4 1.369e-5 (1 in 73,039) = 2.44e-4 (1 in 4,096). Numerator: ClinVar Pathogenic/Likely pathogenic variants with at least one review star present in gnomAD v4 (exome+genome, filters empty), carriers = 2 x sum(AC/AN); denominator: gnomAD v4 people (mostly adults, pooled ancestries, US/European/other); DERIVED by me from the gnomAD API on 2026-10-07. This is a carrier frequency in adults, not a measured birth incidence. Low 1.735e-4 = at least 2 stars (ENG 8.17e-5 + ACVRL1 8.23e-5 + SMAD4 9.6e-6); high 5.11e-4 = Gaetani 2026 upper bound 2.555 per 5,000 for ENG+ACVRL1 P/LP (PMID 41610956). Clinical prevalence (phenotype, not used): 1 in 5,000-8,000 (PMID 11793473, PMID 11016284).'),
    'chi': (8.42e-06, 2.08e-06, 1.4e-05, 'BIRTH genotype frequency of BIALLELIC (homozygous or compound heterozygous) inactivating ABCC8/KCNJ11 genotypes. Base 8.42e-6 = 1 in 118,800: numerator = infants with a biallelic K-ATP genotype, derived as the fraction 115/278 (K-ATP-positive among 278 persistent CHI cases) x 63/109 (biallelic among K-ATP-positive in a second UK series), denominator = 7,892,004 UK live births 2007-2016: 1/28,389 (PMID 32027664) x 115/278 K-ATP-positive x 63/109 biallelic share (PMID 23345197) = 8.42e-6; geography UK (consanguinity 8.6%, referral-lab ascertainment, persistent CHI only). Low 2.08e-6 = US-ancestry-weighted gnomAD v4 q^2 of ClinVar P/LP ABCC8+KCNJ11 variants labeled hyperinsulinism (1 in 481,000; unweighted 1.28e-6 = 1 in 781,000; ABCC8 high-confidence LoF-only floor 3.8e-7); high 1.4e-5 = Western Australia 1 in 17,394 (PMID 42396735) x 0.239. Ashkenazi founder sub-population 1 in 10,816 (PMID 21716120). Phenotype incidences (all CHI, not this yield): UK 1 in 28,389, Finland 1 in 13,500 persistent (PMID 33475139), registry text 1 in 50,000. The genotype-first (gnomAD) figure is about 6.6 times below the case-count figure and is NOT pooled with it. DOUBLE-DISCOUNT NOTE: the case-derived yield already counts infants who were affected and found by the diagnostic laboratory (Yau is a minimum), and the engine will multiply it by assay sensitivity while the function also applies penetrance 0.90, so the per-birth value is discounted for the same loss twice by roughly 10-25 percent.'),
    'pde': (1.901e-06, 1.824e-07, 1.554e-05, "BIRTH genotype frequency of biallelic ClinVar P/LP ALDH7A1 genotypes: numerator = infants with two P/LP alleles, denominator = all live births, geography = global pooled gnomAD v4 (Hardy-Weinberg, own API calculation 2026-10-07): carriers 2 x sumAF = 2.758e-3 (1 in 363), q^2 = 1.901e-6 = 1 in 525,997 (96 of 185 ClinVar P/LP variants present in gnomAD v4). Low = ClinVar Pathogenic-only 1.824e-7 (1 in 5.48 million). High = 1.554e-5 = 1 in 64,352 live births, gnomAD-derived incl. in-silico-predicted pathogenic variants (PMID 30043187, DOI 10.1002/jimd.12045), the registry's '1 in 64.4k'; East Asian 1 in 16,556 in the same paper. Clinical birth incidences, listed apart and not pooled: 1 in 396,000 (Netherlands, definite+probable) and 1 in 252,000 with possible cases (PMID 16159904); 1 in 783,000 (UK/Ireland, PMID 10519720). Reportable-by-screen yield is the ClinVar figure; US ancestry mix would raise it modestly."),
    'aadc': (1.81e-07, 5.3e-08, 7.22e-07, "BIRTH genotype frequency of biallelic ClinVar-P/LP DDC alleles: numerator = infants with two such alleles (q^2 with q = sum of per-ancestry allele frequencies; equivalently carrier frequency^2/4), denominator = all US births, geography = US weighted by 2023 births (CDC NCHS VSRR No. 35 Table 2: 3,591,328 births) over gnomAD v4 ancestry groups (own API calculation 2026-10-07) = 1 in 5.5 million; low = ClinVar Pathogenic-only 1 in 19 million; high = 7.22e-7 = 1 in 1,384,000 from Park 2023 worldwide gnomAD carrier frequency 0.17% (PMID 37286773; reported 1 in 1,374,129). Not US-specific alternatives, listed separately: Taiwan clinical 1 in 66,491 (PMID 37701332, the registry's 1 in 66.5k), Taiwan newborn screening 1 in 26,000 to 1 in 42,662 (PMID 37635029, PMID 27216367), Germany newborn screening 1 in 383,330 to 1 in 766,660 (PMID 38302374), East Asian gnomAD 1 in 65,266 (Park) or 1 in 467,000 (own ClinVar). Founder variant c.714+4A>T gnomAD East Asian allele frequency 0.00114 (51/44,866)."),
    'marfan': (0.00044158, 0.00018772, 0.001393, 'Numerator: heterozygous carriers of ClinVar Pathogenic/Likely pathogenic FBN1 variants = 2 x sum of allele frequencies over 115 variants in gnomAD v4 (exome+genome, empty filters); denominator: about 807,000 individuals (730,946 exomes + 76,189 genomes) of pooled ancestry, mostly adults; geography global/pooled, not US birth; 1 in 2,265 (all P/LP), low = Pathogenic-only 1 in 5,327, high = Choi 2025 ClinVar-based 1 in 718 (gnomAD v2.1.1, PMID 40102521). This is a genotype frequency, not the clinical prevalence (diagnosed prevalence 6.5/100,000, PMID 26631233; about 1 in 3,000-5,000 stated clinically, PMID 40102521). Strict Marfan-only ClinVar label 1 in 12,145; loss-of-function-only 1 in 9,175.'),
    'gorlin': (7.8624e-05, 3.11e-05, 0.00052, 'BIRTH-GENOTYPE frequency per live birth, combined = yield_ptch1 + yield_sufu. Base 1 in 12,718: PTCH1 5.4466e-5 (1 in 18,360, gnomAD v4 ClinVar P/LP carriers per person; DERIVED by me from the gnomAD API on 2026-10-07; adult/general-population allele frequency, not a birth cohort; the clinical Gorlin birth incidence in Manchester is 1 in 14,963, PMID 20082463) + SUFU 2.4158e-5 (1 in 41,395 gnomAD, PMID 33860896). Low 3.11e-5 = 1 in 53,716 (PTCH1 >=2-star ClinVar) + 1 in 80,000 (SUFU, Michigan-derived, PMID 42586985). High 5.2e-4 = 1 in 2,308 (PTCH1 high-confidence pLoF, uncurated) + 1 in 11,490 (SUFU pLoF excl. one low-complexity-region variant). SIOPE reports PTCH1 1 in 3,356 (PMID 33860896). Numerator = heterozygous carriers of P/LP (or pLoF) variants, denominator = persons in gnomAD v4 (about 807,000 exome+genome individuals; mixed ancestries, mostly non-Finnish European), geography = global gnomAD, not a US birth cohort. Phenotype figure (clinical GS) is a floor, not used as yield. PAIRING: in the model medulloblastoma and BCC penetrance are recomputed from the carrier frequency (population incidence / frequency), so the yield low/high ends carry different penetrance.'),
    'tp53': (0.0002235, 9.58e-05, 0.0003352, 'BIRTH genotype frequency of ClinVar 2-star P/LP TP53 variants (all variant classes pooled, includes low-penetrance alleles such as p.R181H and p.Gly334Arg): numerator 894 positives, denominator 4,000,000 simulated US births per year (= 827 of 3,700,000 in the 11-gene model), carrier frequency derived from gnomAD and ClinVar, 16 gnomAD-present variants, UI 603-1,219 per 4,000,000 (PMID 35043946; PMID 33767345). Low = 1 in 10,439 (UK Biobank, 25 carriers, adults, relatives and hematological-cancer carriers excluded) and high = 1 in 2,983 (Penn Medicine BioBank, 25 carriers) from PMID 37777824. These are model-derived and adult-biobank numbers, not an observed newborn count; no genotype-first newborn TP53 prevalence exists in the sources read (the four published genomic newborn studies pooled in PMID 42586985 reported none among 38,448 infants, but whether TP53 was on their gene lists was not verified). The southern-Brazil R337H founder allele (0.27%, 461 of 171,649 newborns, PMID 23733769) is NOT part of this US yield (about 1 in 160,000 in gnomAD v4).'),
    'rpe65': (1.5018e-06, 7.32e-07, 3.785e-06, "BIRTH genotype frequency of biallelic (two predicted-pathogenic) RPE65 alleles: numerator = infants with two such alleles (homozygous or compound heterozygous), denominator = all births, geography = global pooled gnomAD v4.1 (n = 807,162; Hardy-Weinberg) = 1 in 665,856 (PMID 40879297, DOI 10.1167/iovs.66.11.73); cross-check from gnomAD v4 ClinVar P/LP alleles q^2 = 2.10e-6 (1 in 476,166; own API calculation 2026-10-07); high = 1 in 264,196 (Admixed American subgroup, PMID 40879297); low = 7.32e-7 from LCA prevalence 1.20 per 100,000 x RPE65 share 6.1% (PMID 35098484, PMID 15024725), a floor that excludes RPE65 early-onset RD/RP. US ancestry mix would raise the pooled value; the registry's 1 in 33.3k is all-gene LCA and is not this yield"),
    "retinoblastoma": (1 / 32_335, 1 / 51_514, 1 / 11_057, "UKB+All of Us 25/808,377 (PMID 42760334); floor Michigan; high gnomAD"),
    "long_qt": (1 / 2_534, 1 / 4_350, 1 / 572, "phenotype 17/43,080 (PMID 19841298) is a lower bound; KCNQ1 ClinVar-P/LP carrier frequency 1 in 572 (gnomAD v4, ped005 inputs)"),
    "neonatal_diabetes": (4.54e-6, 3.3e-6, 6.1e-6, "45 cases in 9,920,659 Italian births (PMID 38408297), exact Poisson interval"),
    "apc": (1 / 2_721, 1 / 3_968, 1 / 2_721, "gnomAD v4 ClinVar P/LP carriers 1 in 2,721, Pathogenic-only 1 in 3,968; MyCode 1 in 2,800; clinical FAP births 1 in 8,619-13,528 (ped027 inputs)"),
    "cpvt": (1 / 13_400, 1 / 28_300, 1 / 12_245, "RYR2 ClinVar P/LP carrier frequency from gnomAD (ped035 inputs); clinical pediatric CPVT 1 in 65,000 (Australia)"),
    "glut1": (1 / 33_900, 1 / 164_000, 1 / 24_200, "2.95 per 100,000 (Lopez-Rivera Table 1 for the Scottish cohort); 4.13 in the abstract; NYC minimum 1 in 164,000 (ped058 inputs)"),
    "xlh": (1 / 25_600, 1 / 60_000, 1 / 20_000, "phenotype incidence 3.9 per 100,000 births (PMID 31068690); Norway 1 in 60,000; Japan 1 in 20,000 (ped052 inputs)"),
    "wilson": (1 / 7_026, 1 / 30_000, 1 / 2_400, "biallelic ATP7B genotype frequency 1:7,026 (UK); clinical 1:30,000; raw gnomAD 1:2,400 (ped064 inputs)"),
    "vhl": (1 / 41_400, 1 / 53_000, 1 / 27_300, "gnomAD ClinVar P/LP 1 in 41,400; East Anglia prevalence 1 in 53,000; Denmark births 1 in 27,300 (ped070 inputs)"),
    "dravet": (6 / 125_547, 1 / 40_900, 8 / 125_547, "6 of 125,547 births with a likely pathogenic de novo SCN1A missense variant (Wu 2015, PMID 26438699); UK incidence 1 in 40,900; clinical Dravet 8 of 125,547"),
    "tsc": (1 / 5_634, 1 / 6_935, 1 / 5_634, "gnomAD v4 ClinVar P/LP 1 in 5,634 (Pathogenic-only 1 in 6,935), adult cohort; clinical 1 in 5,800-6,000 (ped019 inputs)"),
    "ctx": (3.25e-6, 1.62e-6, 3.05e-5, "1 in 308,000 gnomAD 4.0 (PMID 42310195); 1 in 617,252 to 1 in 32,737 published/derived"),
}
MODELS = {"retinoblastoma": (retinoblastoma, RB_BASE, 44), "long_qt": (long_qt, LQT_BASE, 5),
          "neonatal_diabetes": (neonatal_diabetes, NDM_BASE, 99), "ctx": (ctx, CTX_BASE, 48),
          "apc": (apc, APC_BASE, 27), "cpvt": (cpvt, CPVT_BASE, 35),
          "glut1": (glut1, GLUT1_BASE, 58), "xlh": (xlh, XLH_BASE, 52),
          "wilson": (wilson, WILSON_BASE, 64), "vhl": (vhl, VHL_BASE, 70),
          "dravet": (dravet, DRAVET_BASE, 39), "tsc": (tsc, TSC_BASE, 19)}

MODELS['rpe65'] = (rpe65, RPE65_BASE, 69)

MODELS['tp53'] = (tp53, TP53_BASE, 11)

MODELS['gorlin'] = (gorlin, GORLIN_BASE, 66)

MODELS['marfan'] = (marfan, MARFAN_BASE, 17)

MODELS['aadc'] = (aadc, AADC_BASE, 93)

MODELS['pde'] = (pde, PDE_BASE, 92)

MODELS['chi'] = (chi, CHI_BASE, 86)

MODELS['hht'] = (hht, HHT_BASE, 18)

MODELS['otc'] = (otc, OTC_BASE, 91)

#: (parameter, low, high) varied one at a time around the base case
RANGES = {
    "retinoblastoma": [("penetrance", 0.02, 0.9), ("enucleation_unscreened", 0.2, 0.6), ("qaly_loss_per_enucleation", 0.0, 6.0),
                       ("death_preventable_share", 0.0, 0.8), ("surveillance_cost", 5_000.0, 300_000.0)],
    "long_qt": [("penetrance_multiplier", 0.05, 1.0), ("lifetime_multiplier", 1.0, 3.0), ("not_treated_before_event", 0.15, 0.5),
                ("adherence", 0.5, 1.0), ("qaly_loss_per_event", 12.0, 60.0), ("diagnosed_anyway", 0.0, 0.5),
                ("surveillance_cost_year", 0.0, 3_761.0)],
    "neonatal_diabetes": [("penetrance", 0.4, 0.9), ("dka_share_usual", 0.0, 0.5), ("dka_avoided_share", 0.0, 0.8),
                          ("dka_cost", 0.0, 40_000.0), ("monitoring_cost", 0.0, 20_000.0)],
    "apc": [("share_classic_polyposis", 0.0, 0.5), ("share_not_otherwise_known", 0.0, 1.0), ("crc_death_unscreened", 0.1, 0.6),
            ("colonoscopy_cost", 500.0, 6_000.0), ("n_colonoscopies", 0.0, 8.0), ("age_at_crc_diagnosis", 35.0, 49.6),
            ("colectomy_cost", 18_923.98, 34_696.85), ("colectomy_age", 19.0, 27.0), ("usual_dx_age", 30.0, 39.0)],
    "cpvt": [("penetrance_multiplier", 0.05, 1.0), ("fatal_given_event", 0.05, 0.4), ("found_only_after_event", 0.3, 1.0),
             ("therapy_rrr", 0.3, 0.95), ("qaly_loss_per_death", 10.0, 40.0), ("surveillance_cost_year", 0.0, 3_761.0),
             ("diagnosed_anyway", 0.0, 0.6)],
    "glut1": [("penetrance", 0.3, 1.0), ("years_earlier", 1.0, 8.0), ("qaly_per_year_earlier", 0.0, 0.3), ("efficacy_share", 0.0, 1.0),
              ("diet_food_extra_year", 730.0, 1_590.0), ("diet_support_year", 500.0, 15_000.0), ("avoided_cost_year", 0.0, 15_000.0)],
    "xlh": [("share_no_family_history", 0.2, 0.5), ("share_attributable", 0.0, 1.0), ("qaly_per_sds", 0.0, 1.0),
            ("therapy_cost_year", 500.0, 130_000.0), ("early_start_age", 0.0, 1.5)],
    "wilson": [("penetrance", 0.1, 1.0), ("share_prevented", 0.3, 1.0), ("zinc_cost_year", 500.0, 15_000.0), ("qaly_loss_death_or_tx", 3.0, 15.0),
               ("transplant_cost", 100_000.0, 800_000.0), ("usual_start_age", 15.0, 40.0), ("transplant_age", 9.2, 33.2)],
    "vhl": [("share_prevented", 0.0, 0.8), ("share_not_otherwise_known", 0.1, 1.0), ("surveillance_cost_year", 1_000.0, 10_000.0),
            ("morbidity_qaly_loss", 0.0, 4.0), ("age_at_death", 50.0, 70.0), ("penetrance", 0.5, 1.0)],
    "dravet": [("years_earlier", 0.5, 7.0), ("utility_gain_per_year", 0.0, 0.3), ("preventable_share", 0.0, 0.2),
               ("drug_cost_year", 1_000.0, 40_000.0), ("avoided_cost_share", 0.0, 0.5), ("penetrance", 0.5, 1.0)],
    "tsc": [("share_unrecognised", 0.1, 0.9), ("penetrance", 0.3, 0.9), ("trial_weight", 0.0, 1.0), ("qaly_per_dre_avoided", 0.5, 8.0),
            ("eeg_monitoring_cost", 3_000.0, 60_000.0), ("dre_cost_pv", 0.0, 400_000.0)],
    "ctx": [("annual_price", 20_000.0, 856_000.0), ("start_age", 0.0, 20.0), ("qaly_gain", 2.0, 12.0), ("child_mg_per_kg", 5.0, 15.0)],
}


#: Credible intervals for the probabilistic analysis (low, high). These are NOT the
#: wide ranges above, which are chosen to find break-even points: they are the
#: modeler's 95% bounds from the cited sources where one prints a range and from
#: judgment otherwise, and they are the main assumption of the PSA.
PSA_RANGES = {
    "retinoblastoma": [("penetrance", 0.25, 0.9), ("enucleation_unscreened", 0.35, 0.65), ("qaly_loss_per_enucleation", 0.5, 5.0),
                       ("death_preventable_share", 0.1, 0.7), ("surveillance_cost", 5_000.0, 40_000.0)],
    "long_qt": [("penetrance_multiplier", 0.1, 1.0), ("lifetime_multiplier", 1.0, 3.0), ("not_treated_before_event", 0.15, 0.5),
                ("adherence", 0.5, 1.0), ("qaly_loss_per_event", 12.0, 27.0), ("diagnosed_anyway", 0.0, 0.5),
                ("surveillance_cost_year", 0.0, 3_761.0)],
    "neonatal_diabetes": [("penetrance", 0.4, 0.9), ("dka_share_usual", 0.1, 0.5), ("dka_avoided_share", 0.0, 0.8),
                          ("dka_cost", 8_000.0, 40_000.0), ("monitoring_cost", 0.0, 3_000.0)],
    "dravet": [("years_earlier", 1.0, 6.0), ("utility_gain_per_year", 0.02, 0.2), ("preventable_share", 0.0, 0.1),
               ("drug_cost_year", 3_000.0, 25_000.0), ("avoided_cost_share", 0.0, 0.3), ("penetrance", 0.7, 1.0)],
    "tsc": [("share_unrecognised", 0.2, 0.8), ("penetrance", 0.33, 0.8), ("trial_weight", 0.0, 1.0), ("qaly_per_dre_avoided", 1.0, 5.0),
            ("eeg_monitoring_cost", 5_000.0, 30_000.0), ("dre_cost_pv", 50_000.0, 300_000.0)],
    "ctx": [("annual_price", 100_000.0, 856_000.0), ("start_age", 0.0, 20.0), ("qaly_gain", 2.0, 12.0), ("child_mg_per_kg", 5.0, 15.0)],
    "apc": [("share_classic_polyposis", 0.05, 0.3), ("share_not_otherwise_known", 0.1, 0.6), ("crc_death_unscreened", 0.2, 0.5),
            ("colonoscopy_cost", 1_000.0, 5_000.0), ("n_colonoscopies", 1.0, 6.0), ("age_at_crc_diagnosis", 38.0, 48.0),
            ("colectomy_cost", 18_923.98, 34_696.85), ("colectomy_age", 19.0, 27.0), ("usual_dx_age", 30.0, 39.0)],
    "cpvt": [("penetrance_multiplier", 0.1, 1.0), ("fatal_given_event", 0.05, 0.4), ("found_only_after_event", 0.5, 0.9),
             ("therapy_rrr", 0.4, 0.9), ("qaly_loss_per_death", 10.0, 30.0), ("surveillance_cost_year", 0.0, 3_761.0),
             ("diagnosed_anyway", 0.0, 0.5)],
    "glut1": [("penetrance", 0.5, 1.0), ("years_earlier", 2.0, 8.0), ("qaly_per_year_earlier", 0.02, 0.2), ("efficacy_share", 0.0, 1.0),
              ("diet_food_extra_year", 730.0, 1_590.0), ("diet_support_year", 500.0, 6_000.0), ("avoided_cost_year", 0.0, 10_000.0)],
    "xlh": [("share_no_family_history", 0.25, 0.45), ("share_attributable", 0.2, 0.8), ("qaly_per_sds", 0.1, 0.6),
            ("therapy_cost_year", 500.0, 5_000.0), ("early_start_age", 0.25, 1.0)],
    "wilson": [("penetrance", 0.15, 0.5), ("share_prevented", 0.5, 1.0), ("zinc_cost_year", 800.0, 3_000.0), ("qaly_loss_death_or_tx", 4.0, 12.0),
               ("transplant_cost", 150_000.0, 600_000.0), ("usual_start_age", 15.0, 35.0), ("transplant_age", 9.2, 33.2)],
    "vhl": [("share_prevented", 0.1, 0.7), ("share_not_otherwise_known", 0.2, 0.6), ("surveillance_cost_year", 1_500.0, 6_000.0),
            ("morbidity_qaly_loss", 0.3, 3.0), ("age_at_death", 55.0, 67.0), ("penetrance", 0.7, 0.95)],
}


RANGES['rpe65'] = [('p_u_treat', 0.5, 0.95), ('p_accept', 0.5, 0.95), ('p_ind', 0.7, 0.98), ('p_confirm', 0.85, 0.99), ('a_s', 1.25, 3.0), ('a_u', 3.27, 19.5), ('k_vf_loss', 0.0, 0.203), ('w_vf', 0.0, 1.0), ('d_child', 0.0, 0.1), ('q_treat_all', 1.3, 9.5), ('harm_early', 0.0, 0.3), ('ae_qaly_loss', 0.02, 0.5), ('anxiety_qaly_loss', 0.0, 0.02), ('price_drug', 510000.0, 1000000.0), ('c_admin', 4535.0, 60000.0), ('c_workup', 0.0, 6000.0), ('c_ae', 2000.0, 40000.0), ('s_med_pv', 5000.0, 89000.0)]
PSA_RANGES['rpe65'] = [('p_u_treat', 0.55, 0.92), ('p_accept', 0.65, 0.95), ('p_ind', 0.78, 0.97), ('p_confirm', 0.88, 0.99), ('a_s', 1.25, 2.5), ('a_u', 3.5, 12.0), ('k_vf_loss', 0.02, 0.12), ('w_vf', 0.0, 0.6), ('d_child', 0.0, 0.06), ('q_treat_all', 2.1, 7.5), ('harm_early', 0.0, 0.15), ('ae_qaly_loss', 0.03, 0.3), ('anxiety_qaly_loss', 0.0, 0.01), ('price_drug', 700000.0, 900000.0), ('c_admin', 8000.0, 45000.0), ('c_workup', 500.0, 4500.0), ('c_ae', 3000.0, 25000.0), ('s_med_pv', 10000.0, 80000.0)]

RANGES['tp53'] = [('usual_care_known', 0.05, 0.42), ('uptake_child', 0.45, 0.95), ('uptake_adult', 0.25, 0.8), ('p_child_cancer', 0.03, 0.155), ('utility_survivor', 0.6, 0.85), ('future_cancer_life_factor', 0.5, 1.0), ('p_adult_cancer', 0.25, 0.9), ('case_fatality_adult_usual', 0.3, 0.6), ('rrr_adult', 0.3, 0.72), ('age_adult_cancer_death', 35, 65), ('years_lost_adult_cancer_death', 12, 40), ('age_child_cancer_dx', 1, 8), ('age_adult_cancer_dx', 25, 55), ('horizon_age', 70, 90), ('surv_cost_0_17', 1140, 6000), ('surv_cost_18_30', 1733, 6000), ('surv_cost_31_plus', 1158, 5000), ('fp_rate_year', 0.05, 0.2), ('fp_workup_cost', 300, 5000), ('confirm_test_cost', 329.51, 800), ('parent_test_cost', 308, 700), ('counselling_cost', 150, 1000), ('stage_shift', 0.25, 1.0), ('tx_early_child', 35936, 143745), ('tx_late_child', 74840, 299360), ('tx_early_adult', 23105, 92418), ('tx_late_adult', 60184, 240738), ('overdx_ratio', 0.0, 0.31), ('result_anxiety_qaly', 0.0, 0.1), ('surveillance_disutility_year', 0.0, 0.02), ('birth_yield', 9.58e-05, 0.0003352), ('test_cost_per_newborn', 1, 55), ('panel_cost_share_to_tp53', 0.0, 1.0), ('adv_share_child', 0.45, 0.7), ('surv_gain_localized', 0.2, 0.45), ('age_child_cancer_death', 3, 10), ('years_lost_child_cancer_death', 65, 77), ('adult_solid_share', 0.4, 0.8), ('adult_effect_retained', 0.15, 0.8), ('early_share_adult_usual', 0.3, 0.7)]
PSA_RANGES['tp53'] = [('usual_care_known', 0.1, 0.35), ('uptake_child', 0.5, 0.85), ('uptake_adult', 0.3, 0.7), ('p_child_cancer', 0.04, 0.13), ('utility_survivor', 0.7, 0.82), ('future_cancer_life_factor', 0.6, 0.95), ('p_adult_cancer', 0.3, 0.7), ('case_fatality_adult_usual', 0.35, 0.55), ('rrr_adult', 0.4, 0.69), ('age_adult_cancer_death', 42, 58), ('years_lost_adult_cancer_death', 18, 35), ('age_child_cancer_dx', 2, 5), ('age_adult_cancer_dx', 32, 48), ('horizon_age', 75, 85), ('surv_cost_0_17', 1800, 4000), ('surv_cost_18_30', 2500, 5200), ('surv_cost_31_plus', 1800, 3500), ('fp_rate_year', 0.08, 0.16), ('fp_workup_cost', 600, 3000), ('confirm_test_cost', 329.51, 700), ('parent_test_cost', 308, 600), ('counselling_cost', 200, 700), ('stage_shift', 0.35, 0.8), ('tx_early_child', 50000, 110000), ('tx_late_child', 100000, 220000), ('tx_early_adult', 32000, 70000), ('tx_late_adult', 85000, 180000), ('overdx_ratio', 0.05, 0.25), ('result_anxiety_qaly', 0.005, 0.05), ('surveillance_disutility_year', 0.001, 0.012), ('birth_yield', 0.00015, 0.000305), ('test_cost_per_newborn', 2, 30), ('panel_cost_share_to_tp53', 0.0, 0.1), ('adv_share_child', 0.55, 0.68), ('surv_gain_localized', 0.3, 0.4), ('age_child_cancer_death', 4, 7), ('years_lost_child_cancer_death', 70, 76), ('adult_solid_share', 0.5, 0.65), ('adult_effect_retained', 0.2, 0.6), ('early_share_adult_usual', 0.4, 0.6)]

RANGES['gorlin'] = [('yield_ptch1', 1.86e-05, 0.000433), ('yield_sufu', 1.25e-05, 8.7e-05), ('mb_incidence_sufu_per_birth', 1e-06, 3.5e-06), ('p_mb_sufu_family', 0.06, 0.33), ('mb_incidence_ptch1_per_birth', 3e-07, 3e-06), ('p_mb_ptch1_family', 0.0037, 0.05), ('clin_incidence_ptch1', 2e-05, 9e-05), ('p_bcc_ptch1_clinical', 0.5, 0.9), ('p_bcc_sufu', 0.13, 0.41), ('p_mplus_sufu', 0.0, 0.3), ('os_gap_localised_vs_metastatic', 0.1, 0.4), ('shift_to_localised', 0.0, 1.0), ('p_rt_avoidable_per_mb', 0.0, 0.25), ('qaly_loss_rt_exposure', 0.5, 6.0), ('qaly_loss_mb_death', 20.0, 32.0), ('mb_survivor_disutility', 0.14, 0.237), ('morbidity_reduction_earlier_detection', 0.0, 0.25), ('bcc_disutility_per_year', 0.005, 0.1), ('bcc_early_effect', 0.0, 0.4), ('bcc_count_ptch1', 8.0, 207.0), ('bcc_count_sufu', 1.0, 17.5), ('cost_per_bcc', 463.0, 2085.0), ('derm_visit_cost', 75.0, 300.0), ('mri_count', 12.0, 17.0), ('p_sedation', 0.3, 1.0), ('mri_cost_sedated', 775.0, 2500.0), ('mri_cost_unsedated', 240.0, 800.0), ('cost_late_minus_early', 20000.0, 150000.0), ('counselling_cost', 200.0, 1500.0), ('jaw_qaly_gain', 0.0, 0.05), ('dental_cost_per_year', 75.0, 300.0), ('uptake', 0.5, 0.9), ('sens_short_variant', 0.8, 0.97)]
PSA_RANGES['gorlin'] = [('yield_ptch1', 2.5e-05, 0.0002), ('yield_sufu', 1.5e-05, 6e-05), ('mb_incidence_sufu_per_birth', 1.2e-06, 2.6e-06), ('p_mb_sufu_family', 0.07, 0.25), ('mb_incidence_ptch1_per_birth', 5e-07, 2e-06), ('p_mb_ptch1_family', 0.004, 0.025), ('clin_incidence_ptch1', 3e-05, 7e-05), ('p_bcc_ptch1_clinical', 0.65, 0.88), ('p_bcc_sufu', 0.15, 0.4), ('p_mplus_sufu', 0.03, 0.2), ('os_gap_localised_vs_metastatic', 0.12, 0.35), ('shift_to_localised', 0.1, 0.9), ('p_rt_avoidable_per_mb', 0.01, 0.15), ('qaly_loss_rt_exposure', 0.8, 4.5), ('qaly_loss_mb_death', 22.0, 31.0), ('mb_survivor_disutility', 0.14, 0.237), ('morbidity_reduction_earlier_detection', 0.0, 0.15), ('bcc_disutility_per_year', 0.01, 0.07), ('bcc_early_effect', 0.02, 0.3), ('bcc_count_ptch1', 8.0, 100.0), ('bcc_count_sufu', 1.0, 12.0), ('cost_per_bcc', 463.0, 2085.0), ('derm_visit_cost', 90.0, 250.0), ('mri_count', 12.0, 16.0), ('p_sedation', 0.35, 0.95), ('mri_cost_sedated', 775.0, 1800.0), ('mri_cost_unsedated', 240.0, 600.0), ('cost_late_minus_early', 30000.0, 130000.0), ('counselling_cost', 250.0, 1000.0), ('jaw_qaly_gain', 0.0, 0.03), ('dental_cost_per_year', 90.0, 250.0), ('uptake', 0.55, 0.85), ('sens_short_variant', 0.82, 0.96)]

RANGES['marfan'] = [('manifest_fraction', 0.15, 0.6), ('dissection_prediagnosis', 0.05, 0.2), ('residual_dissection', 0.06, 0.5), ('adherence', 0.4, 1.0), ('ppv', 0.6, 1.0), ('case_fatality', 0.195, 0.5), ('elective_mortality', 0.02, 0.08), ('event_age', 35.0, 50.0), ('utility_baseline', 0.72, 1.0), ('post_dissection_decrement', 0.0, 0.15), ('screening_qaly_harm', 0.0, 0.05), ('visits_per_year', 0.33, 1.0), ('echo_cost', 66.89, 690.55), ('clinic_visit_cost', 0.0, 300.0), ('drug_cost_year', 10.0, 600.0), ('counselling_cost', 300.0, 4000.0), ('cost_emergency', 60000.0, 150000.0), ('cost_elective', 40000.0, 100000.0), ('usual_dx_age', 5.0, 30.0)]
PSA_RANGES['marfan'] = [('manifest_fraction', 0.25, 0.5), ('dissection_prediagnosis', 0.07, 0.15), ('residual_dissection', 0.1, 0.4), ('adherence', 0.5, 0.85), ('ppv', 0.95, 1.0), ('case_fatality', 0.2, 0.4), ('elective_mortality', 0.02, 0.07), ('event_age', 38.0, 48.0), ('utility_baseline', 0.78, 0.95), ('post_dissection_decrement', 0.01, 0.1), ('screening_qaly_harm', 0.0, 0.02), ('visits_per_year', 0.5, 1.0), ('echo_cost', 100.0, 350.0), ('clinic_visit_cost', 50.0, 250.0), ('drug_cost_year', 20.0, 300.0), ('counselling_cost', 500.0, 3000.0), ('cost_emergency', 70000.0, 120000.0), ('cost_elective', 45000.0, 80000.0), ('usual_dx_age', 10.0, 25.0)]

RANGES['aadc'] = [('p_confirm', 0.7, 0.99), ('p_ind', 0.55, 0.95), ('p_accept', 0.6, 0.95), ('p_dx', 0.25, 0.9), ('a_s', 1.33, 2.5), ('a_u', 2.0, 6.0), ('h_u', 0.03, 0.1), ('h_t', 0.01, 0.03), ('u_bsc', -0.356, -0.13), ('u_treat', 0.5, 0.68), ('u_cap', 0.73, 0.85), ('w_uk', 0.0, 1.0), ('k_age', 0.0, 0.15), ('lag', 0.25, 1.5), ('w_care', 0.0, 1.0), ('ae_qaly_loss', 0.0, 0.1), ('anxiety_qaly_loss', 0.0, 0.02), ('price_drug', 2500000.0, 4500000.0), ('c_admin', 50000.0, 250000.0), ('c_ae', 5000.0, 60000.0), ('c_bsc_year', 8700.0, 49000.0), ('f_c_treat', 0.3, 1.0), ('c_workup', 2000.0, 15000.0), ('c_odyssey', 0.0, 50000.0)]
PSA_RANGES['aadc'] = [('p_confirm', 0.8, 0.97), ('p_ind', 0.65, 0.92), ('p_accept', 0.65, 0.92), ('p_dx', 0.35, 0.75), ('a_s', 1.33, 2.0), ('a_u', 2.5, 5.5), ('h_u', 0.03, 0.08), ('h_t', 0.01, 0.025), ('u_bsc', -0.33, -0.13), ('u_treat', 0.52, 0.67), ('u_cap', 0.75, 0.82), ('w_uk', 0.0, 1.0), ('k_age', 0.0, 0.1), ('lag', 0.25, 1.0), ('ae_qaly_loss', 0.0, 0.05), ('anxiety_qaly_loss', 0.0, 0.01), ('price_drug', 3000000.0, 4100000.0), ('c_admin', 80000.0, 180000.0), ('c_ae', 5000.0, 30000.0), ('c_bsc_year', 12000.0, 40000.0), ('f_c_treat', 0.4, 0.8), ('c_workup', 3000.0, 10000.0), ('c_odyssey', 3000.0, 30000.0)]

RANGES['pde'] = [('disc', 0.0, 0.05), ('horizon', 60, 90), ('pen', 0.16, 1.0), ('f_fast', 0.25, 0.85), ('f_mid', 0.05, 0.4), ('p_lrt_u', 0.4, 0.9), ('p_adh_s', 0.5, 1.0), ('d_early', 1.7, 42.0), ('w_causal', 0.1, 1.0), ('d_mid', 0.0, 8.0), ('iq0', 68.0, 78.0), ('sd_iq', 14.0, 22.0), ('dw_scale', 1.0, 5.0), ('seiz_disutil', 0.1, 0.9), ('delay_slow', 0.2, 1.5), ('delay_mid', 0.02, 0.3), ('p_death_pre_dx', 0.0, 0.05), ('u_life', 0.6, 0.9), ('p_treat_nonpen', 0.0, 1.0), ('diet_disutil', 0.0, 0.06), ('years_lrt', 3, 18), ('anx_qaly', 0.0, 0.03), ('p_panel_usual', 0.4, 1.0), ('c_pyr_year', 30.0, 600.0), ('a_screen', 0.02, 0.15), ('a_slow_dx', 0.5, 2.0), ('a_mid_dx', 0.05, 0.4), ('c_formula_year', 1500.0, 20000.0), ('c_arg_year', 100.0, 2000.0), ('c_dietitian_year', 200.0, 2400.0), ('hosp_ep_slow', 0.0, 3.0), ('c_hosp_ep', 5000.0, 100000.0), ('c_id_direct_pv', 120000.0, 300000.0), ('share_nonedu', 0.1, 0.8)]
PSA_RANGES['pde'] = [('pen', 0.45, 1.0), ('f_fast', 0.3, 0.8), ('f_mid', 0.05, 0.3), ('p_lrt_u', 0.5, 0.85), ('p_adh_s', 0.6, 0.98), ('d_early', 5.0, 38.0), ('w_causal', 0.2, 0.9), ('d_mid', 0.0, 5.0), ('iq0', 70.0, 77.0), ('sd_iq', 16.0, 21.0), ('dw_scale', 1.0, 3.5), ('seiz_disutil', 0.1, 0.6), ('delay_slow', 0.2, 1.2), ('delay_mid', 0.02, 0.2), ('p_death_pre_dx', 0.0, 0.03), ('p_treat_nonpen', 0.1, 0.9), ('diet_disutil', 0.0, 0.04), ('years_lrt', 4, 14), ('anx_qaly', 0.0, 0.02), ('p_panel_usual', 0.5, 1.0), ('c_pyr_year', 50.0, 400.0), ('a_screen', 0.02, 0.1), ('c_formula_year', 2000.0, 12000.0), ('c_arg_year', 200.0, 1500.0), ('c_dietitian_year', 300.0, 1500.0), ('hosp_ep_slow', 0.0, 2.0), ('c_hosp_ep', 8000.0, 40000.0), ('c_id_direct_pv', 120000.0, 260000.0), ('share_nonedu', 0.15, 0.7)]

RANGES['chi'] = [('median_days_expert_care', 0.5, 11.0), ('result_return_day', 3.0, 38.0), ('delay_saturation_days', 14.0, 60.0), ('p_onset_after_return', 0.0, 0.15), ('penetrance', 0.7, 1.0), ('p_confirm', 0.7, 0.98), ('p_act', 0.5, 0.95), ('rd_ndi', 0.0, 0.33), ('w_causal', 0.1, 0.7), ('sev_share', 0.3, 0.7), ('dec_severe', 0.3, 0.62), ('dec_mild', 0.05, 0.42), ('anxiety_qaly_loss', 0.0, 0.01), ('p_subtotal_avoided', 0.0, 0.1), ('dec_diabetes', 0.02, 0.15), ('c_counsel', 200.0, 800.0), ('c_early_action', 0.0, 25000.0), ('c_ndi_pv', 50000.0, 400000.0), ('c_surgery', 50000.0, 250000.0), ('c_dm_year', 3000.0, 20000.0)]
PSA_RANGES['chi'] = [('median_days_expert_care', 1.5, 9.0), ('result_return_day', 5.0, 30.0), ('delay_saturation_days', 20.0, 45.0), ('p_onset_after_return', 0.005, 0.1), ('penetrance', 0.75, 0.99), ('p_confirm', 0.78, 0.97), ('p_act', 0.6, 0.92), ('rd_ndi', 0.1, 0.33), ('w_causal', 0.15, 0.65), ('sev_share', 0.35, 0.65), ('dec_severe', 0.35, 0.6), ('dec_mild', 0.08, 0.3), ('anxiety_qaly_loss', 0.0, 0.006), ('dec_diabetes', 0.03, 0.1), ('c_counsel', 250.0, 650.0), ('c_early_action', 1000.0, 15000.0), ('c_ndi_pv', 80000.0, 300000.0), ('c_surgery', 70000.0, 200000.0), ('c_dm_year', 4000.0, 15000.0)]

RANGES['hht'] = [('yield_eng', 6e-05, 0.000176), ('yield_acvrl1', 7e-05, 0.0002), ('yield_smad4', 5e-06, 3e-05), ('penetrance_clinical', 0.5, 0.97), ('share_diagnosed_usual_care', 0.35, 0.95), ('age_dx_usual_care', 25.0, 45.0), ('age_first_symptom', 10.0, 20.0), ('severity_undiagnosed', 0.2, 1.0), ('p_pavm_eng', 0.35, 0.75), ('p_pavm_acvrl1', 0.08, 0.3), ('p_pavm_smad4', 0.2, 0.7), ('share_pavm_treatable', 0.5, 0.9), ('p_event_untreated_pavm', 0.1, 0.35), ('p_event_before_dx_pavm', 0.2, 0.85), ('eff_embolization', 0.3, 0.9), ('age_event_pavm', 30.0, 55.0), ('years_after_event_pavm', 20.0, 45.0), ('p_death_pavm_event', 0.02, 0.15), ('loss_per_year_pavm_survivor', 0.12, 0.45), ('u_baseline_adult', 0.75, 0.9), ('p_bavm_eng', 0.09, 0.26), ('p_bavm_acvrl1', 0.01, 0.07), ('p_bavm_smad4', 0.0, 0.12), ('p_ich_untreated', 0.1, 0.4), ('p_ich_before_dx', 0.3, 0.8), ('p_treat_bavm', 0.25, 0.8), ('eff_bavm_treatment', 0.1, 0.9), ('age_ich', 8.0, 30.0), ('years_after_ich', 40.0, 70.0), ('p_death_ich', 0.04, 0.3), ('p_severe_ich', 0.25, 0.6), ('loss_per_year_severe_ich', 0.35, 0.7), ('loss_per_year_other_ich', 0.0, 0.2), ('cost_event_pavm', 50000.0, 250000.0), ('cost_event_ich', 80000.0, 400000.0), ('cost_ttce', 400.0, 1800.0), ('n_ttce', 3.0, 10.0), ('n_ttce_usual_care', 0.0, 3.0), ('mean_age_screens', 8.0, 20.0), ('cost_chest_ct', 100.0, 900.0), ('ct_false_positive_per_carrier', 0.1, 0.8), ('ct_per_pavm', 1.5, 5.0), ('mean_age_ct', 6.0, 20.0), ('cost_brain_mri', 300.0, 2500.0), ('n_brain_mri', 1.0, 4.0), ('n_brain_mri_usual_care', 0.0, 2.0), ('p_sedation_mri', 0.2, 0.9), ('cost_sedation', 300.0, 2500.0), ('mean_age_mri', 1.0, 12.0), ('cost_pavm_embolization', 12000.0, 45000.0), ('embol_sessions', 1.0, 2.0), ('mean_age_embolization', 6.0, 28.0), ('cost_bavm_treatment', 20000.0, 150000.0), ('mean_age_bavm_treatment', 3.0, 18.0), ('p_worsening_bavm_treatment', 0.03, 0.2), ('qaly_loss_bavm_worsening', 1.0, 6.0), ('cost_annual_visit', 150.0, 900.0), ('child_follow_years', 10.0, 18.0), ('adult_visit_per_year', 0.2, 1.0), ('cost_confirmation_counselling', 300.0, 1500.0), ('util_decrement_hht', 0.06, 0.16), ('share_recoverable_early_mgmt', 0.0, 0.3), ('cost_early_mgmt_shift', 0.0, 20000.0), ('harm_qaly_per_child_ct', 0.0005, 0.01), ('harm_qaly_per_sedated_mri', 0.0, 0.003), ('harm_qaly_result_anxiety', 0.0, 0.05), ('harm_qaly_embolization', 0.002, 0.04), ('uptake', 0.5, 0.95), ('sens_short_variant', 0.8, 0.96)]
PSA_RANGES['hht'] = [('yield_eng', 7.5e-05, 0.00014), ('yield_acvrl1', 9e-05, 0.00017), ('yield_smad4', 8e-06, 2e-05), ('penetrance_clinical', 0.7, 0.96), ('share_diagnosed_usual_care', 0.45, 0.85), ('age_dx_usual_care', 30.0, 42.0), ('age_first_symptom', 12.0, 18.0), ('severity_undiagnosed', 0.3, 0.9), ('p_pavm_eng', 0.45, 0.7), ('p_pavm_acvrl1', 0.1, 0.22), ('p_pavm_smad4', 0.3, 0.62), ('share_pavm_treatable', 0.6, 0.85), ('p_event_untreated_pavm', 0.13, 0.28), ('p_event_before_dx_pavm', 0.3, 0.7), ('eff_embolization', 0.4, 0.8), ('age_event_pavm', 35.0, 52.0), ('years_after_event_pavm', 25.0, 40.0), ('p_death_pavm_event', 0.03, 0.12), ('loss_per_year_pavm_survivor', 0.17, 0.38), ('u_baseline_adult', 0.8, 0.88), ('p_bavm_eng', 0.11, 0.22), ('p_bavm_acvrl1', 0.02, 0.06), ('p_bavm_smad4', 0.01, 0.1), ('p_ich_untreated', 0.15, 0.35), ('p_ich_before_dx', 0.4, 0.7), ('p_treat_bavm', 0.3, 0.7), ('eff_bavm_treatment', 0.3, 0.8), ('age_ich', 12.0, 26.0), ('years_after_ich', 50.0, 68.0), ('p_death_ich', 0.05, 0.22), ('p_severe_ich', 0.3, 0.55), ('loss_per_year_severe_ich', 0.4, 0.6), ('loss_per_year_other_ich', 0.03, 0.17), ('cost_event_pavm', 70000.0, 200000.0), ('cost_event_ich', 100000.0, 320000.0), ('cost_ttce', 500.0, 1200.0), ('n_ttce', 4.0, 8.0), ('n_ttce_usual_care', 0.0, 2.0), ('mean_age_screens', 10.0, 16.0), ('cost_chest_ct', 120.0, 500.0), ('ct_false_positive_per_carrier', 0.15, 0.6), ('ct_per_pavm', 1.8, 4.0), ('mean_age_ct', 8.0, 16.0), ('cost_brain_mri', 350.0, 1500.0), ('n_brain_mri', 1.0, 3.0), ('n_brain_mri_usual_care', 0.0, 2.0), ('p_sedation_mri', 0.3, 0.7), ('cost_sedation', 450.0, 1800.0), ('mean_age_mri', 2.0, 10.0), ('cost_pavm_embolization', 15000.0, 32000.0), ('embol_sessions', 1.1, 1.7), ('mean_age_embolization', 9.0, 22.0), ('cost_bavm_treatment', 30000.0, 110000.0), ('mean_age_bavm_treatment', 5.0, 14.0), ('p_worsening_bavm_treatment', 0.05, 0.15), ('qaly_loss_bavm_worsening', 1.5, 5.0), ('cost_annual_visit', 180.0, 500.0), ('child_follow_years', 12.0, 18.0), ('adult_visit_per_year', 0.3, 0.8), ('cost_confirmation_counselling', 400.0, 1000.0), ('util_decrement_hht', 0.08, 0.14), ('share_recoverable_early_mgmt', 0.0, 0.2), ('cost_early_mgmt_shift', 500.0, 12000.0), ('harm_qaly_per_child_ct', 0.001, 0.006), ('harm_qaly_per_sedated_mri', 0.0, 0.002), ('harm_qaly_result_anxiety', 0.0, 0.03), ('harm_qaly_embolization', 0.004, 0.025), ('uptake', 0.6, 0.9), ('sens_short_variant', 0.84, 0.95)]

RANGES['otc'] = [('clinical_incidence', 1.12e-05, 2.86e-05), ('share_nm', 0.1, 0.35), ('share_lom', 0.15, 0.45), ('share_symf', 0.3, 0.6), ('gnomad_male_freq', 1.4e-05, 0.0001), ('gnomad_female_freq', 4.9e-05, 0.0002), ('uptake', 0.5, 0.9), ('sensitivity', 0.6, 0.97), ('result_day', 3.0, 60.0), ('p_act', 0.5, 1.0), ('onset_le2d', 0.35, 0.7), ('onset_3_7d', 0.15, 0.45), ('onset_gt7d', 0.05, 0.3), ('f_known_nm', 0.05, 0.45), ('f_known_other', 0.1, 0.5), ('mort_usual_nm', 0.14, 0.9), ('ndi_usual_nm', 0.3, 0.8), ('early_effect_death', 0.2, 1.0), ('early_effect_ndi', 0.2, 0.95), ('causal_weight', 0.1, 1.0), ('fc_death', 0.03, 0.25), ('fc_ndi', 0.05, 0.3), ('age_first_crisis', 1.3, 28.0), ('p_prevent_fc', 0.2, 0.9), ('p_late_crisis', 0.01, 0.1), ('age_late_crisis', 30.0, 65.0), ('p_prevent_late', 0.1, 0.9), ('age_dx_usual', 1.3, 28.0), ('p_tx_usual', 0.3, 0.9), ('early_start_male', 0.0, 0.5), ('early_start_female', 0.0, 0.2), ('tx_disutility', 0.0, 0.05), ('anxiety_qaly', 0.0, 0.05), ('u_norm', 0.85, 0.95), ('u_ndi', 0.35, 0.7), ('confirm_cost', 301.35, 1340.0), ('monitor_cost_year', 150.0, 1500.0), ('monitor_years', 5.0, 18.0), ('counselling_cost', 100.0, 800.0), ('cost_scav_year', 15000.0, 400000.0), ('cost_crisis_neonatal', 55000.0, 500000.0), ('crisis_avoided_share', 0.3, 1.0), ('cost_crisis_late', 13400.0, 150000.0), ('p_lt', 0.1, 0.7), ('cost_lt', 100000.0, 512124.0)]
PSA_RANGES['otc'] = [('clinical_incidence', 1.3e-05, 2.3e-05), ('share_nm', 0.15, 0.3), ('share_lom', 0.2, 0.38), ('share_symf', 0.38, 0.55), ('gnomad_male_freq', 2.5e-05, 6e-05), ('gnomad_female_freq', 5.5e-05, 0.00012), ('uptake', 0.6, 0.85), ('sensitivity', 0.75, 0.95), ('result_day', 14.0, 49.5), ('p_act', 0.7, 1.0), ('onset_le2d', 0.45, 0.62), ('onset_3_7d', 0.2, 0.38), ('onset_gt7d', 0.1, 0.22), ('f_known_nm', 0.1, 0.35), ('f_known_other', 0.18, 0.4), ('mort_usual_nm', 0.14, 0.6), ('ndi_usual_nm', 0.4, 0.6), ('early_effect_death', 0.4, 0.95), ('early_effect_ndi', 0.4, 0.85), ('causal_weight', 0.25, 0.85), ('fc_death', 0.06, 0.18), ('fc_ndi', 0.08, 0.2), ('age_first_crisis', 2.0, 12.0), ('p_prevent_fc', 0.35, 0.8), ('p_late_crisis', 0.02, 0.07), ('age_late_crisis', 40.0, 60.0), ('p_prevent_late', 0.25, 0.75), ('age_dx_usual', 2.0, 12.0), ('p_tx_usual', 0.4, 0.8), ('early_start_male', 0.0, 0.15), ('early_start_female', 0.0, 0.05), ('tx_disutility', 0.0, 0.03), ('anxiety_qaly', 0.0, 0.03), ('u_norm', 0.87, 0.93), ('u_ndi', 0.45, 0.65), ('confirm_cost', 320.0, 840.0), ('monitor_cost_year', 250.0, 800.0), ('monitor_years', 8.0, 18.0), ('counselling_cost', 150.0, 500.0), ('cost_scav_year', 30000.0, 150000.0), ('cost_crisis_neonatal', 80000.0, 300000.0), ('crisis_avoided_share', 0.4, 0.9), ('cost_crisis_late', 20000.0, 80000.0), ('p_lt', 0.2, 0.6), ('cost_lt', 120000.0, 300000.0)]


# ── GAP CLOSURE (2026-10-05): sourced replacements for assumption-tier parameters ──
#: Each replacement records what it replaced. Tiers: published (printed for this condition), proxy_published (measured in an
#: analogous condition or state), derived (arithmetic on printed numbers), assumption (kept, with a reasoned range).
REPLACED: dict[str, dict[str, dict]] = {}


def _replace(model: str, base: dict, name: str, value, tier: str, basis: str, psa: tuple | None = None):
    old = base[name]
    REPLACED.setdefault(model, {})[name] = {"was": old["value"], "was_tier": old["tier"], "now": value, "tier": tier}
    base[name] = _P(value, tier, basis)
    if psa is not None:
        rng = PSA_RANGES.setdefault(model, [])
        rng[:] = [r for r in rng if r[0] != name] + [(name, psa[0], psa[1])]


def _apply_gap_closure():
    r = _replace
    # long QT
    r("long_qt", LQT_BASE, "penetrance_multiplier", 0.267, "derived", "cumulative arrest or sudden death 4% (normal QTc) vs 15% (prolonged QTc) in carriers (Goldenberg 2011, PMID 21185501)", (0.2, 0.5))
    r("long_qt", LQT_BASE, "adherence", 0.57, "published", "adequate beta-blocker adherence 57% in children (Kendall 2025, PMID 41140029); 49% adequate in adults on prescription (PMID 27516460)", (0.40, 0.84))
    r("long_qt", LQT_BASE, "diagnosed_anyway", 0.42, "proxy_published", "42% of pediatric cases were found by cascade screening in a tertiary cohort (Lippert 2025, PMID 40599130), an upper bound for unselected carriers", (0.2, 0.42))
    r("long_qt", LQT_BASE, "qaly_loss_per_event", 11.0, "derived", "registry case fatality 15-38% of events (Hobbs 2006, PMID 16968849) times the discounted loss of a death in youth; range 4.4-27", (4.4, 27.0))
    r("long_qt", LQT_BASE, "lifetime_multiplier", 1.0, "derived", "15% arrest or sudden death by age 40 in prolonged-QTc carriers, about equal to the childhood risk used (Goldenberg 2011, PMID 21185501)", (0.9, 2.0))
    r("long_qt", LQT_BASE, "beta_blocker_rrr", 0.53, "published", "53% reduction in arrest or sudden death with beta-blockers in children (Goldenberg 2008, PMID 18427136); a registry association, not a screening effect", None)
    # CPVT
    r("cpvt", CPVT_BASE, "penetrance_multiplier", 0.3, "derived", "childhood-diagnosis rate 1 in 65,000 against a gnomAD carrier frequency of 1 in 13,375, bracketing 0.12-0.76 (Fitzgerald 2025, PMID 40562455)", (0.12, 0.76))
    r("cpvt", CPVT_BASE, "therapy_rrr", 0.82, "derived", "hazard ratio 5.54 for fatal or near-fatal events without beta-blockers, a reduction of 1 - 1/5.54 = 82%; 8-year cardiac events 27% vs 58% with and without, a reduction of 53% (Hayashi 2009, PMID 19398665)", (0.14, 0.96))
    r("cpvt", CPVT_BASE, "adherence", 0.49, "proxy_published", "49% adequate beta-blocker adherence, measured in long QT (Waddell-Smith 2016, PMID 27516460); no CPVT-specific rate", (0.40, 0.84))
    r("cpvt", CPVT_BASE, "diagnosed_anyway", 0.19, "proxy_published", "19% of diagnosed children were found by presymptomatic family screening, 43 of 226 (Roston 2015, PMID 25713214)", (0.125, 0.30))
    r("cpvt", CPVT_BASE, "found_only_after_event", 0.81, "derived", "1 minus the 19% found by presymptomatic family screening (Roston 2015, PMID 25713214)", (0.5, 0.9))
    r("cpvt", CPVT_BASE, "fatal_given_event", 0.09, "derived", "4 deaths among 44 cardiac events in 133 treated children (Kallas 2021, PMID 34333088)", (0.05, 0.15))
    # CTX
    r("ctx", CTX_BASE, "qaly_gain", 3.4, "derived", "EDSS-banded EQ-5D 0.906 (EDSS 0) to 0.503 (EDSS 6-6.5) from the UK MS register (Heather 2023, PMID 37324245) applied to the share who stabilize when treated early (100% vs 50-58%, Stelten 2019, PMID 30530799); the size of the disability drop is assumed", (0.8, 6.0))
    # GLUT1
    r("glut1", GLUT1_BASE, "penetrance", 0.87, "derived", "13 of 15 SLC2A1 carriers affected (Mullen 2010, PMID 20574033)", (0.7, 1.0))
    r("glut1", GLUT1_BASE, "qaly_per_year_earlier", 0.12, "proxy_published", "seizure-state utility differences in epileptic encephalopathy vignettes (Lo 2021, PMID 34774333), measured in Dravet and Lennox-Gastaut", (0.04, 0.30))
    r("glut1", GLUT1_BASE, "efficacy_share", 0.25, "assumption", "no early-versus-late comparison exists (age at diet start did not correlate with seizure control, Klepper 2026, PMID 41830506); halved from 0.5 as a judgment", (0.0, 0.5))
    r("glut1", GLUT1_BASE, "diet_support_year", 4_640.0, "proxy_published", "Dutch ketogenic-diet program cost about 5,740 a year in total (Wijnen 2017, PMID 28364726; EUR, price year not stated) less the 1,100 food term", (2_000.0, 15_900.0))
    r("glut1", GLUT1_BASE, "avoided_cost_year", 2_850.0, "proxy_published", "genomic diagnosis avoids diagnostic and seizure cost in children with epilepsy (Regier 2024, PMID 38205742)", (0.0, 6_000.0))
    # Dravet
    r("dravet", DRAVET_BASE, "penetrance", 0.97, "derived", "10 of 393 truncating carriers had GEFS+ rather than Dravet (Gallagher 2024, PMID 38410936); overstates genotype-first penetrance", (0.7, 0.975))
    r("dravet", DRAVET_BASE, "years_earlier", 1.17, "derived", "about 14 months from first seizure to a Dravet-specific drug in Europe (Christodoulou 2026, PMID 42596591); 6.5 years in a Spanish cohort (Gil-Nagel 2023, PMID 36849632), not averaged", (0.92, 6.5))
    r("dravet", DRAVET_BASE, "years_at_risk", 10.7, "derived", "17 deaths in 100 patients over 1,073 person-years, 10.7 years each (Cooper 2016, PMID 27810515)", (10.0, 20.0))
    r("dravet", DRAVET_BASE, "qaly_loss_per_death", 16.4, "derived", "discounted life expectancy of a child dying near age 10 from the US life table (Arias 2025, PMID 41661677)", (9.4, 29.2))
    r("dravet", DRAVET_BASE, "avoided_cost_share", 0.13, "assumption", "share of seizure-related cost attributable to delay in effective treatment, a judgment: Whittington 2018 (PMID 29414539) reports Dravet's direct and indirect costs and no delay share (review 2026-11-18, L2-01)", (0.1, 0.22))
    r("dravet", DRAVET_BASE, "drug_cost_year", 8_000.0, "assumption", "no US price retrieved; a European annual drug cost spans 2,000-16,476 (Cortesi 2026, PMID 41388477)", (2_000.0, 16_476.0))
    r("dravet", DRAVET_BASE, "utility_gain_per_year", 0.08, "assumption", "seizure-state utilities (Lo 2021, PMID 34774333; Gil-Nagel 2023, PMID 36849632) support 0.04-0.12", (0.04, 0.12))
    # APC
    r("apc", APC_BASE, "crc_death_unscreened", 0.50, "derived", "10-year crude mortality in pre-1990s Danish probands (Bulow 1995, PMID 8545620); probably overstates the current rate", (0.3, 0.53))
    r("apc", APC_BASE, "share_prevented", 0.90, "derived", "prophylactic colectomy after early diagnosis across four registries (Bulow 1995, PMID 8545620; Bulow 2003, PMID 12692062); shared lead-time and selection bias", (0.85, 0.95))
    r("apc", APC_BASE, "life_expectancy", 81.8, "published", "US life table, mean expectation of life (Arias 2025, PMID 41661677)", (78.4, 82.0))
    r("apc", APC_BASE, "utility", 0.82, "proxy_published", "population EQ-5D utility for a comparable adult age band (Jiang 2021, PMID 33025373); no FAP-specific utility", (0.81, 0.85))
    r("apc", APC_BASE, "colonoscopy_cost", 2_125.0, "proxy_published", "adult commercial-claims colonoscopy price (Fisher 2022, PMID 34918589); no pediatric price", (1_000.0, 2_571.0))
    r("apc", APC_BASE, "colonoscopy_age", 14.0, "derived", "surveillance starts at 12 and repeats every 1-2 years (Zaffaroni 2024, PMID 38722804); mean age of the first scans taken as 14", (12.0, 16.0))
    r("apc", APC_BASE, "n_colonoscopies", 5.0, "derived", "start at 12, every 1-2 years to 18 gives 4-7 procedures (Zaffaroni 2024, PMID 38722804)", (3.0, 7.0))
    # Wilson
    r("wilson", WILSON_BASE, "share_prevented", 0.91, "derived", "87 presymptomatic and 32 symptomatic patients with an odds ratio of 24 for compliant treatment (Dziezyc 2014, PMID 24313946); as-treated 0.63", (0.81, 0.97))
    r("wilson", WILSON_BASE, "neurologic_share", 0.393, "published", "461 of 1,172 index patients presented with neurologic disease (Ferenci 2019, PMID 30232804)", (0.35, 0.45))
    r("wilson", WILSON_BASE, "neuro_qaly_loss", 5.0, "derived", "neurologic form lowers EQ-5D-5L by 0.2-0.3 in 257 treated French patients (Chevalier 2023, PMID 37386576) over 25.6 remaining discounted years", (2.4, 7.7))
    r("wilson", WILSON_BASE, "transplant_cost", 150_836.0, "published", "pediatric median liver-transplant admission cost (Sabapathy 2024, PMID 38535617); price year not stated; adult mean 114,300 (PMID 24056627)", (114_300.0, 358_200.0))
    r("wilson", WILSON_BASE, "qaly_loss_death_or_tx", 4.8, "derived", "death near age 30 loses 8.4 discounted QALYs (US life table, Arias 2025, PMID 41661677) and transplant morbidity 0.5-3, weighted by 7.4% deaths and 8% transplants (Beinhardt 2014, PMID 24076416)", (3.0, 7.0))
    # VHL
    r("vhl", VHL_BASE, "share_prevented", 0.48, "derived", "share of the life-years gap closed between pre-screening median survival of 49 years (Maher 1990, PMID 2274658) and modern Danish 60-67 years (Binderup 2017, PMID 27539272); overstates surveillance alone", (0.37, 0.60))
    r("vhl", VHL_BASE, "share_not_otherwise_known", 0.30, "proxy_published", "about 20% de novo (Maher 2022, PMID 35184155) plus incomplete cascade testing (Binderup 2017, PMID 27966541)", (0.2, 0.4))
    r("vhl", VHL_BASE, "life_expectancy", 79.0, "published", "US life table, mean expectation of life (Arias 2025, PMID 41661677)", None)
    r("vhl", VHL_BASE, "utility", 0.75, "proxy_published", "utilities of kidney transplant, dialysis and severe vision loss in other conditions (Wyld 2012, PMID 22984353; Brown 2001, PMID 11222340)", (0.65, 0.85))
    r("vhl", VHL_BASE, "surveillance_cost_year", 770.0, "derived", "Medicare 2026 RVUs for the GeneReviews MRI and eye-exam schedule (PMID 20301636) [web:cms-pfs-2026-mirror]; excludes labs, visits and sedation", (250.0, 2_400.0))
    # neonatal diabetes
    r("neonatal_diabetes", NDM_BASE, "dka_share_usual", 0.788, "published", "26 of 33 infants with KCNJ11/ABCC8 diabetes presented in DKA (Letourneau 2017, PMID 28779000)", (0.662, 0.875))
    r("neonatal_diabetes", NDM_BASE, "dka_avoided_share", 0.8, "proxy_published", "islet-autoantibody screening with monitoring in type 1 diabetes reports near-zero DKA at onset (Martinenghi 2025, PMID 40439773)", (0.5, 1.0))
    r("neonatal_diabetes", NDM_BASE, "qaly_loss_dka", 0.05, "proxy_published", "loss per DKA episode in a type 1 screening model (Chen 2025, PMC12681985, citing McQueen; second-hand)", (0.02, 0.05))
    r("neonatal_diabetes", NDM_BASE, "dka_cost", 6_522.0, "proxy_published", "US pediatric DKA admission cost (Saydah 2019, PMID 31575641)", (6_522.0, 20_000.0))
    # cost of a counseling visit where a fee-schedule price was found (Wilson, VHL, neonatal diabetes)
    for m, b in (("wilson", WILSON_BASE), ("vhl", VHL_BASE), ("neonatal_diabetes", NDM_BASE)):
        r(m, b, "counselling_cost", 177.0, "derived", "Medicare 2026 physician fee schedule, 5.31 RVU x $33.4009 [web:cms-pfs-2026-mirror]", (177.0, 500.0))


_apply_gap_closure()


# ── RANGE REPAIR (2026-10-07): sensitivity ranges that contradicted their own base case or each other ──
#: Found when the all-model guards in tests/unit/test_pediatric_models.py were first applied. A one-way range exists to find the
#: break-even, so it must contain the base case and the credible (PSA) interval; the PSA range stays the modeler's 95% bound.
#: Each repair says what the range is anchored to.
def _set_range(model: str, name: str, lo: float, hi: float, psa: bool = False):
    table = PSA_RANGES if psa else RANGES
    rows = table.setdefault(model, [])
    rows[:] = [r for r in rows if r[0] != name] + [(name, lo, hi)]


def _repair_ranges():
    # retinoblastoma: 40/68 surgeries were taken as enucleation; a surgery can be focal, so the true share can be lower, and it
    # cannot exceed 1. The one-way range now runs from the 0.2 floor to 0.9.
    _set_range("retinoblastoma", "enucleation_unscreened", 0.2, 0.9)
    # long QT: the base loss per event (0.15-0.38 case fatality x the loss of a death in youth, 11.0) sat BELOW the one-way floor.
    _set_range("long_qt", "qaly_loss_per_event", 4.4, 60.0)
    _set_range("long_qt", "adherence", 0.3, 1.0)           # PSA lower bound 0.4; 57% in children, 49% in adults (PMID 41140029, PMID 27516460)
    _set_range("long_qt", "lifetime_multiplier", 0.9, 3.0)  # the PSA allows a lifetime risk 10% below the childhood risk
    # neonatal diabetes: 26 of 33 infants presented in DKA (PMID 28779000), base 0.788; the one-way range 0-0.5 excluded it.
    _set_range("neonatal_diabetes", "dka_share_usual", 0.3, 1.0)
    _set_range("neonatal_diabetes", "dka_avoided_share", 0.0, 1.0)
    _set_range("neonatal_diabetes", "qaly_loss_dka", 0.0, 0.2)
    # CTX, CPVT, GLUT1, VHL: the one-way range is widened to contain the PSA interval it is meant to bracket.
    _set_range("ctx", "qaly_gain", 0.8, 12.0)
    _set_range("cpvt", "therapy_rrr", 0.14, 0.96)           # 82% from HR 5.54 (PMID 19398665); 53% from event rates; 0.14 the lower credible bound
    _set_range("glut1", "diet_support_year", 500.0, 15_900.0)
    # VHL: the base 770 is Medicare 2026 RVUs for the GeneReviews MRI and eye-exam schedule and EXCLUDES labs, visits and sedation, so it
    # is a floor, not a central value; the one-way range now starts at that floor (250) instead of above the base.
    _set_range("vhl", "surveillance_cost_year", 250.0, 10_000.0)


_repair_ranges()


# ── PRICE YEARS (2026-10-07): every cost in the models built after this date states its price year ──
#: Costs are restated to COST_YEAR (the engine's price year, 2026 since decision D-038) inside every evaluation (`restate`), with the
#: engine's BLS CPI-U medical-care index; the stored value stays the number printed in the source. A cost with no year (an assumption
#: written in current dollars) is listed in PRICE_YEAR_UNSTATED so that its absence is a recorded decision. The 2026 values (Medicare
#: CY2026 lab fees, NADAC 2026) are in the price year (factor 1); 2025 values are restated like any other year. Legacy models (built
#: before 2026-10-07) are NOT restated; the registry says so.
PRICE_YEARS: dict[str, dict[str, int]] = {
    "tp53": {"surv_cost_0_17": 2015, "surv_cost_18_30": 2015, "surv_cost_31_plus": 2015, "confirm_test_cost": 2026,
             "parent_test_cost": 2026, "tx_early_child": 2015, "tx_late_child": 2015, "tx_early_adult": 2015, "tx_late_adult": 2015},
    "rpe65": {"price_drug": 2018, "c_admin": 2018, "s_med_pv": 2018, "indirect_saving_pv": 2018},
    "gorlin": {"cost_per_bcc": 2007, "mri_cost_sedated": 2019, "mri_cost_unsedated": 2019, "cost_late_minus_early": 2015},
    "marfan": {"echo_cost": 2024, "clinic_visit_cost": 2024, "drug_cost_year": 2026, "counselling_cost": 2024,
               "cost_emergency": 2024, "cost_elective": 2024},
    "aadc": {"price_drug": 2024, "c_admin": 2024, "c_bsc_year": 2020},
    "pde": {"c_confirm_child": 2026, "c_confirm_parents": 2026, "c_biomarker": 2026, "c_panel_usual": 2026, "c_formula_year": 2026,
            "c_id_direct_pv": 2003},
    "chi": {"c_confirm": 2026, "c_ndi_pv": 2018},
    "otc": {"cost_scav_year": 2024, "confirm_cost": 2026},
    "hht": {"cost_event_pavm": 1990, "cost_event_ich": 1990, "cost_ttce": 2026, "cost_chest_ct": 2026, "cost_brain_mri": 2026,
            "cost_pavm_embolization": 2026, "cost_annual_visit": 2026},
}
PRICE_YEAR_UNSTATED: dict[str, tuple] = {
    "tp53": ("fp_workup_cost", "counselling_cost"),
    "rpe65": ("c_workup", "c_ae"),
    "gorlin": ("derm_visit_cost", "counselling_cost", "dental_cost_per_year"),
    "marfan": ("programme_cost_per_newborn_gbp",),   # GBP, informational, not read by the model function
    "aadc": ("c_ae", "c_workup", "c_odyssey"),
    "pde": ("c_pyr_year", "c_arg_year", "c_dietitian_year", "c_hosp_ep"),
    "chi": ("c_counsel", "c_early_action", "c_surgery", "c_dm_year"),
    "otc": ("monitor_cost_year", "counselling_cost", "cost_crisis_neonatal", "cost_crisis_late", "cost_lt"),
    "hht": ("cost_sedation", "cost_bavm_treatment", "cost_confirmation_counselling", "cost_early_mgmt_shift"),
}


def _stamp_price_years():
    for model, years in PRICE_YEARS.items():
        for k, y in years.items():
            MODELS[model][1][k]["price_year"] = y


_stamp_price_years()


# ── RPE65 REVISION (2026-10-07, after the adversarial review) ──
#: 1. The treatment gain is computed from the Lloyd 2019 utility bands in `_rpe65_gain` (a typed 0.254 for 0.354 had understated the
#:    counting-fingers utility and overstated the gain by 5%). 2. Children usual care misses while the retina is viable are no longer
#:    assumed never to be treated: the label runs to age 65 and the registry's mean treatment age is 19.5, so a share is treated late.
def _revise_rpe65():
    b = RPE65_BASE
    for k, val, band in (("u_mod", 0.709, "moderate vision loss"), ("u_sev", 0.615, "severe"), ("u_prof", 0.515, "profound"),
                         ("u_cf", 0.354, "counting fingers"), ("u_hm", 0.152, "hand motion to no light perception")):
        b[k] = _P(val, "published", f"EQ-5D-5L utility for {band}, Lloyd 2019 Table 1 (PMID 30658988); clinician-proxy vignette valuations, "
                                    "funded by the manufacturer, value set not named")
    b["durability"] = _P(0.75, "assumption", "share of the measured treatment effect retained over a lifetime; the effect was measured to four years "
                                              "(PMID 33798654) and later follow-up is shorter than the horizon")
    b["a_late"] = _P(19.5, "proxy_published", "real-world mean age at treatment 19.5 years in the launch-era PERCEIVE registry (PMID 38254722); "
                                              "25.7% of a launch-era RPE65 cohort were first diagnosed at 18 or older (PMID 30268864); the label runs to age 65")
    b["p_late_treat"] = _P(0.75, "assumption", "share of indicated children whom usual care misses while the retina is viable who are nonetheless treated "
                                                "late, at a_late; the rest are never treated")
    b["f_late"] = _P(0.8, "assumption", "share of the treatment gain retained when treatment starts at a_late instead of a_s (retinal viability declines "
                                         "with age; gains were seen across ages in the trial population, PMID 28712537)")
    del b["q_treat_all"]
    for table in (RANGES, PSA_RANGES):
        table["rpe65"] = [r for r in table["rpe65"] if r[0] not in ("q_treat_all",)]
    _set_range("rpe65", "durability", 0.3, 1.0)
    _set_range("rpe65", "durability", 0.5, 0.95, psa=True)
    _set_range("rpe65", "a_late", 10.0, 40.0)
    _set_range("rpe65", "a_late", 12.0, 30.0, psa=True)
    _set_range("rpe65", "p_late_treat", 0.0, 1.0)
    _set_range("rpe65", "p_late_treat", 0.4, 1.0, psa=True)
    _set_range("rpe65", "f_late", 0.0, 1.0)
    _set_range("rpe65", "f_late", 0.4, 1.0, psa=True)
    # w_vf and k_vf_loss are a SCENARIO (waiting permanently forfeits effect) that the model's own utility bands contradict for young
    # children; they stay in the one-way analysis and out of the probabilistic one, which therefore runs at the band-consistent base.
    PSA_RANGES["rpe65"] = [r for r in PSA_RANGES["rpe65"] if r[0] not in ("w_vf", "k_vf_loss")]
    _replace("rpe65", b, "a_u", b["a_u"]["value"], "proxy_published", b["a_u"]["basis"] + "; the base is the UK pediatric median, a proxy for the US")
    _replace("rpe65", b, "disc", 0.03, "assumption", "3% annual discount rate on costs and QALYs, to birth: an HTA convention, the same rate used by the voretigene models (PMID 31318398 Table 1)")


_revise_rpe65()


# ── GORLIN REVISION (2026-10-07, after the adversarial review) ──
def _revise_gorlin():
    b = GORLIN_BASE
    b["share_known_family"] = _P(0.5, "assumption", "share of reported children already known through an affected parent, who are under surveillance in both arms: "
                                                     "73-74% of Gorlin cases are inherited (PMID 33860896; Evans, PMID 20082463), so a child with an affected parent is "
                                                     "usually tested at birth; the share among screen-detected carriers is not published")
    b["bcc_early_effect_sufu"] = _P(0.05, "assumption", "fraction of lifetime BCC burden avoided by skin review from age 20 for SUFU carriers: surveillance gains about five "
                                                         "years over usual care (first BCC at a mean 23-24 years, PMID 9096761, PMID 27054559) against about fifteen for PTCH1 "
                                                         "(review from age 10), so it is set at one third of the PTCH1 effect; no effect evidence exists for either")
    _set_range("gorlin", "share_known_family", 0.0, 0.74)
    _set_range("gorlin", "share_known_family", 0.2, 0.74, psa=True)
    _set_range("gorlin", "bcc_early_effect_sufu", 0.0, 0.3)
    _set_range("gorlin", "bcc_early_effect_sufu", 0.0, 0.15, psa=True)
    # the skin-surveillance effect and the burden it acts on have no measured effect size: the plausible range includes ZERO
    _set_range("gorlin", "bcc_early_effect", 0.0, 0.4)
    _set_range("gorlin", "bcc_early_effect", 0.0, 0.3, psa=True)
    _set_range("gorlin", "bcc_disutility_per_year", 0.0, 0.1)
    _set_range("gorlin", "bcc_disutility_per_year", 0.0, 0.07, psa=True)
    # tiers the review showed were not earned
    for k, tier, extra in (
        ("os_gap_localised_vs_metastatic", "proxy_published",
         "; all-histology Head Start III, in which histology, not stage, was the only independent predictor of event-free survival (PMID 32304218), "
         "and SUFU tumors are mostly nodular-desmoplastic: a proxy for the stage-shift gap"),
        ("mb_survivor_disutility", "proxy_published", "; a general brain-tumor survivor cohort, proxy-reported, not Gorlin"),
        ("bcc_start_age", "assumption", "; the first-BCC ages are printed but the age from which BCC years are counted is a modeling choice"),
        ("usual_derm_start_age", "assumption", "; inferred from the age at first BCC, not a printed practice")):
        _replace("gorlin", b, k, b[k]["value"], tier, b[k]["basis"] + extra)
    for k in ("uptake", "sens_short_variant"):
        _replace("gorlin", b, k, b[k]["value"], b[k]["tier"],
                 b[k]["basis"] + " [informational: NOT read by the model function, which is per reported result; it does not scale the value]")


_revise_gorlin()


# ── HHT: the event costs were 1990 dollars multiplied by an UNSOURCED inflation factor of 3.0; they are restated with the index instead ──
def _revise_hht():
    b = HHT_BASE
    b["cost_event_pavm"] = _P(38_212.0, "derived", "Taylor lifetime cost of ischemic stroke in the US $90,981 in 1990 dollars, 58% of it indirect so direct 42% = $38,212 "
                                                    f"(PMID 8784113); restated to {COST_YEAR} dollars by the BLS medical-care index inside the model, not by a fixed factor",
                              price_year=1990)
    b["cost_event_ich"] = _P(51_897.0, "derived", f"Taylor lifetime cost of ICH $123,565 in 1990 dollars, direct 42% = $51,897 (PMID 8784113); restated to {COST_YEAR} dollars by the "
                                                   "BLS medical-care index inside the model; pediatric acute ICH hospital cost $24,117 in 2003 dollars (PMID 19590056) is "
                                                   "the acute episode only", price_year=1990)


    # the event costs are stored in 1990 dollars, so their ranges are too (the old ranges were in dollars inflated by the unsourced factor 3.0
    # and are converted at the index factor 3.46): stroke 14-72k and 20-58k, ICH 23-116k and 29-92k
    _set_range("hht", "cost_event_pavm", 14_000.0, 72_000.0)
    _set_range("hht", "cost_event_pavm", 20_000.0, 58_000.0, psa=True)
    _set_range("hht", "cost_event_ich", 23_000.0, 116_000.0)
    _set_range("hht", "cost_event_ich", 29_000.0, 92_000.0, psa=True)
    for k in ("years_after_event_pavm", "years_after_ich"):
        _replace("hht", b, k, b[k]["value"], "assumption", "arithmetic on the 80-year horizon assumption: horizon minus the age at event")
    cms = {"cost_ttce": " [web:cms-opps-2026-addendum-b] [web:cms-pfs-2026-mirror]", "cost_chest_ct": " [web:cms-opps-2026-addendum-b] [web:cms-pfs-2026-mirror]",
           "cost_brain_mri": " [web:cms-opps-2026-addendum-b] [web:cms-pfs-2026-mirror]",
           "cost_pavm_embolization": " [web:cms-opps-2026-addendum-b] [web:cms-pfs-2026-mirror]", "cost_annual_visit": " [web:cms-pfs-2026-mirror]"}
    for k, tok in cms.items():
        b[k]["basis"] = b[k]["basis"] + tok


_revise_hht()


# ── TP53 REVISION (2026-10-07, after the adversarial review): tiers the sources do not earn, and parameters the function never reads ──
def _revise_tp53():
    b = TP53_BASE
    for k, extra in (
        ("usual_care_known", "; this is the share of carriers in clinic series who were cancer-free when identified, NOT the share found before a first cancer "
                             "in a screened population: a proxy"),
        ("uptake_child", "; adherence after crossover into a surveillance program and in an R337H newborn program, not uptake after a screen-detected result in a "
                         "US newborn: a proxy"),
        ("utility_survivor", "; a general childhood-cancer-survivor cohort, not Li-Fraumeni carriers: a proxy"),
        ("fp_rate_year", "; measured in a pediatric protocol (examination, ultrasound, urine steroids) WITHOUT whole-body MRI, applied here to adult years too: a proxy")):
        _replace("tp53", b, k, b[k]["value"], "proxy_published", b[k]["basis"] + extra)
    for k in ("birth_yield", "test_cost_per_newborn", "panel_cost_share_to_tp53"):
        _replace("tp53", b, k, b[k]["value"], b[k]["tier"],
                 b[k]["basis"].replace("; only used if the shared test cost is allocated to carriers", "") +
                 " [informational: NOT read by the model function, which is per reported result and excludes the shared sequencing cost]")


_revise_tp53()


def _revise_otc():
    b = OTC_BASE
    for k, tok in (("gnomad_male_freq", " [web:gnomad-v4]"), ("gnomad_female_freq", " [web:gnomad-v4]"), ("cost_scav_year", " [web:medicaid-sdud-2024]")):
        if k in b and tok.strip() not in b[k]["basis"]:
            b[k]["basis"] += tok


_revise_otc()


# ── ROUND-2 REVISION (2026-10-07, after the second adversarial review) ──
#: ONE result turnaround for the whole registry. A US genomic newborn screen cannot be quick for one condition and slow for another: CHI had
#: assumed 13 days (BabyScreen+, Victoria, PMID 41068466) while OTC assumed 34 (GUARDIAN, New York City, PMID 39446378). The US base is 34 days; the
#: 13-day rapid-sequencing turnaround is reported as a SCENARIO next to it, for every model whose value depends on it.
RESULT_DAY_US = 34.0
RESULT_DAY_RAPID = 13.0
#: model -> parameter that holds the turnaround, and its unit (days or years)
RESULT_DAY_PARAM = {"chi": ("result_return_day", "days"), "otc": ("result_day", "days"), "pde": ("a_screen", "years")}
SCENARIOS: dict[str, dict[str, dict]] = {}


def _result_day_value(unit: str, days: float) -> float:
    return days if unit == "days" else days / 365.25


def _retag(model: str, names, tier: str, note: str):
    base = MODELS[model][1]
    for k in names:
        if k in base:
            _replace(model, base, k, base[k]["value"], tier, base[k]["basis"] + "; " + note)


def _drop_range(model: str, names):
    for table in (RANGES, PSA_RANGES):
        table[model] = [r for r in table.get(model, []) if r[0] not in names]


def _revise_round2():
    # 1. one turnaround ------------------------------------------------------------------------------------------------------------
    for model, (param, unit) in RESULT_DAY_PARAM.items():
        base = MODELS[model][1]
        _replace(model, base, param, _result_day_value(unit, RESULT_DAY_US), "proxy_published",
                 "genomic newborn screen result turnaround, one value for every model: consent-to-report mean 32.5 days plus about 1.5 days (GUARDIAN, New York "
                 "City, PMID 39446378; the 32.5 is not in the abstract); the 13-day BabyScreen+ turnaround (PMID 41068466) is the rapid scenario",
                 psa=(_result_day_value(unit, RESULT_DAY_RAPID), _result_day_value(unit, 45.0)))
        _set_range(model, param, _result_day_value(unit, 3.0), _result_day_value(unit, 45.0))
        SCENARIOS.setdefault(model, {})["rapid result (13 days)"] = {param: _result_day_value(unit, RESULT_DAY_RAPID)}
    SCENARIOS.setdefault("rpe65", {})["waiting permanently forfeits treatment effect"] = {"w_vf": 1.0}
    SCENARIOS.setdefault("chi", {})["pancreatectomy avoided in 1% of reported children"] = {"p_subtotal_avoided": 0.01}
    _drop_range("aadc", ("u_cap",))        # the cap on the treated utility never binds at any value in its range
    _drop_range("pde", ("u_life",))        # read by no term of the model function
    # 2. HHT: the base is the AVM pathway; the unevidenced epistaxis-management effect is a scenario -------------------------------
    h = HHT_BASE
    _replace("hht", h, "share_recoverable_early_mgmt", 0.0, "assumption",
             "share of the utility decrement recovered by earlier epistaxis and anemia care. NO comparative evidence exists, and at 0.05 it was 53-95% of the "
             "QALY and 61-83% of the variance, so the base is ZERO (the value is the AVM pathway alone) and 0.05 is the scenario", psa=(0.0, 0.2))
    # the benefit scenario carries the cost bound it pairs with (option C of decision D-009: the base charges neither)
    SCENARIOS.setdefault("hht", {})["earlier epistaxis management recovers 5%, at the $3,214 iron-cost bound"] = {
        "share_recoverable_early_mgmt": 0.05, "cost_early_mgmt_shift": 3214.0}
    # PDE: the base is the MODERN mix. Of the 8 dried blood spots 2 of the 3 slow diagnoses were made in the 1990s; among samples 10 years old or younger
    # 1 of 5 was slow, so 0.6 fast / 0.2 intermediate / 0.2 slow, with Norway's 11-day median delay (PMID 36731270) arguing for an even higher fast share
    p_ = PDE_BASE
    _replace("pde", p_, "f_fast", 0.6, "proxy_published", p_["f_fast"]["basis"] + "; base moved from 0.5 to the modern-era mix 0.6 (round-2 review)", psa=(0.5, 0.9))
    _replace("pde", p_, "f_mid", 0.2, "proxy_published", p_["f_mid"]["basis"] + "; base moved from 0.125 to the modern-era mix 0.2 (round-2 review)", psa=(0.05, 0.3))
    _set_range("pde", "f_fast", 0.3, 0.95)
    _set_range("pde", "f_mid", 0.0, 0.4)
    # 3. OTC: one-sided ranges are structural, say why --------------------------------------------------------------------------------
    o = OTC_BASE
    for k, note in (("early_start_male", "the sign of the late-onset male result turns on this parameter (break-even about 0.036): report it as a break-even"),
                    ("early_start_female", "the base is the lower bound (no guidance to treat asymptomatic heterozygous females), so the range can only run upward")):
        _replace("otc", o, k, o[k]["value"], o[k]["tier"], o[k]["basis"] + "; " + note)
    # 4. tiers the sources do not earn ---------------------------------------------------------------------------------------------------
    _retag("aadc", ("p_dx",), "proxy_published", "a Taiwan clinic-to-newborn-screening incidence ratio; the abstract attributes the gap to ascertainment, so it is a proxy for a US diagnosis rate")
    _retag("aadc", ("p_accept",), "proxy_published", "a trial screen-failure rate (AAV2 titer), not family acceptance of therapy")
    _replace("aadc", AADC_BASE, "disc", 0.03, "assumption", "3% annual discount rate: an HTA convention")
    _retag("chi", ("rd_ndi",), "proxy_published", "one anchor is a perspective article, and the other contrasts same-week with months-long referral across countries; mapping it onto 0-30 days is an assumption")
    _retag("pde", ("f_fast", "f_mid", "delay_slow", "delay_mid", "a_slow_dx", "a_mid_dx"), "proxy_published",
           "the late-diagnosed share comes from 8 residual dried blood spots (PMID 39729892), two of the three slow cases diagnosed in the 1990s: a feasibility series, not "
           "a modern incidence cohort; at a modern mix (0.6/0.2) the QALY roughly halves")
    _retag("hht", ("p_pavm_eng", "p_pavm_acvrl1", "p_pavm_smad4"), "proxy_published", "from the clinically ascertained CHORUS registry, applied to genotype-first carriers; the gene-specific counts are not in the abstract")
    _retag("hht", ("p_event_untreated_pavm",), "proxy_published", "from a narrative review")
    _replace("hht", HHT_BASE, "p_ich_untreated", 0.25, "assumption", HHT_BASE["p_ich_untreated"]["basis"] + "; the step from an annual rate to a lifetime probability is not shown")
    _retag("marfan", ("adherence", "visits_per_year"), "proxy_published", "measured in diagnosed adults or set by the diagnosed-patient guideline, applied to screen-detected children")
    _retag("otc", ("fc_death",), "proxy_published", "late-onset urea-cycle mortality from male-dominated cohorts, applied here to heterozygous females; at 0.03 the female gain roughly halves")
    # 5. known-through-an-affected-parent share, as for Gorlin ----------------------------------------------------------------------------
    for model, base, why in (("marfan", MARFAN_BASE, "about 75% of Marfan cases are inherited, so a child of a diagnosed parent is under echo surveillance in both arms"),
                             ("hht", HHT_BASE, "most HHT is inherited from an affected parent, who usually arranges the same screens for the child in both arms")):
        base["share_known_family"] = _P(0.5, "assumption", why + "; the share among screen-detected carriers is not published, so 0.5 is assumed with the range 0-0.75")
        _set_range(model, "share_known_family", 0.0, 0.75)
        _set_range(model, "share_known_family", 0.2, 0.75, psa=True)
    # 6. ranges on parameters the function never reads are removed (they diluted the variance shares and added flat tornado rows) ------
    _drop_range("tp53", ("birth_yield", "test_cost_per_newborn", "panel_cost_share_to_tp53"))
    for model in ("gorlin", "hht"):
        _drop_range(model, ("uptake", "sens_short_variant"))
    _drop_range("otc", ("uptake", "sensitivity"))


_revise_round2()

# Two parameters carried a tier their basis did not earn.
_replace("neonatal_diabetes", NDM_BASE, "qaly_loss_dka", 0.05, "assumption",
         "QALY lost per DKA admission, assumed at 0.05 (a short admission); Chen 2025 (PMID 41362419) and McQueen 2020 (PMID 32327420) "
         "use a DKA disutility in type 1 screening models, but the decrement is not printed in either abstract and the full texts were "
         "not read, so it is an assumption with a wide range, not a published value", psa=(0.01, 0.1))
_replace("ctx", CTX_BASE, "qaly_gain", CTX_BASE["qaly_gain"]["value"], "assumption",
         "EDSS-banded EQ-5D 0.906 (EDSS 0) to 0.503 (EDSS 6-6.5) from the UK MS register (Heather 2023, PMID 37324245) applied to the "
         "share who stabilize when treated early (100% vs 50-58%, Stelten 2019, PMID 30530799); the size of the disability drop is "
         "assumed, so the product is an assumption anchored to those numbers, not a derived value", psa=(0.8, 6.0))


# ── ROUND 3 (2026-10-09): independent source verification before the nine models joined v1.11 ──
#: Labels and sourcing only: a tier is lowered, a range the sources do not support is removed or widened to a printed value, and a
#: basis states what its cited source shows. No input is invented and no assumption is upgraded. A row whose result rests on
#: assumptions alone, or whose logic credits benefit it has not earned, is taken out of the engine in SLOT_META (status
#: modelled_not_wired, with the reason), not repaired here.
def _retag3(model: str, names, tier: str, note: str):
    """_retag that keeps a cost's price year (so the restated value does not move)."""
    base = MODELS[model][1]
    for k in names:
        old = base[k]
        REPLACED.setdefault(model, {})[k] = {"was": old["value"], "was_tier": old["tier"], "now": old["value"], "tier": tier}
        base[k] = _P(old["value"], tier, old["basis"] + "; " + note, price_year=old.get("price_year"))


def _note3(model: str, name: str, note: str):
    p = MODELS[model][1][name]
    p["basis"] = p["basis"] + "; " + note


def _floor3(model: str, name: str, lo: float):
    for table in (RANGES, PSA_RANGES):
        table[model] = [(k, min(lo, a), b) if k == name else (k, a, b) for k, a, b in table.get(model, [])]


def _unstamp3(model: str, names, note: str):
    """A price year the source does not print is removed: the cost is then not restated, and is listed as unstated."""
    for k in names:
        MODELS[model][1][k].pop("price_year", None)
        PRICE_YEARS[model].pop(k, None)
        _note3(model, k, note)
    PRICE_YEAR_UNSTATED[model] = tuple(PRICE_YEAR_UNSTATED.get(model, ())) + tuple(names)


def tp53_child(p):
    """TP53 valued for the childhood decision only (surveillance from birth to 18). The adult block pairs genome-first
    penetrance (median first cancer 67 y, PMID 37777824) with family-cohort ages (40 y diagnosis, 50 y death), so its
    benefit is not carried; adult surveillance costs and benefits belong to an adult decision."""
    return tp53(p, adult_block=False)


TP53_ADULT_ONLY = ("uptake_adult", "adult_solid_share", "adult_effect_retained", "early_share_adult_usual", "p_adult_cancer",
                   "case_fatality_adult_usual", "rrr_adult", "age_adult_cancer_death", "years_lost_adult_cancer_death",
                   "age_adult_cancer_dx", "horizon_age", "surv_cost_18_30", "surv_cost_31_plus", "tx_early_adult", "tx_late_adult")


def _revise_round3():
    # TP53: the engine row is the childhood block; the adult parameters are kept, labeled, and unranged (no term reads them)
    MODELS["tp53"] = (tp53_child, TP53_BASE, 11)
    _retag3("tp53", ("case_fatality_adult_usual", "rrr_adult"), "proxy_published",
            "Villani's 49% vs 84% are crude proportions alive at a median of 46 and 38 months in an as-treated cohort of children and "
            "adults (PMID 27501770), not an adult case fatality or relative risk reduction; not read by the child-only row")
    _drop_range("tp53", TP53_ADULT_ONLY)
    # HHT: the zeroed epistaxis effect may not come back through the PSA; tiers its arithmetic does not earn
    PSA_RANGES["hht"] = [r for r in PSA_RANGES["hht"] if r[0] != "share_recoverable_early_mgmt"]
    _retag3("hht", ("p_bavm_eng", "p_bavm_acvrl1", "cost_event_pavm", "cost_event_ich", "loss_per_year_severe_ich",
                    "share_diagnosed_usual_care"), "proxy_published",
            "a judgment between printed values, a value measured in another population (clinic cohorts, adult stroke) or an aggregate share, "
            "not arithmetic on numbers printed for this parameter")
    _retag3("hht", ("p_ich_before_dx", "loss_per_year_pavm_survivor"), "assumption", "not reproducible from the printed numbers")
    _retag3("hht", ("age_ich",), "assumption", "18 is the ACVRL1 mean; the overall and ENG means printed by the same source are 26 "
                                              "(PMID 22991266), with no significant difference between genes")
    _note3("hht", "p_ich_untreated", "the CHORUS denominator is 600 participants (16 with an ICH), not 81 brain AVMs")
    _note3("hht", "cost_early_mgmt_shift", "charged although the epistaxis benefit it pays for is zero at base: a known bias against the model")
    # Gorlin SUFU: the SUFU paper the model cites prints a smaller gap for SUFU histology; the floor now reaches it
    _note3("gorlin", "os_gap_localised_vs_metastatic", "the SUFU series cited by this model (PMC9613872) prints nodular-desmoplastic 5-year "
                                                        "OS 89% M0 vs 81% M+, a gap of 0.08; the range floor is that printed value")
    _floor3("gorlin", "os_gap_localised_vs_metastatic", 0.08)
    _unstamp3("gorlin", ("mri_cost_sedated", "mri_cost_unsedated"), "no price year is printed in the source")
    # RPE65: durability is labeled with what its own source shows; an assumed cost carries no price year
    _note3("rpe65", "durability", "the cited phase-3 follow-up shows the III4e visual-field gain at +197.7 at year 4 against +302.1 at "
                                  "year 1 (PMID 33798654; PMID 28712537), about 65% retained by year 4; the person's value is not robust "
                                  "to this parameter, while the full-cost result is negative across its whole range")
    _note3("rpe65", "s_med_pv", "embeds durability 0.75 and does not move with the durability range")
    _unstamp3("rpe65", ("c_admin",), "an assumption, so it carries no price year")
    _unstamp3("rpe65", ("price_drug",), "nominal US list price, not CPI-restated: no later price was verified")
    # AADC: the lifelong treated state is an assumption beyond the longest follow-up; trial ages are not US practice
    _retag3("aadc", ("a_s",), "assumption", "the age at therapy after a birth result is set from label and trial minimums, not observed")
    _retag3("aadc", ("a_u",), "proxy_published", "trial-enrolled patients' age, used for US usual care")
    _note3("aadc", "u_treat", "held to the 80-year horizon: the longest observed follow-up is 10.2 years (PMID 34763085), and about 55% "
                              "of the QALY gain accrues more than 10 years after infusion; lifelong durability is an assumption")
    _note3("aadc", "p_ind", "the EU-label severe phenotype is applied while the price and utilities are US")
    # PDE, CHI, OTC: out of the engine (SLOT_META); their labels are corrected for the research record
    _retag3("pde", ("c_id_direct_pv",), "proxy_published", "the all-severity average lifetime direct cost of intellectual disability, "
                                                          "including special education (PMID 14749614), applied to children moved just across IQ 70")
    _retag3("pde", ("p_lrt_u",), "proxy_published", "a survey of selected metabolic centers")
    PSA_RANGES["pde"] = [(k, 1.7, 42.0) if k == "d_early" else (k, a, b) for k, a, b in PSA_RANGES["pde"]]
    _retag3("chi", ("rd_ndi", "sev_share", "dec_severe"), "assumption", "choosing between sources, or a value below what its own sources imply")
    _note3("otc", "cost_scav_year", "assumes 12 fills a year")
    _note3("otc", "f_known_other", "excludes the 8.9% found by newborn screening (PMID 30740724)")


_revise_round3()


def _glut1_household(p):
    start = p["years_earlier"]["value"]
    return p["diet_food_extra_year"]["value"] * start * (1 + R) ** -(start / 2)


#: The part of each model's cost a household pays even with full insurance
#: coverage (food is not a covered benefit). Everything else is a payer cost.
HOUSEHOLD = {"glut1": _glut1_household}

#: Models whose registry row is a yield-weighted mean of genes that are different diseases: the per-gene values are
#: reported beside it so the mean cannot hide which gene carries the value.
def otc_by_group(base):
    """The three X-linked groups the OTC row averages, each with its own value (neonatal-onset males, late-onset males, heterozygous females)."""
    return {name: (v[1], v[2]) for name, v in _otc_groups(restate(base)).items()}


BY_GENE = {"otc": otc_by_group,
           "gorlin": lambda base: gorlin_by_gene(restate(base)),
           "hht": lambda base: {"ENG": hht_eng(restate(base)), "ACVRL1": hht_acvrl1(restate(base)), "SMAD4": hht_smad4(restate(base))}}


def split(name: str, params=None):
    """(qaly, total cost, cost charged to the individual, payer cost) per carrier."""
    fn, base, _ = MODELS[name]
    params = base if params is None else params
    q, c = evaluate(name, params)
    h = HOUSEHOLD.get(name, lambda p: 0.0)(restate(params))
    return q, c, h, c - h


def with_(base, **kw):
    q = {k: dict(v) for k, v in base.items()}
    for k, v in kw.items():
        q[k]["value"] = v
    return q


def breakeven(name: str, key: str, lo: float, hi: float):
    """The value of `key` at which NMB = 0 (bisection), or None when the sign does not change. It is rounded to 8 significant
    digits because the bisection runs to the last bit, where a one-bit difference in a math-library result between platforms
    (macOS and the Linux CI) moved pde's penetrance break-even from 0.6195482761585536 to 0.6195482761585533 and failed the
    committed-file checks on CI."""
    fn, base, _ = MODELS[name]
    f = lambda x: nmb(*evaluate(name, with_(base, **{key: x})))
    a, b = f(lo), f(hi)
    if a == 0: return lo
    if a * b > 0: return None
    for _ in range(80):
        mid = (lo + hi) / 2
        if f(lo) * f(mid) <= 0: hi = mid
        else: lo = mid
    return float(f"{(lo + hi) / 2:.8g}")


def psa(name: str, n: int = 20_000, seed: int = 20261005, perspective: str = "individual") -> dict:
    """Probabilistic sensitivity analysis: each ranged parameter is drawn from a
    triangular distribution (low, base, high); parameters without a range stay at
    the base case. Returns the NMB distribution, the probability that it is
    positive, and each parameter's share of the variance (squared Spearman
    correlation, normalized)."""
    import numpy as np
    fn, base, _ = MODELS[name]
    rng = np.random.default_rng(seed)
    draws, nmbs = {}, np.empty(n)
    for key, lo, hi in PSA_RANGES[name]:
        b = base[key]["value"]
        lo, hi = min(lo, hi), max(lo, hi)
        b = min(max(b, lo), hi)
        draws[key] = rng.triangular(lo, b, hi, n) if hi > lo else np.full(n, b)
    for i in range(n):
        q, c, h, _payer = split(name, with_(base, **{k: float(v[i]) for k, v in draws.items()}))
        nmbs[i] = nmb(q, h if perspective == "individual" else c)
    rank = lambda a: np.argsort(np.argsort(a))
    r_out = rank(nmbs)
    rho2 = {k: (float(np.corrcoef(rank(v), r_out)[0, 1]) ** 2 if v.std() > 0 else 0.0) for k, v in draws.items()}
    tot = sum(rho2.values()) or 1.0
    return {"n": n, "seed": seed, "mean_nmb": round(float(nmbs.mean())), "p2_5": round(float(np.percentile(nmbs, 2.5))),
            "p97_5": round(float(np.percentile(nmbs, 97.5))), "prob_positive": round(float((nmbs > 0).mean()), 3),
            "variance_share": {k: round(v / tot, 3) for k, v in sorted(rho2.items(), key=lambda kv: -kv[1])},
            "perspective": perspective,
            "meaning": ("share of draws in which the modeled QALY, valued at 100,000 USD each, is positive, under ranges that mostly assume a benefit exists; "
                        "it is NOT a probability that screening is cost-effective and not evidence of benefit"
                        if perspective == "individual" else
                        "share of draws in which 100,000 USD x QALY exceeds the payer cost; conditional on the stated ranges, which are the modeler's own bounds"),
            "distribution": "triangular(low, base, high) on ranged parameters; others fixed at base; parameters sampled independently (correlated inputs are not drawn jointly)",
            "hema": _hema_from_nmbs(nmbs)}


def _hema_from_nmbs(nmbs) -> dict:
    """HEMA 2026 quantities from one model's PSA draws (econ/hema.py has the reasoning): expected net health benefit, the expected
    loss of screening and of not screening, EVPI as the smaller loss, and the Monte Carlo standard error of the mean.

    THE CAVEAT TRAVELS WITH THEM. These PSA ranges mostly assume that a benefit exists, so the expected losses and EVPI describe
    uncertainty about the size of an assumed benefit, not about whether there is one; they are no more a probability statement about
    screening than `prob_positive` is."""
    import numpy as np
    x = np.asarray(nmbs, dtype=float)
    best = float(np.maximum(x, 0.0).mean())
    mean = float(x.mean())
    return {"mean_inhb_qalys": round(mean / LAMBDA, 6),
            "expected_loss": {"screening": round(best - mean, 2), "no_screening": round(best, 2)},
            "evpi": round(min(best - mean, best), 2),
            "mcse_mean_nmb": round(float(x.std(ddof=1) / np.sqrt(len(x))), 2) if len(x) > 1 else None,
            "caveat": ("computed over ranges that mostly assume a benefit exists: uncertainty about the size of an assumed benefit, "
                       "not about whether there is one")}


#: Models whose penetrance is paired to the carrier frequency: moving the yield must move the paired parameters, not just scale the result.
YIELD_PARAMS = {"gorlin": ("yield_ptch1", "yield_sufu")}


def _nmb_at_yield(name: str, base: dict, y_base: float, y: float) -> float:
    """Full-cost NMB per newborn at birth yield `y`. For a model with a paired penetrance the yield parameters are rescaled and the
    model re-run (the penetrance follows); otherwise the per-carrier NMB is simply multiplied by the yield."""
    if name in YIELD_PARAMS:
        k = y / y_base
        q, c, _h, _p = split(name, with_(base, **{n: base[n]["value"] * k for n in YIELD_PARAMS[name]}))
        return nmb(q, c) * y
    q, c, _h, _p = split(name)
    return nmb(q, c) * y


def run() -> dict:
    out = {}
    for name, (fn, base, rank) in MODELS.items():
        q, c, h, payer = split(name)
        y_base, y_lo, y_hi, y_src = YIELD[name]
        tornado = []
        for key, lo, hi in RANGES[name]:
            nl, nh = nmb(*evaluate(name, with_(base, **{key: lo}))), nmb(*evaluate(name, with_(base, **{key: hi})))
            tornado.append({"parameter": key, "low": lo, "high": hi, "nmb_at_low": round(nl), "nmb_at_high": round(nh),
                            "breakeven": breakeven(name, key, min(lo, hi), max(lo, hi)), "tier": base[key]["tier"]})
        tornado.sort(key=lambda t: -abs(t["nmb_at_high"] - t["nmb_at_low"]))
        out[name] = {"original_rank": rank, "qaly_per_carrier": round(q, 4), "cost_per_carrier": round(c, 2),
                     "cost_to_individual": round(h, 2), "payer_cost": round(payer, 2),
                     "nmb_individual": round(nmb(q, h)), "nmb_per_carrier": round(nmb(q, c)),
                     "value_per_newborn_individual": round(nmb(q, h) * y_base, 4), "yield_per_birth": y_base, "yield_source": y_src,
                     "value_per_newborn_screened": round(nmb(q, c) * y_base, 4),
                     "value_per_newborn_at_yield_range": [round(_nmb_at_yield(name, base, y_base, y_lo), 4),
                                                          round(_nmb_at_yield(name, base, y_base, y_hi), 4)],
                     "parameters": base, "one_way": tornado, "psa": psa(name), "psa_full_cost": psa(name, perspective="full")}
        if name in SCENARIOS:
            out[name]["scenarios"] = {}
            for label, overrides in SCENARIOS[name].items():
                sq, sc, _sh, sp = split(name, with_(base, **overrides))
                out[name]["scenarios"][label] = {"overrides": overrides, "qaly": round(sq, 4), "payer_cost": round(sp, 2),
                                                 "nmb_full_cost": round(nmb(sq, sc)),
                                                 "icer": (round(sp / sq) if sq > 0 and sp > 0 else None)}
        if name in BY_GENE:
            out[name]["by_gene"] = {g: {"qaly": round(qq, 4), "cost": round(cc, 2), "nmb_full_cost": round(nmb(qq, cc))}
                                    for g, (qq, cc) in BY_GENE[name](base).items()}
    return out


SLOT_META = {
    "retinoblastoma": dict(intervention="surveillance eye examinations from birth after a genomic result",
                           comparator="symptom-led diagnosis (familial infants are screened already)",
                           genes=["RB1"], require_tokens=[], conditional_context=""),
    "long_qt": dict(intervention="beta-blocker and trigger avoidance started after a genomic result",
                    comparator="family-history, symptom and ECG-led diagnosis with cascade testing",
                    genes=["KCNQ1", "KCNH2", "SCN5A"], require_tokens=["LONG QT", "LQT", "ROMANO"], conditional_context=""),
    "neonatal_diabetes": dict(intervention="glucose monitoring and an immediate sulfonylurea switch after a genomic result",
                              comparator="hyperglycemia-led diagnosis with genetic referral about 10 weeks later",
                              genes=["KCNJ11", "ABCC8"], require_tokens=["DIABETES", "NDM"], conditional_context=""),
    "apc": dict(intervention="adolescent colonoscopy and prophylactic colectomy timed by phenotype after a genomic result",
                comparator="family-history, symptom-led and cascade diagnosis",
                genes=["APC"], require_tokens=[], conditional_context=""),
    "cpvt": dict(intervention="beta-blocker or flecainide started after a genomic result",
                 comparator="symptom-led and cascade diagnosis (RYR2 only; CASQ2 heterozygotes not counted)",
                 genes=["RYR2"], require_tokens=[], conditional_context="", inheritance="AD"),
    "glut1": dict(intervention="ketogenic diet and metabolic confirmation started after a genomic result",
                  comparator="seizure- or movement-led diagnosis with CSF glucose and gene testing",
                  genes=["SLC2A1"], require_tokens=[], conditional_context=""),
    "xlh": dict(intervention="phosphate and active vitamin D started after a genomic result",
                comparator="family-history or rickets-led diagnosis",
                genes=["PHEX"], require_tokens=[], conditional_context="", inheritance="XL", status="modelled_not_wired",
                not_wired_reason=(  # decision D-005
                    "X-linked: no X-linked state reading exists for pediatric rows, although XLH is dominant, so one PHEX allele "
                    "causes it in either sex; its sign also turns on the assumed QALYs per SDS of adult height (qaly_per_sds 0.3, "
                    "range 0 to 1, break-even 0.06)")),
    "wilson": dict(intervention="zinc started in childhood for every biallelic child after a genomic result",
                   comparator="symptom-led and family-screening diagnosis, then the same treatment",
                   genes=["ATP7B"], require_tokens=[], conditional_context=""),
    "vhl": dict(intervention="eye, metanephrine and MRI surveillance from childhood after a genomic result",
                comparator="family-history and lesion-led diagnosis",
                genes=["VHL"], require_tokens=[], conditional_context=""),
    "dravet": dict(intervention="syndrome-specific therapy, avoidance of sodium-channel blockers and an emergency plan after a genomic result",
                   comparator="seizure-led diagnosis (first febrile or prolonged seizure) with gene testing",
                   genes=["SCN1A"], require_tokens=["DRAVET", "SEVERE MYOCLONIC", "ENCEPHALOPATHY", "EPILEPTIC"], conditional_context=""),
    "tsc": dict(intervention="serial EEG from birth and preventive vigabatrin for EEG abnormality after a genomic result",
                comparator="prenatal, skin, cardiac or seizure-led recognition",
                genes=["TSC1", "TSC2"], require_tokens=[], conditional_context=""),
    "ctx": dict(intervention="chenodiol started in childhood after a genomic result",
                comparator="diagnosis at a mean of 32 years, then the same treatment",
                genes=["CYP27A1"], require_tokens=[],
                conditional_context=("treatment started before symptoms: the only approved product is labeled for adults and "
                                     "a payer policy requires symptoms, so no presymptomatic pathway exists today")),
}

SLOT_META['rpe65'] = dict(population='child with a reported biallelic pathogenic RPE65 result at birth (affected, not a carrier)', intervention='Newborn genomic screen reporting biallelic pathogenic RPE65 variants, followed by confirmatory/parental testing, ophthalmic work-up and voretigene neparvovec from age 12 months or older when retinal criteria are met',
    comparator='Usual care: symptom-led (nystagmus, poor visual behavior, night blindness) ophthalmic and genetic diagnosis, with the same therapy at the usual-care age when diagnosed and eligible',
    genes=['RPE65'], require_tokens=[], conditional_context='', inheritance='AR')

SLOT_META['tp53'] = dict(intervention='Genomic newborn screen reports a P/LP TP53 result; confirmation on a separate sample, genetic counseling, parental testing, and Toronto-type lifelong surveillance (quarterly examination and abdominal ultrasound to 18 y, annual whole-body and brain MRI, adult-onward breast MRI/colonoscopy/dermatology) with radiotherapy avoidance where alternatives exist',
    comparator='Usual care: TP53 testing prompted by a cancer (e.g. ACC, choroid plexus carcinoma, sarcoma, early-onset breast) or by cascade testing in a known family; surveillance starts after diagnosis',
    genes=['TP53'], require_tokens=[], conditional_context='', inheritance='AD')

SLOT_META['gorlin'] = dict(intervention='Genomic newborn screen reporting a P/LP PTCH1 or SUFU variant, followed by gene-specific care: SUFU brain MRI q3-4 months to age 3 and q6 months to age 5 (no contrast except first), skin review from 20, radiotherapy avoidance; PTCH1 skin review from 10, odontologic exam from 2 and orthopantogram from 8, sun protection, radiation avoidance, MRI only if symptomatic',
    comparator='Usual care: phenotype- or family-history-led diagnosis (jaw cyst/BCC at about 16-24 y for PTCH1; after medulloblastoma at median 1.5 y for most SUFU index cases) with germline testing recommended at SHH-MB diagnosis',
    genes=['PTCH1', 'SUFU'], require_tokens=[], conditional_context='', inheritance='AD')

SLOT_META['marfan'] = dict(intervention='Genomic newborn screening that returns an FBN1 pathogenic/likely pathogenic result, followed by guideline-based care: annual echocardiographic aortic-root surveillance, beta-blocker or ARB therapy, ophthalmology, and prophylactic aortic root replacement at size thresholds (>=5.0 cm; >=4.5 cm with risk features)',
    comparator='Usual care: diagnosis through family history, clinical (Ghent) phenotype or echocardiography at the usual age (median 19 years in Denmark; many diagnosed only after an aortic event)',
    genes=['FBN1'], require_tokens=[], conditional_context='', inheritance='AD')

SLOT_META['aadc'] = dict(population='child with a reported biallelic pathogenic DDC result at birth (affected, not a carrier)', intervention='Newborn genomic screen reporting biallelic pathogenic/likely pathogenic DDC variants, biochemical confirmation (CSF neurotransmitter metabolites, plasma AADC activity, 3-OMD) and eladocagene exuparvovec (Kebilidi) by stereotactic bilateral putaminal infusion from about 16-18 months once the skull has matured',
    comparator='Usual care: symptom-led diagnosis (hypotonia, oculogyric crises, developmental delay, often misdiagnosed as epilepsy or cerebral palsy) with gene therapy at a mean 3.8 y if diagnosed, accepted and alive; otherwise supportive drugs (dopamine agonists, MAO inhibitors, pyridoxine) and supportive care',
    genes=['DDC'], require_tokens=[], conditional_context='', inheritance='AR')

SLOT_META['pde'] = dict(population='child with a reported biallelic pathogenic ALDH7A1 result at birth (affected, not a carrier)', intervention='Newborn genomic screen reporting biallelic pathogenic/likely pathogenic ALDH7A1 variants, followed by urine/plasma alpha-AASA and 6-oxo-pipecolate confirmation, parental phasing, and pyridoxine plus lysine-reduction therapy (lysine-restricted diet, arginine) started in the first weeks of life',
    comparator='Usual care: pyridoxine trial for neonatal-infantile seizures with biomarker/ALDH7A1 sequencing confirmation, diagnosis delayed in a minority (late-onset, atypical, HIE-labeled) and lysine reduction therapy started when diagnosed',
    genes=['ALDH7A1'], require_tokens=[], conditional_context='', inheritance='AR')

SLOT_META['chi'] = dict(population='child with a reported biallelic inactivating ABCC8/KCNJ11 result at birth (affected, not a carrier)', intervention='Genomic newborn screen reports two pathogenic/likely pathogenic ABCC8/KCNJ11 alleles in trans (biallelic K-ATP loss-of-function), confirmed with parental testing, followed by glucose surveillance and referral to an expert hyperinsulinism center (diazoxide trial shortened, early octreotide/glucagon or surgery decision, no PET needed for biallelic)',
    comparator='Usual care: hypoglycemia recognized clinically or by at-risk glucose screening (LGA, preterm, infant of diabetic mother), expert-center referral, rapid K-ATP sequencing, diazoxide trial, PET only for paternal heterozygous or negative results',
    genes=['ABCC8', 'KCNJ11'], require_tokens=[], conditional_context='', inheritance='AR')

SLOT_META['hht'] = dict(intervention='Genomic newborn screen reporting a P/LP ENG, ACVRL1 or SMAD4 variant, followed by annual HHT-expert review with hemoglobin, contrast echocardiography (then chest CT if positive) re-screened about every 5 years, brain MRI with contrast in early childhood and again later, embolization of treatable PAVMs, case-by-case treatment of brain AVMs, iron and epistaxis care, antibiotic prophylaxis for dental procedures, and avoidance of paradoxical-embolism risks (air in IV lines)',
    comparator='Usual care: diagnosis by family history, epistaxis or an event; 63% of clinical diagnoses come in mid-to-late adulthood (mean 37 y, symptoms from 16 y); about 0.64 of carriers ever diagnosed; screening and treatment follow diagnosis',
    genes=['ENG', 'ACVRL1', 'SMAD4'], require_tokens=[], conditional_context='', inheritance='AD')

SLOT_META['otc'] = dict(status='modelled_not_wired', population='child with a reported pathogenic OTC result at birth (X-linked: hemizygous males and heterozygous females, valued apart)', intervention='Genomic newborn screen reporting a P/LP OTC variant, followed by ammonia monitoring, an emergency illness plan (including avoidance of valproate and catabolic triggers), protein restriction, chronic nitrogen scavenger (sodium/glycerol phenylbutyrate) and early liver transplantation for severe disease. Hemizygous males (neonatal- and late-onset) and heterozygous females (symptomatic or apparently asymptomatic) are valued apart.',
    comparator='Usual care: diagnosis after symptoms or hyperammonemia (59.9% of diagnoses), by family-history screening (24.7%) or prenatal testing (3.7%); biochemical newborn screening (citrulline/glutamine) in a few states does not reliably detect OTC; neonatal males are diagnosed at a median of 2 days after the crisis starts, late-onset children at a median 1.3 y and adults at 28 y.',
    genes=['OTC'], require_tokens=[], conditional_context='', inheritance='XL')


# ENGINE GATES (round-2 review): a condition string from a mechanistically opposite disorder of the same gene must not fire the row.
# ABCC8/KCNJ11 neonatal diabetes is gain-of-function hyperglycemia, SMAD4 Myhre syndrome has no HHT, FBN1 acromicric, geleophysic and stiff-skin
# disorders are TB5-domain fibrillinopathies without aortic disease, SUFU Joubert syndrome is a ciliopathy and PTCH1 holoprosencephaly is not Gorlin.
SLOT_META["chi"].update(require_tokens=["HYPERINSULIN", "HYPOGLYC"], exclude_tokens=["DIABETES"])
SLOT_META["marfan"].update(exclude_tokens=["ACROMICRIC", "GELEOPHYSIC", "STIFF SKIN", "WEILL"])
SLOT_META["hht"].update(exclude_tokens=["MYHRE"])
SLOT_META["gorlin"].update(exclude_tokens=["JOUBERT", "HOLOPROSENCEPHALY"])
# MECHANISM GATE (groupC F1, 2026-10-09). ClinVar's CLNDN joins every submitter's trait, so most ABCC8/KCNJ11 hyperinsulinism (loss-of-function)
# records also name neonatal diabetes (ABCC8 p.Glu9Ter lists "Diabetes mellitus, permanent neonatal 3"), and a healthy heterozygous CHI-allele
# carrier was priced as activating neonatal diabetes. A record that names an inactivating disorder does not establish the activating mechanism, so
# the row refuses it. The tokens are disease names, not "HYPERINSULIN": KCNJ11 p.Arg201His, the commonest activating allele, carries the trait
# "Hyperinsulinemia" and must still fire.
# The condition must be NEONATAL diabetes: "DIABETES" also matched type 2 diabetes and MODY, the only trait on 30 ABCC8/KCNJ11 nonsense and
# splice records. A truncating allele (activating_only: ClinVar's MC consequence, or a frameshift by the alleles) does not fire it, so KCNJ11
# p.Gln313Ter, a nonsense allele whose record names permanent neonatal diabetes, is refused on a table distilled with the mc column.
SLOT_META["neonatal_diabetes"].update(require_tokens=["NEONATAL DIABETES", "PERMANENT NEONATAL", "TRANSIENT NEONATAL", "NEONATAL INSULIN", "NDM"],
                                      exclude_tokens=["HYPERINSULINISM", "HYPERINSULINEMIC", "HYPOGLYC"], activating_only=True)

# ROUND 3 (2026-10-09): rows that do not meet the research standard leave the engine; the model output stays as research.
SLOT_META["chi"].update(status="modelled_not_wired", not_wired_reason=(  # decision D-005; break-evens restated with D-011 and D-038
    "the full-cost sign turns inside the ranges of four assumption-tier inputs: the causal share of the observed association "
    "(w_causal 0.22, the owner's weight, break-even 0.16), the risk difference in neurodevelopmental impairment between prompt and "
    "delayed expert care (rd_ndi 0.333, break-even 0.25), the usual-care delay to expert care (median_days_expert_care 5 days, "
    "break-even 3.1) and the utility decrement of severe impairment (dec_severe 0.5, break-even 0.32); the derived share presenting "
    "after the result day (p_onset_after_return 0.079) also turns it inside its range (break-even 0.059); the severe share of "
    "impairment (sev_share 0.5) no longer turns it: the result stays positive down to the bottom of its range (0.32) in 2026 dollars; "
    "kept as research, not priced"))
SLOT_META["pde"].update(status="modelled_not_wired", not_wired_reason=(
    "the benefit does not read the result turnaround: the intermediate group is credited although its one modern case was diagnosed "
    "(day 31) before the day-34 result, and the payer-cost sign turns inside seven assumption or proxy ranges; kept as research, not priced"),
    icer_label="payer cost sign not determined: negative at base only through the avoided intellectual-disability cost, positive "
               "without it, and it turns inside seven assumption or proxy ranges")
SLOT_META["otc"].update(not_wired_reason="X-linked: no sex-aware state reading for pediatric rows; the three groups are different diseases and are valued apart",
                        top_line_note="yield-weighted mean of three groups, one of them zero: not a result; see by_gene")
SLOT_META["gorlin"].update(gene_not_wired={"PTCH1": (
    "assumption-only: the positive value comes from two stacked assumptions (bcc_early_effect, break-even about 0.046 against 0.15; "
    "bcc_disutility_per_year); kept as research, not priced")},
    top_line_note="yield-weighted mean of PTCH1 and SUFU, a reporting average that no row prices; uncertainty is for that average")
SLOT_META["hht"].update(gene_context={"SMAD4": "HHT vascular pathway only: juvenile-polyposis care is not priced"},
                        top_line_note="yield-weighted mean of ENG, ACVRL1 and SMAD4, a reporting average that no row prices; uncertainty is for that average")
SLOT_META["tp53"].update(scope_note=(
    "childhood surveillance only (birth to 18): the adult cancer benefit is not carried because its inputs mix genome-first penetrance "
    "with family-cohort ages"), max_age=1.0, age_refusal_reason=(
    "for a child past infancy, none: valued for a result at birth: most of the childhood-cancer benefit falls before school age (median diagnosis 35 months), so the "
    "newborn value is not shown for an older child"))


# ── analyst scenarios (ease ranks 51-90): per-consumer value with the payer cost apart ──
#: ease rank -> (inheritance, genes the engine reads, require_tokens, exclude_tokens, why it is not wired or None)
SCEN_META = {
    51: ("AD", ["KCNQ2"], [], [], None), 52: ("AD", ["COL5A1", "COL5A2"], [], [], None), 53: ("AR", ["PKHD1"], [], [], None),
    54: ("AD", ["RAI1"], [], [], None), 55: ("AR", ["CNGA3", "CNGB3", "GNAT2"], [], [], None), 56: ("AD", ["KMT2D"], [], [], None),
    57: ("AR", ["ATM"], [], [], None), 58: ("AD", ["PAX3", "MITF", "SOX10"], [], [], None),
    59: ("XL", ["CDKL5"], [], [], "X-linked: the engine has no male/female reading for this gene"),
    60: ("AD", ["EXT1", "EXT2"], [], [], None), 61: ("AR", ["DHCR7"], [], [], None), 62: ("AR", ["CDH23", "MYO7A", "USH2A"], [], [], None),
    63: ("AR", ["NPHP1", "NPHP3", "NPHP4"], [], [], None), 64: ("AR", ["AHI1", "CEP290", "TMEM67"], [], [], None),
    65: ("AR", ["COL7A1"], [], [], None), 66: ("AR", ["POLG", "SURF1"], [], [], None),
    67: ("AR", [], [], [], "the causal allele is a repeat expansion, which the short-variant screen cannot see"),
    68: ("AR", [], [], [], "common alleles are gene deletions, which the short-variant screen cannot see"),
    69: ("AD", [], [], [], "the causal change is a methylation or imprinting defect, which the short-variant screen cannot see"),
    70: ("AD", [], [], [], "the causal change is a methylation or imprinting defect, which the short-variant screen cannot see"),
    71: ("AD", [], [], [], "the causal allele is a repeat expansion, which the short-variant screen cannot see"),
    72: ("XL", [], [], [], "the causal allele is a repeat expansion on the X chromosome, which the short-variant screen cannot see"),
    73: ("AD", ["PKD1", "PKD2"], [], [], None),
    74: ("AD", [], [], [], "mitochondrial DNA: the engine reads nuclear variants only"),
    75: ("XL", ["DMD"], [], [], "X-linked: the engine has no male/female reading for this gene"),
    76: ("AR", ["ARSA"], [], [], None), 77: ("XL", ["ABCD1"], [], [], "X-linked: the engine has no male/female reading for this gene"),
    78: ("AR", ["SMN1"], [], [], None), 79: ("AR", ["RAG1", "RAG2", "ADA"], [], [], None), 80: ("AR", ["GAA"], [], [], None),
    81: ("AR", ["CFTR"], [], [], None), 82: ("AR", ["HBB"], ["SICKLE"], [], None),
    83: ("AR", ["HBB"], ["THALASSEMIA", "THALASSEMIA"], ["SICKLE"], None),
    84: ("AR", ["SLC22A5"], [], [], None), 85: ("AR", ["ACADM"], [], [], None), 86: ("AR", ["CYP21A2"], [], [], None),
    87: ("AR", ["PAH"], [], [], None), 88: ("AR", ["BTD"], [], [], None), 89: ("AR", ["GALT"], [], [], None), 90: ("AR", ["ACADVL"], [], [], None),
    # extension positions 101-110 (40-year horizon)
    101: ("AD", ["LDLR", "PCSK9"], [], [], None),        # APOB is left out: its truncations lower cholesterol and are not FH
    102: ("AD", ["RET"], ["MULTIPLE ENDOCRINE", "MEN2", "MEDULLARY", "PHEOCHROMOCYTOMA"], [], None),
    103: ("AD", ["MYBPC3", "MYH7"], ["HYPERTROPHIC"], [], None),
    104: ("AR", ["GALC"], [], [], None), 105: ("XL", ["IDS"], [], [], "X-linked: the engine has no male/female reading for this gene"),
    106: ("AR", ["GAMT"], [], [], None), 107: ("AR", ["BCKDHA", "BCKDHB", "DBT"], [], [], None), 108: ("AR", ["CBS"], [], [], None),
    109: ("AR", ["FAH"], [], [], None), 110: ("AR", ["PCCA", "PCCB"], [], [], None),
}
#: scenario rows whose gene already carries a priced adult value (FH, MEN2, HCM): the registry value is ADDED beside it
#: for a child and leaves the adult finding exactly as it was
ADDED_BESIDE = frozenset({101, 102, 103})


#: PARAMETER RESEARCH (2026-10-12): published values that replace an analyst scenario's assumed parameters, by ease rank and key:
#: {key: {value, low, high, tier, basis, price_year (costs)}}. Filled at the end of this module. The `analyst_scenario` block keeps the
#: analyst's stated parameters and results untouched (a record of what was assumed); the calculation slot is priced on the sourced values,
#: and its per-100,000 results are recomputed from them. A cost carries the year printed in its source and is restated to COST_YEAR.
SCEN_SOURCED: dict[int, dict[str, dict]] = {}
#: engine gates a researched scenario adds to its slot (ease rank -> slot fields), e.g. MLD's null-genotype gate (project decision 2026-10-12),
#: and a scope note the engine row carries (MSUD's priced zero, decision D-015)
SCEN_GATES: dict[int, dict] = {}


#: scenario parameter key -> the name its registry row carries
SCEN_PARAM_NAMES = {"yield_per_100k": "eligible children per 100,000 births", "sensitivity": "assay sensitivity",
                    "p_changed": "probability the genomic result changes action over newborn screening",
                    "p_avoid": "events avoided per changed action", "qaly_per_event": "QALYs lost per event", "cost_avoided": "payer cost avoided per event, USD",
                    "assay_cost": "incremental assay cost per birth, USD (not charged: sequencing is sunk)", "confirmation_cost": "confirmation cost per detected child, USD",
                    "action_cost": "incremental care cost per changed action, USD", "harms_cost": "other harms cost per 100,000 births, USD"}


#: an analyst assumption SCALED, not sourced (branch alignment, 2026-10-13): (ease rank, key) -> (factor, basis note); the row stays an assumption
SCEN_SCALE: dict[tuple[int, str], tuple[float, str]] = {}


def scenario_params(sc: dict) -> dict:
    """An analyst scenario's parameters with every sourced replacement applied (costs restated to COST_YEAR) and any scaled assumption.
    The threshold is the registry's (`LAMBDA`), not the $100,000 the analyst's sheet carries (decision D-038)."""
    src = SCEN_SOURCED.get(sc["ease_rank"], {})
    p = {**sc["parameters"], **{k: v["value"] * cost_factor(v.get("price_year")) for k, v in src.items()}, "lam": LAMBDA}
    for (rank, k), (factor, _note) in SCEN_SCALE.items():
        if rank == sc["ease_rank"] and k not in src:
            p[k] = p[k] * factor
    return p


def scenario_slot(c: dict) -> dict:
    """The calculation slot of an analyst scenario, per consumer: QALYs and the
    consumer's net benefit with full coverage assumed; the payer cost is reported apart.
    Sequencing is sunk, so the assay price is not charged. Harms are spread over the
    children the screen detects."""
    from risk.pediatric_registry import scenario_results
    sc = c["analyst_scenario"]
    src = SCEN_SOURCED.get(sc["ease_rank"], {})
    p = scenario_params(sc)
    inh, genes, req, exc, why = SCEN_META[sc["ease_rank"]]
    detected = p["yield_per_100k"] * p["sensitivity"]
    q = p["p_changed"] * p["p_avoid"] * p["qaly_per_event"]
    saved = p["p_changed"] * p["p_avoid"] * p["cost_avoided"]
    payer = p["confirmation_cost"] + p["p_changed"] * p["action_cost"] + p["harms_cost"] / detected - saved
    gr = re.search(r"NBK\d+", sc.get("clinical_source", ""))
    ctx = ([f"web:genereviews-{gr.group(0)}"] if gr else []) + ["web:hrsa-rusp-2025-12"]
    names = SCEN_PARAM_NAMES
    params = [{"name": names[k], "value": src[k]["value"], "tier": src[k]["tier"], "basis": src[k]["basis"], "sources": sources_of(src[k]["basis"]),
               "range": [src[k]["low"], src[k]["high"]], "replaces_analyst_value": sc["parameters"][k],
               **({"price_year": src[k]["price_year"]} if src[k].get("price_year") is not None else {})}
              if k in src else
              {"name": names[k], "value": p[k], "tier": "assumption",
               "basis": "analyst scenario assumption (the scenario file states every numeric parameter is an assumption)" + (
                   "; " + SCEN_SCALE[(sc["ease_rank"], k)][1] if (sc["ease_rank"], k) in SCEN_SCALE else "") + (
                   "; searched 2026-10-12, no credible published value: " + SCEN_SEARCHED[(sc["ease_rank"], k)]
                   if (sc["ease_rank"], k) in SCEN_SEARCHED else
                   "; not researched 2026-10-12 (by design): " + SCEN_BY_DESIGN[k]
                   if k in SCEN_BY_DESIGN and sc["ease_rank"] in SCEN_RESEARCHED_RANKS else ""),
               "sources": ["web:analyst-scenarios-2026-10-05"]} for k in names]
    return {
        "status": "modeled" if why is None else "modelled_not_wired", "inheritance": inh,
        "perspective": "the consumer, assuming full insurance coverage: net benefit counts QALYs only; the payer cost is reported apart and not charged",
        "horizon": f"{sc.get('horizon_years', 20)} years (as embedded in the scenario's QALY and cost units)", "routes": sc["ease_rank"] not in ADDED_BESIDE, "discount_rate": R, "cost_year": COST_YEAR, "time_unit": "year",
        "population": f"child identified with a true actionable genotype ({sc['branch']})", "comparator": "current state newborn screening and the existing clinical pathway",
        "intervention": "genomic result changing the action beyond newborn screening",
        "source": "analyst scenario, GenomeLens_Ranks51-90_HEOR_Calculation_Notes_2026-10-05.md" + (
            f"; {len(src)} of its {len(names)} parameters replaced by published or derived values (research 2026-10-12, "
            "docs/research/pediatric/param_research)" if src else ""),
        "printed": f"{round(q, 4)} QALY per consumer; payer cost ${payer:,.0f}", "genes": genes, "require_tokens": req, "exclude_tokens": exc,
        "conditional_context": "", "not_wired_reason": why, **SCEN_GATES.get(sc["ease_rank"], {}),
        "outputs": {"incremental_cost": round(payer, 2), "incremental_qaly": round(q, 4), "cost_to_individual": 0.0, "payer_cost": round(payer, 2),
                    "incremental_life_years": None, "icer": None, "net_monetary_benefit": round(q * LAMBDA, 2),
                    "net_monetary_benefit_full_cost": round(q * LAMBDA - payer, 2),
                    "uncertainty": ({"scenario_per_100k_births": scenario_results(p), "hypothetical": True,
                                     "analyst_results": sc["results"],
                                     "note": "recomputed on the sourced parameters; analyst_results is the analyst's stated reference case"}
                                    if src else {"scenario_per_100k_births": sc["results"], "hypothetical": True})},
        "parameters": params, "context_sources": ctx,
        "assumptions": [{"name": a["name"], "value": a["value"], "reason": a["basis"]} for a in params if a["tier"] == "assumption"],
    }


def slots() -> dict:
    """rank -> the registry calculation slot fields this model fills."""
    res = run()
    out = {}
    for name, r in res.items():
        m = SLOT_META[name]
        out[r["original_rank"]] = {
            "status": m.get("status", "modeled"),
            "perspective": ("the individual, assuming full insurance coverage of medical costs: the payer cost is recorded "
                            "beside the value and not charged to the person; household costs (food) are charged"),
            "horizon": "lifetime", "discount_rate": R, "cost_year": COST_YEAR, "time_unit": "year",
            "population": m.get("population") or f"carrier identified at birth by genomic screening ({name.replace('_', ' ')})",
            "comparator": m["comparator"], "intervention": m["intervention"],
            "source": "econ/pediatric_models.py first-pass economist model (inputs: data/pediatric_registry, ped inputs 2026-10-05)",
            "printed": (f"{r['qaly_per_carrier']} QALY to the child; payer cost ${r['payer_cost']:,.0f} per child with a reported result"
                        f" ({COST_YEAR} dollars); payer {'cost per QALY $' + format(round(r['payer_cost'] / r['qaly_per_carrier']), ',') if r['qaly_per_carrier'] > 0 and r['payer_cost'] > 0 else 'result: ' + (m.get('icer_label') or ('dominant (saves cost)' if r['qaly_per_carrier'] > 0 else 'no gain'))}"
                        f"; value to the person counts QALYs only (full coverage assumed), full-cost net benefit ${r['nmb_per_carrier']:,}; "
                        f"yield 1 in {1 / r['yield_per_birth']:,.0f}"),
            **({"inheritance": m["inheritance"]} if m.get("inheritance") else {}),
            "genes": m["genes"], "require_tokens": m["require_tokens"], "exclude_tokens": m.get("exclude_tokens", []),
            **({"activating_only": True} if m.get("activating_only") else {}),
            **({"lof_only": True} if m.get("lof_only") else {}),
            # a researched model may restrict the value to one sex, gate it on alleles, claim a pending row, or share a decision with an
            # adult value (hereditary hemochromatosis, 2026-10-13)
            **{k: m[k] for k in ("sex", "other_sex_reason", "allele_include", "allele_exclude", "claims_pending", "decision_key") if k in m},
            "conditional_context": m["conditional_context"],
            "not_wired_reason": m.get("not_wired_reason"),
            **({"scope_note": m["scope_note"]} if m.get("scope_note") else {}),
            **({"gene_not_wired": m["gene_not_wired"]} if m.get("gene_not_wired") else {}),
            **({"gene_context": m["gene_context"]} if m.get("gene_context") else {}),
            **({"max_age": m["max_age"], "age_refusal_reason": m["age_refusal_reason"]} if m.get("max_age") is not None else {}),
            "outputs": {"incremental_cost": r["cost_per_carrier"], "incremental_qaly": r["qaly_per_carrier"],
                        "cost_to_individual": r["cost_to_individual"], "payer_cost": r["payer_cost"],
                        "incremental_life_years": None,
                        "icer": (round(r["payer_cost"] / r["qaly_per_carrier"]) if r["qaly_per_carrier"] > 0 and r["payer_cost"] > 0 else None),
                        "icer_label": m.get("icer_label") or ("dominant: gains QALYs and saves payer cost" if r["qaly_per_carrier"] > 0 and r["payer_cost"] <= 0 else
                                       "payer cost per QALY gained" if r["qaly_per_carrier"] > 0 else "no QALY gain"),
                        "icer_basis": "payer cost per QALY gained at the base case, descriptive; sensitivity and break-even analyses are in uncertainty",
                        **({"top_line_note": m["top_line_note"]} if m.get("top_line_note") else {}),
                        "net_monetary_benefit": r["nmb_individual"], "net_monetary_benefit_full_cost": r["nmb_per_carrier"],
                        "net_monetary_benefit_basis": ("QALY x 100,000 USD less the cost the INDIVIDUAL bears (zero under full coverage): a measure of the person's "
                                                       "health gain, NOT a cost-effectiveness result; the full-cost line charges the payer cost"),
                        "uncertainty": {"one_way": r["one_way"], "psa_individual": r["psa"], "psa_full_cost": r["psa_full_cost"],
                                        **({"by_gene": r["by_gene"]} if "by_gene" in r else {}),
                                        "value_per_newborn": r["value_per_newborn_individual"],
                                        "value_per_newborn_full_cost": r["value_per_newborn_screened"]}},
            **({"by_gene": {g: {"incremental_qaly": x["qaly"], "incremental_cost": x["cost"], "payer_cost": x["cost"], "cost_to_individual": 0.0,
                                "icer": (round(x["cost"] / x["qaly"]) if x["qaly"] > 0 and x["cost"] > 0 else None),
                                "net_monetary_benefit_full_cost": x["nmb_full_cost"]}
                            for g, x in r["by_gene"].items()}} if "by_gene" in r else {}),
            "assumptions": [{"name": k, "value": v["value"], "reason": v["basis"]}
                            for k, v in r["parameters"].items() if v["tier"] == "assumption"],
            "parameters": [{"name": k, "value": v["value"], "tier": v["tier"], "basis": v["basis"], "sources": sources_of(v["basis"]),
                            **({"price_year": v["price_year"]} if "price_year" in v else {})}
                           for k, v in r["parameters"].items()],
            "cost_restatement": (f"costs with a price_year are restated to {COST_YEAR} dollars (BLS CPI-U medical care) inside the model; "
                                 "value is the number printed in the source" if name in PRICE_YEARS else
                                 "legacy model: costs are NOT restated; price years are mixed or unstated"),
        }
    return out


# ── RARE-DISEASE WAVE 1 (2026-10-12) ──
#: Registered LAST, after every pass above, so that `_apply_gap_closure`, `_repair_ranges`, `_stamp_price_years`, `_revise_round2` and
#: `_revise_round3` (which edit models by name and reset ranges) never touch these seven models. The module imports its helpers from
#: `pediatric_models_base`, never from this module (no import cycle); its `register` writes the models into this module's tables.
from econ.research import pediatric_models_wave1 as _wave1  # noqa: E402

#: Registered in script mode too (`python3 -m econ.research.pediatric_models`): the script then prints the same models and research
#: revisions an import gives. (It used to skip both satellites and print only the 21 base models.)
_wave1.register(sys.modules[__name__])


# ── HEREDITARY HEMOCHROMATOSIS (2026-10-13): the registry's 111th condition (project request), a researched model registered after wave 1 ──
from econ.research import pediatric_models_hh as _hh  # noqa: E402

_hh.register(sys.modules[__name__])


# ── PARAMETER RESEARCH (2026-10-12): published values for the assumption-tier parameters of the priced models ──
#: The assumptions were ranked by their swing in the person's value over each model's own one-way range
#: (tools/rank_pediatric_assumptions.py; docs/research/pediatric/param_research/ranking.md) and researched top-down in batches of about ten
#: conditions. Runs AFTER the wave-1 import so that no earlier pass (which edits models by name and resets ranges) undoes it. Tiers move
#: only where a printed source supports the value; a parameter searched without a credible published value stays an assumption and its
#: basis records what was searched. Every PMID was resolved through NCBI E-utilities and its number read in the abstract or open full text
#: (sources that could not be opened are labeled owner-attested). Notes per batch: docs/research/pediatric/param_research/batchN.md.
RESEARCHED_2026_10_12: dict[str, dict[str, dict]] = {}


def _research(model: str, name: str, value, tier: str, basis: str, rng: tuple | None = None, psa: tuple | None = None,
              price_year: int | None = None, record: dict | None = None):
    """Replace one parameter with a sourced value. The one-way range is `rng` (or the old range widened to contain the new base);
    the PSA range is `psa` (or the old one, clamped to contain the base). A price year must be one the engine's index covers
    (`cost_factor` raises otherwise); a legacy model's costs that carry no year are still not restated, and one that carries a year is
    (`restate`). `record` is the dated research record the replacement is filed in (RESEARCHED_2026_10_12 unless a later batch names
    its own)."""
    base = MODELS[model][1]
    old = base[name]
    if price_year is not None:
        cost_factor(price_year)         # raises when the index does not cover the year
    REPLACED.setdefault(model, {})[name] = {"was": old["value"], "was_tier": old["tier"], "now": value, "tier": tier}
    (RESEARCHED_2026_10_12 if record is None else record).setdefault(model, {})[name] = {
        "was": old["value"], "was_tier": old["tier"], "now": value, "tier": tier}
    base[name] = _P(value, tier, basis, price_year=price_year)
    if price_year is not None and model in PRICE_YEARS:
        PRICE_YEARS[model][name] = price_year
        PRICE_YEAR_UNSTATED[model] = tuple(k for k in PRICE_YEAR_UNSTATED.get(model, ()) if k != name)
    for table, new in ((RANGES, rng), (PSA_RANGES, psa)):
        rows = table.get(model, [])
        cur = next(((a, b) for k, a, b in rows if k == name), None)
        if new is None and cur is None:
            continue
        lo, hi = new if new is not None else cur
        lo, hi = min(lo, hi, value), max(lo, hi, value)
        table[model] = [r for r in rows if r[0] != name] + [(name, lo, hi)]
    # the one-way range must contain the PSA range (the all-model guard in test_pediatric_models)
    ow = next(((a, b) for k, a, b in RANGES.get(model, []) if k == name), None)
    ps = next(((a, b) for k, a, b in PSA_RANGES.get(model, []) if k == name), None)
    if ow and ps and (ps[0] < ow[0] or ps[1] > ow[1]):
        RANGES[model] = [r for r in RANGES[model] if r[0] != name] + [(name, min(ow[0], ps[0]), max(ow[1], ps[1]))]


def _searched(model: str, name: str, note: str):
    """Keep an assumption and record what was searched for it."""
    p = MODELS[model][1][name]
    assert p["tier"] == "assumption", (model, name)
    p["basis"] = p["basis"] + "; searched 2026-10-12, no credible published value: " + note


def _scen(rank: int, key: str, value, low, high, tier: str, basis: str, price_year: int | None = None):
    """A sourced replacement for one analyst-scenario parameter (see SCEN_SOURCED)."""
    assert tier in ("published", "derived", "proxy_published") and low <= value <= high, (rank, key)
    if ("CY2026" in basis or "CMS" in basis) and "[web:cms" not in basis:
        basis = basis + " [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]"
    if "gnomAD" in basis and "[web:gnomad" not in basis:
        basis = basis + " [web:gnomad-v4]"
    basis = basis.replace("(script and raw output in this folder)", "(script: docs/research/pediatric/param_research/batch3_gnomad/)")
    basis = basis.replace("(script in this folder)", "(script: docs/research/pediatric/param_research/batch3_gnomad/)")
    SCEN_SOURCED.setdefault(rank, {})[key] = {"value": value, "low": low, "high": high, "tier": tier, "basis": basis,
                                              **({"price_year": price_year} if price_year is not None else {})}


#: analyst-scenario parameters searched without a credible published value: (ease rank, key) -> what was searched
SCEN_SEARCHED: dict[tuple[int, str], str] = {}
#: scenario conventions that are not literature quantities, so a researched scenario keeps them and says why
SCEN_BY_DESIGN = {"yield_per_100k": "the scenario's standardization (1 true actionable child per 100,000 births), not an estimate",
                  "assay_cost": "never charged: the sequencing is sunk"}
#: ease ranks of the scenarios researched so far (their every assumption carries a search or by-design note)
SCEN_RESEARCHED_RANKS: set[int] = set()
#: registry ids researched so far, by batch
RESEARCH_BATCHES: dict[int, tuple[str, ...]] = {}


def _not_researched(model: str, name: str, reason: str):
    """Keep an assumption that is a method convention, a policy weight or a decision age, and say so."""
    p = MODELS[model][1][name]
    assert p["tier"] == "assumption", (model, name)
    p["basis"] = p["basis"] + "; not researched 2026-10-12 (by design): " + reason


def _relabel(model: str, name: str, tier: str, quote: str):
    """Change a parameter's TIER only (value, price year and ranges unchanged), quoting the printed figure that justifies it."""
    p = MODELS[model][1][name]
    RESEARCHED_2026_10_12.setdefault(model, {})[name] = {"was": p["value"], "was_tier": p["tier"], "now": p["value"], "tier": tier,
                                                         "relabel_only": True}
    p["tier"] = tier
    p["basis"] = quote + "; " + p["basis"]


def _relabel_printed():
    """project tier check (2026-10-12). (1) Every `derived` parameter of a priced model was checked against its cited source: where the
    source PRINTS the value itself, the label is `published`. (2) Every `assumption` that cites literature (106) was checked for whether its
    value is computable from that source; where the source prints it, `published`; where only a modeling choice, a judgment between
    printed anchors or a round-3 downgrade stands behind it, it stays an assumption. The sweep and its reasons are in
    docs/research/pediatric/param_research/tier_check_2026-10-12.md."""
    _relabel("marfan", "manifest_fraction", "published",
             "printed: 'For subjects with FBN1 P/LP variants, 14/41 (34%) had a MFS diagnosis or highly suggestive features' (PMID 32989268 abstract)")
    _relabel("stickler", "p_rd", "published",
             "printed: 'Retinal detachment was present in 229 of 491 (47%) patients with COL2A1 Stickler syndrome' (PMID 40825394 abstract)")
    _relabel("stickler", "t2_p_rd", "published",
             "printed: '51 of 182 (28%) patients with COL11A1 Stickler syndrome' had retinal detachment (PMID 40825394 abstract)")
    _relabel("aadc", "u_cap_uk", "published",
             "printed: UK time trade-off utility 'walking with assistance 0.73' (PMID 34897562 abstract)")
    _relabel("aadc", "disc", "published",
             "printed: 'Outcomes were discounted (3%); costs were reported in 2024 US dollars' in the US eladocagene exuparvovec model "
             "(Zhang 2026, PMID 40991122 abstract)")
    _relabel("rpe65", "disc", "published",
             "printed: Table 1 of the voretigene model 'Discount rate, annual, costs, % 3.0' and 'utilities, % 3.0', citing Sanders 2016 "
             "(PMID 31318398, open full text PMC6646972)")


def _research_batch1():
    """Batch 1 (ranks 1-10 by influence): CTX, AADC, MEN2, retinoblastoma, RPE65, MLD, Dravet, VHL, GLUT1, KCNQ2. Research records:
    docs/research/pediatric/param_research/batch1.md and the two agent files beside it."""
    # ── analyst scenarios ──
    # MEN2 (ped102, ease rank 102)
    _scen(102, "sensitivity", 0.983, 0.95, 1.0, "published",
          "a RET germline mutation was found in 115/117 (98.3%) clinically hereditary MTC cases (Elisei 2019, PMID 31510104); the high-risk "
          "alleles are gain-of-function missense changes, which short-variant calling reads")
    _scen(102, "p_changed", 0.28, 0.21, 0.57, "derived",
          "share of high-risk RET carriers the current pathway (family cascade) would not find before the prophylactic-surgery age = "
          "0.84 x 0.16 + 0.16 x 0.92: codon-634 index patients were 16% of carriers in the latest German period (Machens 2015, PMID 25946031); "
          "MEN2B 68 of 75 de novo (Raue 2018, PMID 29077903) and 318 of 338 operated after age 1 (Castinetti 2019, PMID 30660595), mean 0.92; "
          "MEN2B weight 0.16 = highest-risk share of operated high-risk patients, 21/141 and 26/156 (PMID 31145454, PMID 39285761), a referral "
          "mix, not a birth mix; low 0.21 with the GeneReviews 50% MEN2B de novo share (PMID 20301434), high 0.57 with the earliest German index "
          "share of 50%")
    _scen(102, "action_cost", 13_500.0, 11_232.0, 19_441.0, "proxy_published",
          "pediatric thyroidectomy in 47 US children's hospitals, $11,232 without and $19,441 with complications at a 27.7% complication rate: "
          "0.723 x 11,232 + 0.277 x 19,441 = $13,506 (Jiang 2022, PMID 36274324; 2009-2019 data, price year not stated, not restated); all "
          "indications, not MEN2; symptom-led care also ends in thyroidectomy, so this is the gross surgical cost, and earlier calcitonin "
          "surveillance and levothyroxine are not priced")
    SCEN_SEARCHED.update({
        (102, "p_avoid"): ("thyroidectomy before age 1 gave long-term remission in 15 of 18 MEN2B patients vs 47 of 318 later (Castinetti 2019, "
                           "PMID 30660595) and cured all 52 prophylactically operated children (Raue 2024, PMID 39285761), about 0.88 on a "
                           "NON-CURE event; not used because qaly_per_event and cost_avoided are scaled to MTC death and no QALY per non-cured "
                           "MTC exists; MTC-specific death HR 0.35 (95% CI 0.07-1.74, not significant) for MEN2B surgery before age 1"),
        (102, "qaly_per_event"): "no MTC or MEN2 utility exists (Tappenden 2019, PMID 30821231); MEN2B MTC caused 22 deaths (29%) at a mean age of 22.9 (Raue 2018, PMID 29077903)",
        (102, "cost_avoided"): "no US cost per advanced MTC; selpercatinib CAD 11,172-14,896 per 28 days (CADTH, PMID 38620340) prices only the advanced tail",
        (102, "confirmation_cost"): "visits price at CPT 99204 $177.36 (CY2026 PFS); the calcitonin, CEA, metanephrine and RET confirmation lab rates were not retrieved",
        (102, "harms_cost"): ("permanent hypoparathyroidism in 16% of children after prophylactic thyroidectomy (Morard 2026, PMID 42565336) is a harm of "
                              "the action, not a false-positive cost; no false-positive cost found"),
    })
    # MLD (ped074, ease rank 76)
    _scen(76, "sensitivity", 0.86, 0.75, 1.0, "derived",
          "early-onset infants a P/LP-only screen would report: 6 of 7 presymptomatic early-onset screen-detected infants in the German/Austrian "
          "pilot (one carried a VUS in trans, Laugwitz 2026, PMID 42834411, open full text); all 21 clinically diagnosed patients were confirmed "
          "by sequencing (Chen 2018, PMID 30057904)")
    _scen(76, "p_changed", 0.64, 0.34, 0.68, "derived",
          "share of early-onset children whose care the result changes = births in states not screening MLD x not already known through an "
          "affected sibling = 0.945 x 0.68: MLD joined the RUSP on 2025-12-16 [web:fedreg-2025-23574] and in 2026 only New York screens every "
          "newborn, about 200,000 of 3,628,934 US births [web:nysdoh-mld-2025] [web:cdc-nchs-births-2024]; 32% of early-onset patients are "
          "detected through family history (manufacturer estimate printed by ICER 2023 [web:icer-mld-2023]); low 0.34 if half of births are "
          "screened as states adopt the RUSP (an assumed adoption level)")
    _scen(76, "p_avoid", 0.83, 0.70, 0.94, "published",
          "severe-motor-impairment-free survival 0.83 by age 7, stable to year 12, after atidarsagene autotemcel in presymptomatic "
          "late-infantile MLD, while every natural-history late-infantile patient reached GMFC-MLD 5 by 4.5 years (ICER 2023 [web:icer-mld-2023], "
          "from Fumagalli 2022, PMID 35065785); late-infantile because the engine prices only null/null genotypes (SCEN_GATES); high 0.94 = "
          "share keeping locomotion at last follow-up")
    _scen(76, "qaly_per_event", 13.4, 11.1, 17.3, "derived",
          "ICER 2023 discounted lifetime QALYs in presymptomatic late-infantile MLD, arsa-cel 18.87 (27.56 discounted life-years) vs usual "
          "care -0.64 [web:icer-mld-2023], truncated to the 20-year horizon (18.87 / 27.56 x 15.3 discounted years + 0.64 = 11.1) and divided "
          "by p_avoid 0.83; high 17.3 undiscounted; ICER's usual-care utilities are negative in late GMFC states, which raises the loss")
    _scen(76, "cost_avoided", 572_000.0, 475_000.0, 572_000.0, "derived",
          "net non-drug cost offset per treated late-infantile child, ICER 2023 (2023 USD, 3%, lifetime): usual care $1,081,000 vs arsa-cel "
          "$3,406,000 including $2,800,000 drug, so $606,000 non-drug [web:icer-mld-2023]: $475,000, divided by p_avoid 0.83; netted so the "
          "treated arm's own non-drug costs are not omitted", price_year=2023)
    _scen(76, "action_cost", 4_250_000.0, 2_800_240.0, 4_250_000.0, "published",
          "Lenmeldy (atidarsagene autotemcel) US wholesale acquisition cost $4.25 million for the one-time treatment [web:biospace-lenmeldy-2024]; "
          "ICER's placeholder price $2,800,240 [web:icer-mld-2023]; outcomes-based net prices are not public", price_year=2024)
    SCEN_SEARCHED.update({
        (76, "confirmation_cost"): "the confirmatory bundle is leukocyte ARSA activity, urinary sulfatides and infant and parental genotyping (Laugwitz 2026, PMID 42834411); no US price found",
        (76, "harms_cost"): ("no false positives among 359,282 biochemically screened newborns and 2 of 9 positives predicted late-onset and placed under "
                             "surveillance (Laugwitz 2026, PMID 42834411); a genome-first screen's harms (pseudodeficiency, VUS, late-onset genotypes) "
                             "are not priced anywhere found"),
    })
    SCEN_GATES[76] = {
        "null_genotype_only": True,
        "population": "child with two null (truncating) ARSA alleles, the genotype that predicts late-infantile MLD",
        "genotypes_not_priced": ("an ARSA genotype with a missense, splice-region or other non-truncating allele, or a compound heterozygote "
                                 "whose second allele is not listed: not priced, because the genotype does not establish the early-onset "
                                 "form for which gene therapy is indicated (null/null predicts late-infantile; null/non-null is associated "
                                 "with juvenile and non-null/non-null with adult onset, Gieselmann 2010, PMID 20571983); about 5-25% of MLD "
                                 "births are later-onset (ICER 2023). The gate also leaves unpriced early-onset children whose null allele "
                                 "is a missense change and early-juvenile null/non-null children, so it under-prices rather than over-prices"),
    }
    # KCNQ2 (ped047, ease rank 51)
    _scen(51, "sensitivity", 0.97, 0.90, 1.0, "derived",
          "37 of 38 genetically confirmed KCNQ2 neonatal-epilepsy children carried small variants (29 missense, 8 truncating); 1 had a 20q "
          "deletion (Jadhav 2026, PMID 42081271, open full text)")
    SCEN_SEARCHED.update({
        (51, "p_changed"): ("83% of US neonates with epileptic encephalopathy had genetic testing (Shellhaas 2017, PMID 28733343) and 31 of 37 KCNQ2 "
                            "children in an older cohort were diagnosed more than 30 days after onset (Jadhav 2026, PMID 42081271): bounds 0.17-0.84, "
                            "no current US share"),
        (51, "p_avoid"): ("severe-profound delay in 0 of 6 promptly diagnosed vs 13 of 31 later-diagnosed children (Jadhav 2026, PMID 42081271), too "
                          "small and confounded to set it; early sodium-channel blockers were associated with more milestones (Millevert 2026, PMID 42610455)"),
        (51, "qaly_per_event"): "no KCNQ2 or neonatal epileptic-encephalopathy utility found",
        (51, "cost_avoided"): ("first-year readmission days 7 vs 0 after later vs prompt diagnosis (Jadhav 2026, PMID 42081271); KCNT1 epileptic "
                               "encephalopathy first-year cost $154,389 (Abuhl 2026, PMID 42015153), a proxy for severe disease only"),
        (51, "confirmation_cost"): "a visit prices at CPT 99204 $177.36 (CY2026 PFS); the KCNQ2 test and EEG were not priced",
        (51, "action_cost"): "first-line sodium-channel blockers are generic (Pisano 2015, PMID 25880994); no cost of the action found",
        (51, "harms_cost"): "genotype separates epileptic encephalopathy from self-limited epilepsy only partly (Goto 2019, PMID 31418850); no harms cost found",
    })

    # ── researched models ──
    _research("retinoblastoma", "death_preventable_share", 0.62, "published",
              "PreEMPT model, RB1 row of Table 2: cancer deaths before age 20 change by -62.2% (95% UI -37.5 to -92.9) with surveillance from a "
              "birth result vs usual care (Yeh 2021, PMID 33767345, open full text); a model output assuming full adherence; the 3 Michigan deaths "
              "behind rb_death_risk were retinoblastoma deaths, which an exam schedule can act on (PMID 42586985)",
              rng=(0.0, 0.929), psa=(0.375, 0.929))
    _research("retinoblastoma", "surveillance_cost", 59_313.0, "derived",
              "AAOOP schedule (Kamihara 2017 Table 1, PMID 28674118): 25 examinations under anesthesia (monthly from 8 weeks to 12 months, "
              "every 2 months to age 2, 3 months to 3, 4 months to 4, 6 months to 5) and 8 office examinations to age 8; each EUA = CPT 92018 "
              "$135.11 + anesthesia 00140 $125.47 + hospital outpatient C-APC 5503 $2,206.41, office 92004 $146.41 once and 92014 $124.79 x 7 "
              "(2024 Medicare national average allowed [web:cms-physician-by-service-2024] [web:cms-outpatient-by-service-2024]); undiscounted "
              "$62,695, present value at birth at 3% $59,313; a gross cost: the PSA floor $27,886 assumes post-diagnosis examinations happen in "
              "usual care too", psa=(27_886.0, 62_695.0), price_year=2024)
    _research("retinoblastoma", "counselling_cost", 362.56, "derived",
              "known-variant RB1 confirmation CPT 81403 $185.20 (CY2026 CLFS, as recorded in the ped092 inputs; CLFS amounts rest on 2016 "
              "private-payer data) + new-patient visit CPT 99204 $177.36 (CY2026 PFS) [web:repo-cms-rates-md] [web:cms-clfs-2026]; genetic "
              "counseling 96041 has no Medicare rate", psa=(177.36, 500.0), price_year=2026)
    # ONE CODE, ONE PRICE WITHIN A MODEL (review F17, 2026-10-16): Dravet's monitoring bundle prices 99204 at the CY2024 national average
    # allowed amount ($160.28), so its confirmation does too. WAS $362.56 at CY2026 rates (81403 $185.20 CLFS + 99204 $177.36 PFS fee).
    _research("dravet", "confirmation_cost", 345.22, "derived",
              "known-variant SCN1A confirmation CPT 81403 $184.94 + new-patient visit CPT 99204 $160.28, CY2024 Medicare national average "
              "allowed amounts (office rows; the laboratory is paid globally there), the prices Dravet's monitoring bundle uses "
              "[web:cms-physician-by-service-2024]. The CY2026 CLFS and PFS fee-schedule rates would give $362.56",
              psa=(160.28, 500.0), price_year=2024)
    _research("aadc", "ae_qaly_loss", 0.01, "published",
              "adverse events -0.01 QALY in the US eladocagene exuparvovec model (Zhang 2026 Table 3, PMID 40991122, open full text); that model "
              "starts at treatment, when the events occur, so the figure is in effect undiscounted, and aadc() discounts it to birth from a_s")
    _research("aadc", "c_ae", 8_365.0, "published",
              "adverse-event costs $8,365 per treated child (dyskinesia 2,394, pneumonia 2,385, gastrointestinal 1,952 and others), discounted at "
              "3% from the start of treatment (when the events occur, so in effect undiscounted), 2024 US dollars, US eladocagene exuparvovec model "
              "(Zhang 2026 Table 3, PMID 40991122, open full text); aadc() discounts it to birth from a_s", price_year=2024)
    _research("rpe65", "c_admin", 10_568.0, "derived",
              "bilateral subretinal surgery priced as the voretigene model priced it (vitrectomy plus the hospital procedure payment, Johnson 2019, "
              "PMID 31318398): per eye CPT 67036 $1,158.35 + C-APC 5492 $3,971.72 + anesthesia 00145 $154.05 = $5,284.12, two eyes $10,568 (2024 "
              "Medicare national average allowed [web:cms-physician-by-service-2024] [web:cms-outpatient-by-service-2024]); adult Medicare rates, "
              "a children's-hospital price would be higher", psa=(4_535.0, 13_688.0), price_year=2024)

    # ── kept as assumptions: what was searched ──
    for model, name, note in (
        ("ctx", "qaly_gain", "the EDSS route (UK MS utilities, Heather 2023, PMID 37324245, on the CTX disability course) gives 1.2-2.7 but omits "
                             "excess mortality and cognitive decline; no CTX utility or cost-effectiveness study"),
        ("ctx", "counselling_cost", "plasma sterol panel CPT 82542 $24.09 + visit 99204 $177.36 = $201.45, but the panel-to-code mapping could not be "
                                    "read on the laboratory's page (HTTP 403), so the value is not replaced"),
        ("retinoblastoma", "qaly_loss_per_enucleation", "no utility for unilateral vision loss in a child; 0.037 a year (this repo's Stickler value) to "
                                                        "0.15 a year (adult time trade-off) brackets 1.07-4.36 discounted QALYs"),
        ("retinoblastoma", "qaly_loss_per_death", "the US 2023 life table at 3% gives 28.1 discounted years to birth for a death near age 2, so "
                                                  "0.9 x 28.1 = 25.3 confirms the value; the 0.9 factor and the age at death are assumed"),
        ("dravet", "utility_gain_per_year", "neighboring seizure-state utilities differ by 0.088-0.253 (Lo 2021, PMID 34774333), the gain of one "
                                            "year of earlier treatment is not measured"),
        ("dravet", "preventable_share", "4 of 17 deaths were from status epilepticus (Cooper 2016, PMID 27810515), a ceiling of 0.24; no study of "
                                        "deaths prevented by earlier diagnosis"),
        ("dravet", "drug_cost_year", "cannabidiol at 10-20 mg/kg/day for an 11.45 kg child at the Medicaid 2024 price of $15.75 per mL gives $6,580-"
                                     "13,159 [web:medicaid-sdud-2024]; which drug is started is the modeler's choice, so the value is not replaced"),
        ("dravet", "monitoring_cost", "EEG 95819 + 99204 + 2 x 99214 at 2024 Medicare gives about $840 (534-1,079); the visit count is assumed"),
        ("glut1", "efficacy_share", "no early-versus-late diet study gives an effect size: seizure control did not correlate with age at diet start "
                                    "(Klepper 2026, PMID 41830506); earlier diet correlated with better outcomes on some measures in 13 patients "
                                    "(Alter 2015, PMID 24789115)"),
        ("glut1", "counselling_cost", "confirmation needs lumbar puncture and SLC2A1 analysis (Klepper 2020, PMID 32913944); only the 99204 visit "
                                      "($177.36) was priced"),
        ("vhl", "morbidity_qaly_loss", "no VHL utility study or surveillance cost-effectiveness model; vision impairment in 28-53% of eyes with "
                                       "retinal hemangioblastoma (Hajjaj 2020, PMID 32003155) describes the morbidity, not the QALY loss"),
        ("aadc", "c_workup", "a Medicare floor of about $778 (lumbar puncture, CSF and plasma tests, visit) omits infant sedation, the facility fee and "
                             "specialty-laboratory list prices"),
        ("aadc", "c_odyssey", "the closest figure is a diagnostic-odyssey cost of up to $19,100 in children with neurodevelopmental disorders (Soden "
                              "2014, PMID 25473036), no price year"),
        ("aadc", "p_confirm", "time-boxed search found no false-positive rate for genomic DDC calls"),
        ("aadc", "p_ind", "time-boxed search found no new phenotype series"),
        ("aadc", "k_age", "time-boxed search found no printed slope of benefit on age at treatment"),
        ("aadc", "lag", "time-boxed search found no new time-to-response figure"),
        ("aadc", "anxiety_qaly_loss", "no measure of parental anxiety after a presymptomatic result"),
        ("rpe65", "durability", "the effect is sustained to 7.5 years in the phase 1 follow-up and 3 years in the US real-world study; neither covers "
                                "a lifetime"),
        ("rpe65", "p_accept", "time-boxed search found no uptake study"),
        ("rpe65", "p_u_treat", "time-boxed search found no new usual-care diagnosis share"),
        ("rpe65", "c_workup", "no per-infant confirmation cost found"),
        ("rpe65", "c_ae", "no cost of treatment complications found"),
        ("rpe65", "p_confirm", "no published false-positive or phasing-failure rate for genomic RPE65 calls"),
        ("rpe65", "p_ind", "time-boxed search found no new genotype-phenotype series"),
        ("rpe65", "d_child", "no pediatric utility for night-vision or mobility gains"),
        ("rpe65", "harm_early", "chorioretinal atrophy in 24 of 87 treated patients (27%), typically within a year (PMID 42486371), with no "
                                "age-specific excess risk printed"),
        ("rpe65", "ae_qaly_loss", "no measured utility effect of the surgical adverse events (95% any, 82% mild, PMID 42486371)"),
        ("rpe65", "anxiety_qaly_loss", "no measure of anxiety after a presymptomatic result"),
        ("rpe65", "p_late_treat", "no registry share of missed children treated late"),
        ("rpe65", "f_late", "no age-stratified effect size"),
        ("rpe65", "k_vf_loss", "arithmetic on printed numbers, but its reading as effect lost per year of delay is an assumption (owner "
                               "decision, see tier_check_2026-10-12.md); inert at base (w_vf 0)"),
    ):
        _searched(model, name, note)
    for model, name, reason in (
        ("ctx", "start_age", "a decision age (treatment after a birth result), not a literature quantity"),
        ("ctx", "horizon", "a method convention"), ("vhl", "horizon", "a method convention"),
        ("rpe65", "horizon", "a method convention (lifetime)"), ("aadc", "horizon", "a method convention (lifetime, as in Zhang 2026)"),
        ("rpe65", "a_s", "a decision age set from the label floor and scheduling"), ("aadc", "a_s", "a decision age set from the label and trials"),
        ("rpe65", "w_vf", "a round-3 policy weight (base 0); an owner decision"), ("aadc", "w_uk", "a round-3 policy weight (base 0); an owner decision"),
        ("aadc", "w_care", "a perspective choice (the individual child; base 0)"),
    ):
        _not_researched(model, name, reason)
    SCEN_RESEARCHED_RANKS.update({102, 76, 51})
    RESEARCH_BATCHES[1] = ("ped048", "ped093", "ped102", "ped044", "ped069", "ped074", "ped039", "ped070", "ped058", "ped047")


#: CY2026 Medicare amounts cited by the confirmation bundles (project-approved download 2026-10-12; rows vendored in
#: docs/research/pediatric/param_research/cms_cy2026_cited_rows.csv): CLFS national rates (they rest on 2016 private-payer data) and PFS
#: non-facility total RVU x the non-QPP conversion factor $33.4009
CMS26 = {"81403": 185.20, "81404": 274.83, "81405": 301.35, "81329": 137.00, "82657": 22.17, "82542": 24.09, "82308": 26.79, "82378": 18.96,
         "83835": 16.94, "80061": 13.39, "82550": 6.51, "82105": 16.77, "82784": 9.30, "86355": 37.73, "86357": 37.73, "86360": 46.98,
         "82945": 3.93,
         "99204": round(5.31 * 33.4009, 2), "93306": round(5.89 * 33.4009, 2), "93000": round(0.46 * 33.4009, 2),
         "95819": round(14.44 * 33.4009, 2), "62270": round(4.94 * 33.4009, 2)}


def _bundle(items) -> float:
    return round(sum(CMS26[c] * n for c, n in items), 2)


def _bundle_text(items) -> str:
    return " + ".join(f"{n} x {c} ${CMS26[c]:,.2f}" if n != 1 else f"{c} ${CMS26[c]:,.2f}" for c, n in items)


_CMS_TOKENS = "[web:cms-clfs-2026] [web:cms-pfs-2026-rvu]"
#: scenarios whose confirmatory work-up is printed by a cited source (MLD: Laugwitz 2026; Krabbe: Ream 2025)
_CITED_WORKUP = frozenset({76, 104})


def _research_confirmation_costs():
    """Confirmation costs of the researched scenarios and models, priced from the CY2026 CLFS and PFS, one of each test (known-variant
    confirmation is CPT 81403 and the parents' targeted tests are 81403 each). Only the MLD (Laugwitz 2026) and Krabbe (Ream 2025) bundles
    follow a cited work-up; every other bundle's composition is assumed, and its basis says so. The tier is `derived` (arithmetic on the
    fee schedules), the batch-1 convention for 81403 + 99204."""
    bundles = {
        102: ([("81404", 1), ("82308", 1), ("82378", 1), ("83835", 1), ("99204", 2)],
              "RET hotspot confirmation (81404 lists RET common variants, M918T, A883F), calcitonin, CEA and plasma metanephrines, genetics and "
              "endocrine visits"),
        76: ([("82657", 1), ("82542", 1), ("81405", 1), ("81403", 2), ("99204", 1)],
             "leukocyte ARSA activity, urinary sulfatides, ARSA sequencing of the infant (81405 lists ARSA full gene) and targeted tests of both "
             "parents, the confirmatory bundle of the German/Austrian pilots (Laugwitz 2026, PMID 42834411)"),
        51: ([("81403", 3), ("95819", 1), ("99204", 1)],
             "known-variant KCNQ2 confirmation, parental tests for de novo status, a baseline EEG and a neurology visit"),
        104: ([("82657", 1), ("82542", 1), ("81403", 3), ("99204", 1)],
              "GALC activity, psychosine, confirmation of the infant's variants and parental tests (the confirmatory steps in Ream 2025, PMID 40074005)"),
        80: ([("82657", 1), ("82550", 1), ("81403", 3), ("93306", 1), ("93000", 1), ("99204", 1)],
             "GAA activity, CK, variant confirmation with parental tests, echocardiogram and ECG for cardiomyopathy, a visit"),
        78: ([("81329", 3), ("81403", 1), ("99204", 1)],
             "SMN1/SMN2 dosage in the child and both parents (the deletion allele) and targeted confirmation of the point mutation, a visit"),
        57: ([("82105", 1), ("82784", 3), ("86360", 1), ("86355", 1), ("86357", 1), ("81403", 3), ("99204", 1)],
             "alpha-fetoprotein, IgG/IgA/IgM, T/B/NK lymphocyte subsets, variant confirmation with parental tests, a visit"),
        103: ([("81403", 1), ("93306", 1), ("93000", 1), ("99204", 1)],
              "known-variant confirmation, echocardiogram, ECG and a cardiology visit"),
        101: ([("80061", 1), ("81403", 1), ("99204", 1)], "lipid panel, known-variant confirmation and a visit"),
    }
    for rank, (items, what) in bundles.items():
        v = _bundle(items)
        SCEN_SEARCHED.pop((rank, "confirmation_cost"), None)
        _scen(rank, "confirmation_cost", v, round(v * 0.75, 2), round(v * 1.5, 2), "derived",
              f"{what}: {_bundle_text(items)} = ${v:,.2f} (CY2026 Medicare: CLFS national rates, which rest on 2016 private-payer data, and PFS "
              f"non-facility RVU x $33.4009) {_CMS_TOKENS}; a Medicare payer rate, one of each test; range 0.75-1.5x"
              + ("" if rank in _CITED_WORKUP else "; bundle composition assumed (one of each test)"), price_year=2026)
    for model, name, items, what in (
        ("tsc", "counselling_cost", [("81403", 1), ("99204", 1)], "known-variant TSC1/TSC2 confirmation and a visit"),
        ("glut1", "counselling_cost", [("81403", 1), ("99204", 1)], "known-variant SLC2A1 confirmation and a visit (lumbar puncture 62270 and CSF glucose 82945 would add $168.93 if done in a presymptomatic newborn)"),
        ("ctx", "counselling_cost", [("82542", 1), ("99204", 1)], "plasma cholestanol by chromatography/mass spectrometry (82542 is the code for a non-drug analyte by GC/LC-MS) and a visit"),
    ):
        v = _bundle(items)
        _research(model, name, v, "derived", f"{what}: {_bundle_text(items)} = ${v:,.2f} (CY2026 Medicare CLFS and PFS) {_CMS_TOKENS}; "
                  "bundle composition assumed (one of each test)",
                  psa=(round(v * 0.75, 2), 500.0), price_year=2026)


def _time_boxed(model: str, reason: str):
    """Record on every still-unnoted assumption of a researched model that it was not researched in this pass, and why."""
    for k, p in MODELS[model][1].items():
        if p["tier"] == "assumption" and "2026-10-12" not in p["basis"]:
            p["basis"] = p["basis"] + "; not researched 2026-10-12 (time-boxed): " + reason


def _research_batch2():
    """Batch 2 (ranks 11-20 by influence): HHT, Krabbe, TSC, HCM, Pompe, nephronophthisis, A-T, FH, TP53, SMA. Research records:
    docs/research/pediatric/param_research/batch2.md and the two agent files beside it."""
    # ── batch 2, scenarios: Krabbe (ped104, rank 104), Pompe (ped062, rank 80), SMA (ped028, rank 78), A-T (ped076, rank 57) ──
    _scen(104, "sensitivity", 0.67, 0.34, 0.83, "derived",
          "of 6 US screen-detected infantile Krabbe infants, 3 carried the 30-kb GALC deletion (homozygous; with an exon-4 SNV; with an SNV "
          "inside the deleted exons, which a short-variant caller sees as homozygous), so 4 of 6 are callable (Page 2022, PMID 35042231, open "
          "full text); the deletion is in 24-66% of European cases (Ream 2025, PMID 40074005)")
    _scen(104, "p_changed", 0.28, 0.20, 0.37, "derived",
          "births in states not screening every newborn x children not otherwise reaching early transplant x families accepting it = "
          "0.45 x 0.90 x 0.70: infantile Krabbe joined the RUSP in 2024 and 18-23 states screen (Ohio on request) [web:krabbeconnect-nbs] "
          "[web:huntershope-nbs], 36-54% of 2024 US births unscreened [web:kff-births-2024]; without screening 1.1 of 11.3 affected infants a year "
          "reach transplant, and 3 of 10 screened families declined it (Ream 2025, PMID 40074005, open full text)")
    _scen(104, "p_avoid", 0.56, 0.17, 0.79, "derived",
          "event = the untreated infantile course (death in early childhood with severe neurodegeneration) vs alive and ambulatory: of 18 "
          "infants transplanted in the first 7 weeks, 5 died, 3 walk independently and 7 with devices at a mean 9.5 years, 10/18 (Wright "
          "2017, PMID 28855403); untreated median survival 1.5 years (Ream 2025, PMID 40074005); high 0.79 = 10-year survival after "
          "transplant (Allewelt 2018, PMID 29933067)")
    _scen(104, "qaly_per_event", 15.8, 10.5, 20.4, "proxy_published",
          "no Krabbe utility exists (Langan 2019, PMID 31240167; Ream 2025, PMID 40074005); proxy = treated presymptomatic MLD QALY per "
          "discounted life-year 0.685 (late-infantile) to 0.881 (early-juvenile) (ICER 2023 [web:icer-mld-2023]) x 23.1 discounted life-years "
          "in the 40-year horizon, untreated course about 0; low 10.5 truncates the survivor benefit at 20 years")
    _scen(104, "action_cost", 445_916.0, 363_379.0, 585_300.0, "proxy_published",
          "pediatric allogeneic HSCT, total health-care cost from 10 days before to 100 days after, median $445,916 (mean $585,300; index "
          "admission $363,379), US commercial claims 2010-2013, 2013 dollars (Broder 2017, PMID 29263771, Table 3, open full text); not "
          "Krabbe-specific and excludes survivor care after day 100", price_year=2013)
    SCEN_SEARCHED.update({
        (104, "cost_avoided"): "Krabbe charges only: $282,629 per non-transplanted and $1.3 million per transplanted patient aged 0-3 (Ghabash 2022, PMID 34670440, charges, 2020)",
        (104, "confirmation_cost"): "the confirmatory work-up (GALC activity, psychosine, genotype) was not priced",
        (104, "harms_cost"): "46 asymptomatic moderate-to-high-risk infants per 1.9 million screened in New York (Orsini 2016, PMID 26795590); no cost of their follow-up",
    })
    _scen(80, "p_changed", 0.013, 0.011, 0.015, "derived",
          "share of infantile-onset Pompe births that state screening does not reach in time: 47 states and DC screen; Alaska, Montana and "
          "Nevada (1.1-1.5% of 2024 US births) do not [web:amda-pompe-nbs-2025] [web:kff-births-2024]; screened infants start ERT at about day 12-22 "
          "(Yang 2016, PMID 26685070; Richardson 2021, PMID 33281187), before a genomic result would change anything")
    _scen(80, "p_avoid", 0.45, 0.36, 0.46, "derived",
          "event = death or ventilator dependence by age 20, absolute difference per infantile-onset child: 14.40 deaths + 4.06 "
          "ventilator-dependent per 40 under clinical identification vs 0.02 + 0.32 under screening (Richardson 2021, PMID 33281187, Table 2 "
          "count rows, open full text): (18.46 - 0.34) / 40 = 0.45; the same table's state proportions disagree with the counts, which alone "
          "reproduce its QALYs and ERT totals")
    _scen(80, "qaly_per_event", 11.8, 10.6, 14.2, "derived",
          "screening adds 11.66 discounted lifetime QALYs per infantile-onset child (Richardson 2021, PMID 33281187); the 20-year share, about "
          "0.46 with the gap ramping over the first 5 years (an assumed shape), gives 5.36, divided by p_avoid 0.453")
    _scen(80, "cost_avoided", 951_000.0, 455_000.0, 1_023_000.0, "derived",
          "net non-ERT offset per infantile-onset child, clinical vs screening (2016 dollars, 3%, lifetime): Pompe medical $385,039 vs $178,834, "
          "formal care $283,564 vs $26,534, non-Pompe medical $40,731 vs $72,952 (Richardson 2021, PMID 33281187, Table 2) = $431,014, divided "
          "by p_avoid 0.453; the offsets fall mostly within 20 years", price_year=2016)
    _scen(80, "action_cost", 1_150_000.0, 965_000.0, 1_306_000.0, "derived",
          "incremental ERT from an earlier start and longer survival over 20 years: Richardson 2021's annual ERT costs by age (age 1 $75,475 to "
          "25 $483,043 plus $14,300 a year delivery) and its death counts, 3% (PMID 33281187); the lifetime increment is $4,522,979 "
          "($6,462,230 vs $10,985,209), 2016 dollars", price_year=2016)
    SCEN_SEARCHED.update({
        (80, "sensitivity"): "missense then small deletions dominate the GAA spectrum (Peruzzo 2019, PMID 31392190); no infantile-onset large-deletion share",
        (80, "confirmation_cost"): "the confirmatory work-up (GAA activity, genotype, cardiac evaluation) was not priced",
        (80, "harms_cost"): "61 late-onset or suspected late-onset infants per 531,139 screened (Ficicioglu 2020, PMID 33202836); watchful waiting $437 a year (Richardson 2021, PMID 33281187)",
    })
    _scen(78, "p_changed", 0.9, 0.875, 1.0, "derived",
          "every state screens for SMA, but only for the homozygous SMN1 exon-7 deletion (Cooper 2024, PMID 39051405 [web:curesma-nbs]), so a "
          "deletion/point-mutation child is missed by design and found after symptoms unless an older sibling was affected; the sibling share "
          "is a Mendelian bound (0-0.125, assumed); per child of the non-deletion branch, which the scenario's one-in-100,000 reference child is")
    _scen(78, "p_avoid", 0.60, 0.41, 0.67, "derived",
          "event = not walking independently by 18 months, absolute difference: 9 of 14 two-copy infants treated presymptomatically walked "
          "(SPR1NT, Strauss 2022, PMID 35715566, open full text) vs 1 of 22 treated after symptoms (STR1VE-US, Day 2021, PMID 33743238): 0.955 - "
          "0.357; a cross-trial comparison of single-arm trials; low 0.41 = the sitting event")
    _scen(78, "qaly_per_event", 7.9, 5.5, 9.6, "derived",
          "ICER 2019 utilities, not sitting 0.29, sitting 0.65, walking 0.922 [web:icer-sma-2019], on the SPR1NT vs STR1VE-US motor states at 18 "
          "months: utility gap 0.310 x 15.3 discounted years (20 years, 3%) = 4.74 per changed child, divided by p_avoid 0.60; states held after "
          "18 months and equal survival assumed")
    _scen(78, "action_cost", 0.0, 0.0, 2_125_000.0, "derived",
          "the same one-time gene therapy is given after symptoms (STR1VE enrolled symptomatic infants under 6 months, PMID 33743238), so the "
          "incremental drug cost is about zero; high = the Zolgensma wholesale acquisition cost $2.125 million [web:novartis-zolgensma-2019], "
          "if the symptom-led child would go untreated", price_year=2019)
    SCEN_SEARCHED.update({
        (78, "cost_avoided"): ("ICER 2019 monthly health-state costs (not sitting $25,517, sitting $6,357, walking $2,499, 2017 dollars "
                               "[web:icer-sma-2019]) on the same motor states give $0.71-3.1 million per event, but the not-sitting cost comes from "
                               "untreated infantile-onset patients and includes terminal care, so it overstates a treated non-sitter; not replaced"),
        (78, "sensitivity"): ("SMN1 copy-number calling from genomes works (Chen 2020, PMID 32066871), but SMN1-specific point-mutation calling "
                              "from short reads (SMN1/SMN2 paralogs) is not established; 3.6-10.7% of SMA is deletion/point-mutation compound "
                              "heterozygous"),
        (78, "confirmation_cost"): "the confirmatory work-up (SMN1/SMN2 dosage, targeted sequencing) was not priced",
        (78, "harms_cost"): "no published harm cost",
    })
    _scen(57, "sensitivity", 0.94, 0.73, 0.99, "derived",
          "biallelic ATM variants were found by NGS in 17 of 17 A-T children, one with a large rearrangement (Suspitsin 2020, PMID 30772474): "
          "16/17 short variants only (Wilson 95% CI 0.73-0.99); combined methods reached >97% detection (Cavalieri 2008, PMID 17910737)")
    _scen(57, "p_changed", 0.5, 0.23, 0.5, "derived",
          "TREC-based SCID newborn screening, universal in the US, most likely identifies about 50% of classic A-T (GeneReviews, PMID 20301790), "
          "so about half are found only after symptoms; low 0.23 = 1 - 24/31 retrospectively tested A-T newborn cards below the TREC cut-off "
          "(Weitering 2025, PMID 42170582, open full text); 7 of 13 in California (Mallott 2013, PMID 23264026)")
    SCEN_SEARCHED.update({
        (57, "p_avoid"): "no measured effect of early A-T diagnosis: 'scientific evidence supporting this claim is lacking' (Weitering 2025, PMID 42170582)",
        (57, "qaly_per_event"): "no A-T utility or cost-effectiveness model found",
        (57, "cost_avoided"): "no A-T cost study found",
        (57, "confirmation_cost"): "the confirmatory work-up was not priced",
        (57, "action_cost"): "no A-T care-cost study; 2 of 4 screen-identified infants needed immunoglobulin (Mandola 2019, PMID 31921190)",
        (57, "harms_cost"): "no published harm cost",
    })
    # nephronophthisis (ped088, rank 63): nothing applied; the branch has to be redefined first (see batch2.md)
    SCEN_SEARCHED.update({
        (63, "sensitivity"): ("the scenario's branch is the NPHP1 whole-gene deletion, which a short-variant screen cannot see: 60 of 97 "
                              "genetically solved children had a homozygous NPHP1 deletion (Koenig 2017, PMID 29146700), so 37/152 = 0.24 of "
                              "nephronophthisis is short-variant-detectable; the branch must be redefined before this is replaced"),
        (63, "p_changed"): ("65% of NPHP-RC patients were diagnosed after an incidental raised creatinine or non-specific CKD symptoms (Tang 2022, "
                            "PMID 33323469), about 0.65, but not applied until the branch is redefined"),
        (63, "p_avoid"): "no measured effect of earlier diagnosis on pre-emptive transplant or unplanned dialysis",
        (63, "qaly_per_event"): "no nephronophthisis QALY figure; pediatric dialysis/transplant utilities not retrieved",
        (63, "cost_avoided"): "USRDS pediatric expenditure tables not retrieved",
        (63, "confirmation_cost"): "not priced", (63, "action_cost"): "no published cost of nephronophthisis surveillance",
        (63, "harms_cost"): "no published harm cost; NPHP1 deletion allele frequency 0.24% (Javorszky 2017, PMID 28002029)",
    })
    SCEN_RESEARCHED_RANKS.update({104, 80, 78, 57, 63})
    # ── batch 2, scenarios: HCM (ped103, rank 103), FH (ped101, rank 101) ──
    _scen(103, "sensitivity", 0.99, 0.97, 1.0, "derived",
          "one copy-number variant among 373 P/LP variants in 1,376 HCM referrals (Hathaway 2021, PMID 33673806) and 2 MYBPC3 deletions among "
          "about 105 positive NGS cases (Mademont-Soler 2017, PMID 28771489); low 0.97 allows for deep-intronic MYBPC3 alleles (PMID 42741831)")
    SCEN_SEARCHED.update({
        (103, "p_changed"): ("18 of 493 UK Biobank sarcomeric P/LP carriers (3.65%) had known HCM at a mean age of 56 (de Marvao 2021, PMID 34503678) "
                             "and 10 of 11 Mayo biobank carriers had no prior diagnosis (Figueiral 2024, PMID 39387793), about 0.96; valid only with an "
                             "absolute per-carrier p_avoid and a 40-year event loss, which no source prints, so it is not applied alone (it would move "
                             "the QALY from 0.072 to 0.35)"),
        (103, "p_avoid"): ("genotype-first penetrance 11% (Topriceanu 2024, PMID 37929589), SCD-equivalent 1.49 per 100 patient-years in childhood "
                           "HCM (PMID 31411652) and ICD-aborted 31 of 63 arrhythmic events (Maron 2016, PMID 26518766) give about 0.004 per carrier "
                           "only with an assumed penetrance by 40"),
        (103, "qaly_per_event"): "no HCM event loss truncated to 40 years is printed; 4.5 needs an assumed utility, fatal share and event age",
        (103, "cost_avoided"): "an averted sudden death avoids little payer cost; no per-event figure on the scenario's event",
        (103, "action_cost"): ("echocardiography 93306 $173.10, ECG 93000 $14.20 and visit 99214 $119.71 (2024 Medicare) on the 2024 AHA/ACC schedule "
                               "give about $3,900 per carrier under surveillance, but the formula charges it per changed child, so it is coupled to "
                               "p_changed and not applied alone"),
        (103, "confirmation_cost"): "laboratory confirmation not priced (CMS lab fee schedule not retrieved)",
        (103, "harms_cost"): "no published value",
    })
    _scen(101, "sensitivity", 0.90, 0.84, 1.0, "derived",
          "about 10% of FH is attributed to LDLR copy-number variants (Iacocca 2017, PMID 28874442), which short-variant calling misses; low 0.84 "
          "if APOB carriers (6.5% of positive cases, Palacios 2012, PMID 22244043) count as actionable but are not read (owner decision)")
    _scen(101, "action_cost", 1_960.0, 1_686.0, 1_960.0, "derived",
          "statin and one annual visit from age 10 to 39, present value at birth at 3%: visit 99214 $119.71 (2024 Medicare national average "
          "allowed [web:cms-physician-by-service-2024]) and atorvastatin 20 mg at NADAC about $0.03 a tablet [web:medicaid-nadac-2026] = $1,960; lipid "
          "panels and liver tests are excluded (a floor) and the usual-care statin use of genotype-first adults (58%, Abul-Husn 2016, PMID 28008010) "
          "is not netted (low $1,686 nets it from age 30)", price_year=2024)
    SCEN_SEARCHED.update({
        (101, "p_changed"): ("lipid testing in 1.5-2.2% of 9-11-year-olds a year (Sriram 2017, PMID 29204335) and 24% of genotype-first carriers "
                             "meeting clinical criteria (Abul-Husn 2016, PMID 28008010) give about 0.93, valid only with an absolute p_avoid and a "
                             "40-year event loss; not applied alone (it would move the QALY from 0.056 to 0.149)"),
        (101, "p_avoid"): ("cardiovascular events by 39 in 1% with a statin from childhood vs 26% of affected parents (Luirink 2019, PMID 31618540); "
                           "the genotype-first attenuation is assumed"),
        (101, "qaly_per_event"): "Luirink 2019 (PMID 31618540) shares with an assumed utility, post-event decrement and event age give about 0.7 within 40 years (lifetime 3.1)",
        (101, "cost_avoided"): "acute incremental cost $25,666-30,321 of a first event (Fox 2016, PMID 26769473), price year unstated; not on the scenario's discounting",
        (101, "confirmation_cost"): "laboratory confirmation not priced (CMS lab fee schedule not retrieved)",
        (101, "harms_cost"): "no published value",
    })
    SCEN_RESEARCHED_RANKS.update({103, 101})

    # ── batch 2, researched models ──
    _research("tsc", "epilepsy_share", 0.57, "derived",
              "the model multiplies it by EPISTOP's drug-resistant-epilepsy reduction (28% vs 64%), which is measured among infants with "
              "epileptiform EEG before seizures, so it is the share of manifest infants on that pathway: 54 of 94 enrolled had epileptiform "
              "activity before seizures and 22 (23%) seized first (Kotulska 2021, PMID 33180985, open full text); the published 70-90% epilepsy "
              "would double-count; low 0.50, high 0.78 (PREVeNT 56 of 72, PMID 37638552)", rng=(0.50, 0.78), psa=(0.50, 0.78))
    _research("tsc", "trial_weight", 0.46, "derived",
              "pooled drug-resistant-epilepsy RR 0.74 (95% CI 0.49-1.12) across EPISTOP, PREVeNT and an observational study (Devi 2025 meta-analysis, "
              "PMID 41135308) against EPISTOP's 0.4375 (PMID 33180985): 0.26 / 0.5625 = 0.46 (CI 0.91 to below 0); the same weight is applied to "
              "spasms, where the pooled figure would give 0.77", rng=(0.0, 0.91), psa=(0.0, 0.91))
    _research("tsc", "share_unrecognised", 0.54, "proxy_published",
              "40 of 74 TSC children (54%) were diagnosed only after seizure onset, 21 prenatally (Chung 2017, Sydney clinic, born 2001-2015, PMID 28811058); a "
              "single-center series; the model also applies it to the monitoring cost of carriers who never manifest, for whom the unrecognized "
              "share is near 1 (a structural limit, not changed)")
    _research("tsc", "eeg_monitoring_cost", 7_086.0, "derived",
              "the 2021 International TSC consensus schedule, routine EEG every 6 weeks to 12 months and every 3 months to 24 months (as quoted by "
              "Pinto 2022, PMID 36535281): 13 EEGs, each awake-and-asleep EEG 95819 $440.05 + visit 99214 $119.71 (2024 Medicare national average "
              "allowed, office [web:cms-physician-by-service-2024]), present value at birth at 3%; low $4,401 (12 EEGs, 95816, no visits), high "
              "$8,502 (EPISTOP protocol, 16 video-EEGs, PMID 33180985); Medicare averages are adult-dominated", psa=(4_401.0, 8_502.0), price_year=2024)
    _research("tp53", "counselling_cost", 177.36, "derived",
              "genetic counseling and result-disclosure visit priced as new-patient visit CPT 99204 $177.36 (CY2026 PFS national non-QPP "
              "[web:repo-cms-rates-md]); 96041 genetic counseling has no Medicare rate; the tests are separate parameters", price_year=2026)
    _research("hht", "p_ich_untreated", 0.27, "derived",
              "lifetime ICH probability of an untreated screen-detected brain AVM: unruptured-AVM rate 0.43% a year (95% CI 0.11-1.73) in the HHT "
              "cohort (Kim 2015, PMID 25858236), constant from detection at age 6 to 80: 1 - 0.9957^74 = 0.273 (0.079-0.725); ignores competing "
              "mortality; it spreads ICH over life while age_ich places every ICH at 18, so the two are not consistent", rng=(0.08, 0.73),
              psa=(0.08, 0.73))
    _research("hht", "p_treat_bavm", 0.37, "proxy_published",
              "30 of 81 participants with an imaging-confirmed brain AVM (37%) had undergone treatment in CHORUS, 15 US centers (Al-Samkari 2026, "
              "PMID 41843464, open full text); a clinically ascertained, mostly adult-diagnosed registry; screen-detected pediatric lesions may be "
              "treated more often", rng=(0.25, 0.8), psa=(0.25, 0.8))
    for model, name, note in (
        ("tsc", "vigabatrin_cost", ("Medicaid 2024 gross reimbursement for vigabatrin 500 mg packets gives about $10,224 per manifest infant on EPISTOP "
                                    "dosing and days, but per-unit prices for one NDC differ fivefold between fee-for-service and managed care "
                                    "($6.45 vs $37.25 per unit), so the unit basis is unsettled and the value is not replaced")),
        ("tsc", "qaly_per_dre_avoided", "no published QALY contrast of drug-resistant vs controlled TSC epilepsy"),
        ("tsc", "qaly_per_spasms_avoided", "no published value; the spasms term is not multiplied by the epileptiform-EEG share as the DRE term is "
                                           "(EPISTOP's denominator), overstating it about 1.75 times (a model limit, not changed)"),
        ("tsc", "dre_cost_pv", "no published contrast of drug-resistant vs controlled epilepsy cost in TSC"),
        ("tsc", "counselling_cost", "the visit prices at 99204 $177.36; the laboratory confirmation was not priced"),
        ("tp53", "surveillance_disutility_year", "no published value"), ("tp53", "result_anxiety_qaly", "no published value"),
        ("tp53", "future_cancer_life_factor", "no published value"), ("tp53", "age_child_cancer_death", "no published value"),
        ("tp53", "overdx_ratio", "no published value"), ("tp53", "fp_workup_cost", "no unit cost of a false-positive work-up found"),
        ("hht", "years_after_event_pavm", "arithmetic on two assumptions (80 minus the event age)"),
        ("hht", "age_event_pavm", "no PAVM-specific event age printed (stroke median 52, PMID 24586400)"),
        ("hht", "harm_qaly_result_anxiety", "no published value"), ("hht", "eff_bavm_treatment", "no published value"),
        ("hht", "eff_embolization", "no published value"), ("hht", "p_event_before_dx_pavm", "no published value"),
        ("hht", "severity_undiagnosed", "no published value"), ("hht", "qaly_loss_bavm_worsening", "no published value"),
    ):
        _searched(model, name, note)
    _not_researched("hht", "share_recoverable_early_mgmt", "a round-3 policy weight (base 0, removed from the PSA); an owner decision")
    _time_boxed("hht", "below batch 2's influence cut (each swings the person's value by under $2,000), or a round-3 downgrade")
    _time_boxed("tp53", "an adult-block parameter the child-only row does not read, or below batch 2's influence cut")
    _time_boxed("tsc", "below batch 2's influence cut")
    RESEARCH_BATCHES[2] = ("ped018", "ped104", "ped019", "ped103", "ped062", "ped088", "ped076", "ped101", "ped011", "ped028")
    _research_confirmation_costs()


def _note_once(model: str, name: str, note: str):
    """Record a batch-3 search on a kept assumption (a parameter that is no longer an assumption is left alone)."""
    p = MODELS[model][1][name]
    if p["tier"] == "assumption":
        p["basis"] = p["basis"] + "; searched 2026-10-12 (batch 3), no credible published value: " + note


def _research_batch3():
    """Batch 3 (2026-10-12): the 29 analyst scenarios not yet researched, the scenario conventions (yield_per_100k of the researched
    scenarios and assay_cost of all), and the leftover assumptions of the researched models. Records: docs/research/pediatric/param_research/
    batch3.md and the batch3_*_evidence.json files beside it.

    Builds, in this order (each step is a helper below; later steps read what earlier ones
    wrote): the 29 scenarios' sourced values (SCEN_SOURCED) and search records (SCEN_SEARCHED)
    in their three evidence groups (metabolic, screened and renal, syndromic), each group's ranks
    then added to SCEN_RESEARCHED_RANKS; the researched models' leftover values (`_research`) and
    search notes (`_note_once`); the scenarios' branch yields and assay_cost; a time-boxed note on
    every assumption of twelve researched models that has none yet; and RESEARCH_BATCHES[3].
    Input: none; it reads and edits this module's tables in place. Output: None.
    """
    _batch3_metabolic_scenarios_84_to_90()
    _batch3_metabolic_scenarios_107_to_110()
    _batch3_screened_renal_scenarios_53_to_73()
    _batch3_screened_renal_scenarios_79_to_106()
    _batch3_syndromic_scenarios_52_and_62()
    _batch3_syndromic_scenarios_54_to_65()
    # ── batch 3, researched-model leftovers (agent H) ──
    _batch3_model_leftover_values()
    _batch3_model_leftover_notes()
    # ── batch 3, conventions (project-directed, outside the influence order) ──
    _batch3_branch_yields()
    _batch3_assay_cost()
    for model in ("gorlin", "marfan", "stickler", "cpvt", "long_qt", "neonatal_diabetes", "apc", "wilson", "vhl", "retinoblastoma", "ctx", "dravet"):
        _time_boxed(model, "a decision age, horizon or structural switch, or below batch 3's influence cut")
    RESEARCH_BATCHES[3] = ("ped025", "ped040", "ped059", "ped061", "ped063", "ped071", "ped107", "ped108", "ped109", "ped110",
                           "ped006", "ped010", "ped090", "ped043", "ped082", "ped106", "ped001", "ped053", "ped055", "ped049",
                           "ped051", "ped057", "ped060", "ped065", "ped067", "ped078", "ped087", "ped096", "ped100",
                           "ped066", "ped017", "ped022", "ped035", "ped005", "ped099", "ped027", "ped064")


def _batch3_metabolic_scenarios_84_to_90():
    """Carnitine uptake defect, MCAD, PKU, biotinidase, galactosemia and VLCAD scenarios."""
    _scen(84, 'yield_per_100k', 1.55, 1.17, 2.14, 'derived',
          '138 CUD cases per 11,750,876 US births 2015-2017 = 1.17/100k (Sontag 2020, PMID 32915168), divided by 0.76 for the 24% missed by conventional NBS (Lin 2021, PMID 33757571) = 1.55/100k.')
    SCEN_SEARCHED[(84, 'sensitivity')] = "Searched; no variant-class spectrum for SLC22A5 found (GeneReviews molecular table not reachable). 5'UTR c.-149G>A pedigree (PMID 31864849) shows noncoding alleles exist."
    _scen(84, 'p_changed', 0.24, 0.094, 0.451, 'proxy_published',
          '24% (6/25) of PCD cases would have been missed by conventional low-C0 NBS (Lin 2021, PMID 33757571); California and Bavarian programs also report likely misses (PMIDs 28711408, 34178604).')
    SCEN_SEARCHED[(84, 'p_avoid')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = metabolic/cardiac crisis. The NBS-missed children (p_changed) are probably enriched for mild genotypes and maternal-carnitine masking, so the analyst p_avoid likely overstates their gain. No study gives the untre'
    SCEN_SEARCHED[(84, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = metabolic/cardiac crisis. The NBS-missed children (p_changed) are probably enriched for mild genotypes and maternal-carnitine masking, so the analyst p_avoid likely overstates their gain. No study gives the untre'
    SCEN_SEARCHED[(84, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = metabolic/cardiac crisis. The NBS-missed children (p_changed) are probably enriched for mild genotypes and maternal-carnitine masking, so the analyst p_avoid likely overstates their gain. No study gives the untre'
    _scen(84, 'confirmation_cost', 615.24, 67.48, 976.04, 'derived',
          'Tests named by the cited source (PMID 28711408, PMID 22420015) at CY2026 CLFS ($67.48) + 81403 x2 + 99204 = $615.24 (batch-1 Dravet convention); lab-only $67.48, with full-gene sequencing and 99205 $976.04. Named tests: Gallant 2017 / GeneReviews: infant plasma total+free carnitine, infant urine total carnitine, maternal plasma total carnitine (82379 x3 at $16.87) and plasma acylcarnitines (82017 $16.87) = $67.48; 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(84, 'action_cost')] = "Searched 2026-10-12; no credible published value matching the definition. Action = oral levocarnitine 100-200 mg/kg/day plus fasting avoidance (GeneReviews). No published US annual cost for pediatric levocarnitine was found; pricing would need a drug price file (not in this task's local data)"
    SCEN_SEARCHED[(84, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(85, 'yield_per_100k', 5.86, 5.2, 5.86, 'derived',
          '689 MCAD cases per 11,750,876 US births 2015-2017 = 5.86/100k (Sontag 2020, PMID 32915168); screened Australia 5.2/100k (Wilcken 2007, PMID 17208640).')
    SCEN_SEARCHED[(85, 'sensitivity')] = 'Searched 2026-10-12; no credible published value matching the definition. ACADM variant classes: no abstract found quantifying ACADM large deletions. Adhikari 2020 describes an MCADD case with one reportable variant and a second intronic branch-point variant (c.388-14A>G) that the pipeline did'
    _scen(85, 'p_changed', 0.01, 0.004, 0.021, 'proxy_published',
          'MS/MS NBS sensitivity 99.0% across IEMs in California; 7 of 674 affected infants identified clinically (Adhikari 2020, PMID 32778825); MCAD CEA uses NBS sensitivity 1 (Hamers 2012, PMID 22681855).')
    _scen(85, 'p_avoid', 0.16, 0.009, 0.27, 'derived',
          'Before age 4, 3 of 24 screened vs 23 unscreened MCAD patients had severe decompensation (5 deaths); unscreened incidence 2.28 vs screened 5.2/100k, so 23/79.8 - 3/24 = 0.16 (Wilcken 2007, PMID 17208640).')
    _scen(85, 'qaly_per_event', 3.3, 1.66, 4.49, 'derived',
          '5 of 23 severe events were deaths (Wilcken 2007, PMID 17208640); Hamers 2012 (PMID 22681855) inputs: death after crisis 0.20 (0.10-0.30), severe/mild sequelae 0.05 each at utilities 0.76/0.89; 20-year 3% truncation gives 3.3 QALYs per event.')
    SCEN_SEARCHED[(85, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = severe decompensation (incl. death). US costs per event are in Venditti 2003 (20-year horizon, 2001 USD) and Prosser 2010, whose full texts are not open; Hamers 2012 costs are French (institutionalization dominat'
    _scen(85, 'confirmation_cost', 564.63, 16.87, 761.08, 'derived',
          'Tests named by the cited source (PMID 20301597) at CY2026 CLFS ($16.87) + 81403 x2 + 99204 = $564.63 (batch-1 Dravet convention); lab-only $16.87, with full-gene sequencing and 99205 $761.08. Named tests: GeneReviews: plasma acylcarnitines (82017 $16.87); 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(85, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = fasting avoidance, emergency letter, IV glucose when ill (GeneReviews). No US annual management cost found outside the non-open US CEAs.'
    SCEN_SEARCHED[(85, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(87, 'yield_per_100k', 3.65, 3.29, 4.94, 'derived',
          '691 PKU/HPA cases per 11,750,876 US births = 5.88/100k (Sontag 2020, PMID 32915168) x 62% classic PKU (Hillert 2020, PMID 32668217) = 3.65/100k.')
    _scen(87, 'sensitivity', 0.966, 0.88, 0.966, 'proxy_published',
          'Exon deletions are 1.7% of mutant PAH alleles (Cali 2010, PMID 19946181) -> (1-0.017)^2 = 0.966; exome pipeline sensitivity 88% across IEMs as floor (PMID 32778825).')
    _scen(87, 'p_changed', 0.01, 0.0, 0.021, 'proxy_published',
          'US PKU CEA input: false-negative screen probability 0 (Chen 2021, PMID 34065950); 7 of 674 Californian IEM cases missed by MS/MS (Adhikari 2020, PMID 32778825).')
    SCEN_SEARCHED[(87, 'p_avoid')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = material neurodevelopmental injury. Untreated classic PKU usually causes severe ID, but 59 late-diagnosed cases with IQ >= 80 exist (van Vliet 2018), so the untreated event rate is <1 and unquantified per genotyp'
    SCEN_SEARCHED[(87, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = material neurodevelopmental injury. Untreated classic PKU usually causes severe ID, but 59 late-diagnosed cases with IQ >= 80 exist (van Vliet 2018), so the untreated event rate is <1 and unquantified per genotyp'
    SCEN_SEARCHED[(87, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = material neurodevelopmental injury. Untreated classic PKU usually causes severe ID, but 59 late-diagnosed cases with IQ >= 80 exist (van Vliet 2018), so the untreated event rate is <1 and unquantified per genotyp'
    _scen(87, 'confirmation_cost', 564.63, 16.87, 906.96, 'derived',
          'Tests named by the cited source (PMID 34065950, PMID 20301677) at CY2026 CLFS ($16.87) + 81403 x2 + 99204 = $564.63 (batch-1 Dravet convention); lab-only $16.87, with full-gene sequencing and 99205 $906.96. Named tests: GeneReviews: plasma amino acids (82139 $16.87); the US PKU CEA prices confirmatory testing after a positive screen at $114.48 in 2017 USD (Chen 2021 Table 2, cross-check, not restated); 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(87, 'action_cost')] = "Searched 2026-10-12; no credible published value matching the definition. Action = lifelong Phe-restricted diet and medical food. Chen 2021 Table 2 prints diet treatment $2,696-5,100 per year (2017 USD) but action_cost is the incremental cost per changed child over 20 years and the CEA's per-a"
    SCEN_SEARCHED[(87, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(88, 'yield_per_100k', 0.63, 0.41, 0.91, 'derived',
          '477 biotinidase cases per 11,750,876 US births (Sontag 2020, PMID 32915168) x 22/142 profound in Michigan (Jay 2015, PMID 25144890) = 0.63/100k; worldwide profound incidence 1:112,271 (Wolf 1991, PMID 1779651).')
    SCEN_SEARCHED[(88, 'sensitivity')] = 'Searched 2026-10-12; no credible published value matching the definition. BTD variants are mostly SNVs and small indels (e.g. c.98_104delinsTCC); no abstract quantified BTD large deletions. Genotype-phenotype is the larger loss (profound vs partial prediction), which is not a callability quant'
    SCEN_SEARCHED[(88, 'p_changed')] = 'Searched 2026-10-12; no credible published value matching the definition. Share of profound BD children that enzyme NBS misses. No US false-negative rate found; Michigan reports outcomes only for NBS-identified children (Jay 2015). Known false-negative mechanism is transfusion before sampling'
    SCEN_SEARCHED[(88, 'p_avoid')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = irreversible neurologic/skin event (hearing loss, optic atrophy, developmental delay). The Spanish CEA (Vallejo-Torres 2015) models these but its inputs are not in the abstract and the full text is not open; Mich'
    SCEN_SEARCHED[(88, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = irreversible neurologic/skin event (hearing loss, optic atrophy, developmental delay). The Spanish CEA (Vallejo-Torres 2015) models these but its inputs are not in the abstract and the full text is not open; Mich'
    SCEN_SEARCHED[(88, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = irreversible neurologic/skin event (hearing loss, optic atrophy, developmental delay). The Spanish CEA (Vallejo-Torres 2015) models these but its inputs are not in the abstract and the full text is not open; Mich'
    _scen(88, 'confirmation_cost', 564.63, 16.87, 898.91, 'derived',
          'Tests named by the cited source (PMID 20301497) at CY2026 CLFS ($16.87) + 81403 x2 + 99204 = $564.63 (batch-1 Dravet convention); lab-only $16.87, with full-gene sequencing and 99205 $898.91. Named tests: GeneReviews: serum biotinidase activity (82261 $16.87); 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(88, 'action_cost')] = "Searched 2026-10-12; no credible published value matching the definition. Action = oral free biotin 5-10 mg/day for life (GeneReviews). No published US cost found; biotin is an OTC supplement and the analyst's $3,000 likely includes follow-up visits."
    SCEN_SEARCHED[(88, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(89, 'yield_per_100k', 2.12, 2.12, 5.4, 'derived',
          '249 classical galactosemia cases per 11,750,876 US births = 2.12/100k (Sontag 2020, PMID 32915168); 2006 modeled 5.4/100k.')
    SCEN_SEARCHED[(89, 'sensitivity')] = 'Searched 2026-10-12; no credible published value matching the definition. GALT variant classes: Q188R and K285N >70% of alleles in white patients, S135L 62% in Black patients (Elsas 1998); a 5.5-kb deletion has carrier frequency 1 in 127 in Ashkenazi Jews (Goldstein 2011) and is a structural v'
    SCEN_SEARCHED[(89, 'p_changed')] = 'Searched 2026-10-12; no credible published value matching the definition. Share of classic galactosemia children that NBS misses or diagnoses too late. Systematic review: NBS sensitivity 100% (Varela-Lema 2016) and GeneReviews says virtually 100% are detected where galactosemia is screened (al'
    SCEN_SEARCHED[(89, 'p_avoid')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = sepsis/liver injury before diet change. Long-term disabilities did not correlate with age at diagnosis (Varela-Lema 2016); a single-center series found ID in 54.5% symptomatic vs 37.5% asymptomatically diagnosed,'
    SCEN_SEARCHED[(89, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = sepsis/liver injury before diet change. Long-term disabilities did not correlate with age at diagnosis (Varela-Lema 2016); a single-center series found ID in 54.5% symptomatic vs 37.5% asymptomatically diagnosed,'
    SCEN_SEARCHED[(89, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = sepsis/liver injury before diet change. Long-term disabilities did not correlate with age at diagnosis (Varela-Lema 2016); a single-center series found ID in 54.5% symptomatic vs 37.5% asymptomatically diagnosed,'
    _scen(89, 'confirmation_cost', 580.03, 32.27, 922.36, 'derived',
          'Tests named by the cited source (PMID 20301691) at CY2026 CLFS ($32.27) + 81403 x2 + 99204 = $580.03 (batch-1 Dravet convention); lab-only $32.27, with full-gene sequencing and 99205 $922.36. Named tests: GeneReviews: erythrocyte GALT activity (82775 $21.07) and erythrocyte galactose-1-phosphate (priced at 82760 $11.20; no Gal-1-P-specific code found, assignment assumed) = $32.27; 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(89, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = lactose-free formula and lifelong galactose restriction (GeneReviews). No US cost found.'
    SCEN_SEARCHED[(89, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(90, 'yield_per_100k', 1.21, 0.81, 1.86, 'derived',
          '34 symptomatic and 18 asymptomatic true-positive VLCADD among 2,802,504 screened in four western states (Merritt 2014, PMID 24503138) = 1.21-1.86/100k; US NBS 206 cases = 1.75/100k (PMID 32915168).')
    SCEN_SEARCHED[(90, 'sensitivity')] = 'Searched 2026-10-12; no credible published value matching the definition. ACADVL copy-number changes were absent in exon-targeted arrays of 131 screen-positive infants (Miller 2015), so structural loss is small; Adhikari 2020 had one affected VLCADD case with no reportable exome variant. No pr'
    _scen(90, 'p_changed', 0.01, 0.004, 0.021, 'proxy_published',
          '7 of 674 Californian IEM cases were identified clinically, not by MS/MS (Adhikari 2020, PMID 32778825); VLCADD can be missed when sampled in anabolic state (Schymik 2006, PMID 16860141).')
    SCEN_SEARCHED[(90, 'p_avoid')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = cardiac/metabolic decompensation. No study found giving an untreated event rate per severe-genotype child versus an early-treated rate in the same denominator; no VLCAD CEA found. Kept as a set.'
    SCEN_SEARCHED[(90, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = cardiac/metabolic decompensation. No study found giving an untreated event rate per severe-genotype child versus an early-treated rate in the same denominator; no VLCAD CEA found. Kept as a set.'
    SCEN_SEARCHED[(90, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = cardiac/metabolic decompensation. No study found giving an untreated event rate per severe-genotype child versus an early-treated rate in the same denominator; no VLCAD CEA found. Kept as a set.'
    _scen(90, 'confirmation_cost', 564.63, 16.87, 906.96, 'derived',
          'Tests named by the cited source (PMID 20301763, PMID 30194637) at CY2026 CLFS ($16.87) + 81403 x2 + 99204 = $564.63 (batch-1 Dravet convention); lab-only $16.87, with full-gene sequencing and 99205 $906.96. Named tests: GeneReviews: plasma acylcarnitines (82017 $16.87); lymphocyte/fibroblast enzyme has no CLFS code; 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(90, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = low long-chain fat / MCT or triheptanoin diet, carnitine, fasting avoidance (GeneReviews). No US cost found; triheptanoin pricing not in local data.'
    SCEN_SEARCHED[(90, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'


def _batch3_metabolic_scenarios_107_to_110():
    """MSUD, homocystinuria, tyrosinemia type I and propionic acidemia scenarios; marks all ten."""
    _scen(107, 'yield_per_100k', 0.36, 0.26, 0.545, 'derived',
          '64 MSUD per 11,750,876 US births = 0.545/100k (Sontag 2020, PMID 32915168) x 22/33 classic in the German NBS cohort (Mengler 2024, PMID 38957900) = 0.36/100k.')
    SCEN_SEARCHED[(107, 'sensitivity')] = 'Searched 2026-10-12; no credible published value matching the definition. Large deletions occur in all three genes (BCKDHA, Quental 2008; whole-gene BCKDHB, Liu 2018) but only as case reports; no share found. Adhikari 2020: one affected MSUD case had no reportable exome variant.'
    SCEN_SEARCHED[(107, 'p_changed')] = ('published evidence puts it at about 0: newborn screening missed none of 22 classic MSUD in Germany and classic onset precedes an 18-day genome report (Mengler 2024, PMID 38957900), so the classic branch would carry no value; not applied, because a zero value takes the row out of the engine: whether to redefine the branch to variant MSUD (the form screening misses) or hold the row is an owner decision')
    SCEN_SEARCHED[(107, 'p_avoid')] = "Searched 2026-10-12; no credible published value matching the definition. Event = metabolic encephalopathy episode. Meta-analysis: NBS vs symptomatic identification, mortality 3% vs 14.6% and mean IQ 95 vs 82 (Scharre 2025), but that contrast is NBS vs clinical diagnosis, not 'missed by NBS th"
    SCEN_SEARCHED[(107, 'qaly_per_event')] = "Searched 2026-10-12; no credible published value matching the definition. Event = metabolic encephalopathy episode. Meta-analysis: NBS vs symptomatic identification, mortality 3% vs 14.6% and mean IQ 95 vs 82 (Scharre 2025), but that contrast is NBS vs clinical diagnosis, not 'missed by NBS th"
    SCEN_SEARCHED[(107, 'cost_avoided')] = "Searched 2026-10-12; no credible published value matching the definition. Event = metabolic encephalopathy episode. Meta-analysis: NBS vs symptomatic identification, mortality 3% vs 14.6% and mean IQ 95 vs 82 (Scharre 2025), but that contrast is NBS vs clinical diagnosis, not 'missed by NBS th"
    _scen(107, 'confirmation_cost', 564.63, 16.87, 906.96, 'derived',
          'Tests named by the cited source (PMID 20301495) at CY2026 CLFS ($16.87) + 81403 x2 + 99204 = $564.63 (batch-1 Dravet convention); lab-only $16.87, with full-gene sequencing and 99205 $906.96. Named tests: GeneReviews: plasma amino acids incl. alloisoleucine (82139 $16.87); 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(107, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = leucine-restricted diet with BCAA-free medical food and sick-day protocol (GeneReviews). No US cost found.'
    SCEN_SEARCHED[(107, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(108, 'yield_per_100k', 0.37, 0.3, 0.53, 'derived',
          '18 homocystinuria cases per 11,750,876 US births = 0.153/100k (Sontag 2020, PMID 32915168) divided by the ~0.42 share methionine NBS detects (Huemer 2015 PMID 25762406; Mudd 1985 PMID 3872065) = 0.37/100k.')
    _scen(108, 'sensitivity', 0.915, 0.9, 1.0, 'derived',
          'Pathogenic CBS variants may not be detected on one parental allele in up to 7-10% of CBS-deficient patients (Morris 2017 guideline, PMID 27778219) -> sensitivity >= 0.90 (point 0.915).')
    _scen(108, 'p_changed', 0.58, 0.49, 0.71, 'derived',
          'Methionine NBS misses 20-50% of B6-non-responsive and most B6-responsive CBS (44% of clinical CBS but 3-13% of NBS-detected; Huemer 2015 PMID 25762406, Mudd 1985 PMID 3872065) -> 0.58 missed.')
    SCEN_SEARCHED[(108, 'p_avoid')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = thromboembolic/ocular event. Printed inputs exist but not as one event set: untreated B6-responsive patients had lens dislocation by age 10 in 55% and a first thromboembolic event by age 15 in 12% (non-responsive'
    SCEN_SEARCHED[(108, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = thromboembolic/ocular event. Printed inputs exist but not as one event set: untreated B6-responsive patients had lens dislocation by age 10 in 55% and a first thromboembolic event by age 15 in 12% (non-responsive'
    SCEN_SEARCHED[(108, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Event = thromboembolic/ocular event. Printed inputs exist but not as one event set: untreated B6-responsive patients had lens dislocation by age 10 in 55% and a first thromboembolic event by age 15 in 12% (non-responsive'
    _scen(108, 'confirmation_cost', 582.55, 34.79, 924.88, 'derived',
          'Tests named by the cited source (PMID 27778219, PMID 20301697) at CY2026 CLFS ($34.79) + 81403 x2 + 99204 = $582.55 (batch-1 Dravet convention); lab-only $34.79, with full-gene sequencing and 99205 $924.88. Named tests: Morris 2017 / GeneReviews: plasma total homocysteine (83090 $17.92) and plasma amino acids for methionine (82139 $16.87) = $34.79; 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(108, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = pyridoxine trial/therapy for responders, otherwise methionine-restricted diet and betaine (GeneReviews). No US cost found.'
    SCEN_SEARCHED[(108, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(109, 'yield_per_100k', 0.19, 0.19, 0.37, 'derived',
          '22 tyrosinemia type I cases per 11,750,876 US births = 0.19/100k (Sontag 2020, PMID 32915168); tyrosine-only screening misses up to half (De Jesus 2014, PMID 25066104).')
    SCEN_SEARCHED[(109, 'sensitivity')] = 'Searched 2026-10-12; no credible published value matching the definition. FAH alleles are mostly SNVs/splice (Quebec IVS12+5G>A >90% of alleles, Giguère 2017); no FAH deletion share found for the US mix. Current 0.85 probably low but not replaced.'
    SCEN_SEARCHED[(109, 'p_changed')] = "Searched 2026-10-12; no credible published value matching the definition. Share of FAH children whose diagnosis NBS misses or delays beyond 1 month. Depends on the share of US births screened by tyrosine only: 2014 CDC review says 50/51 US programs screen for TYR I but barriers 'prevent widesp"
    SCEN_SEARCHED[(109, 'p_avoid')] = "a published or derived value exists but is not applied alone: Liver transplantation in 7 of 26 late-treated (>1 month) vs 0 of 24 early-treated Quebec HT1 patients (Larochelle 2012, PMID 22885033) = 0.27. (valid only if: qaly_per_event and cost_avoided are redefined per liver transplantation; do not apply with the analyst's 'liver failure/HCC' values)"
    SCEN_SEARCHED[(109, 'qaly_per_event')] = 'Searched 2026-10-12; no credible published value matching the definition. Must be per liver transplantation to pair with the proposed p_avoid. No QALY loss per pediatric transplant in HT1 found.'
    SCEN_SEARCHED[(109, 'cost_avoided')] = 'Searched 2026-10-12; no credible published value matching the definition. Must be the cost per pediatric liver transplant (plus avoided HT1 admissions: 184 hospitalizations in 1312 untreated months vs 0 on nitisinone, Larochelle 2012). No US cost (not charges) per pediatric liver transplant'
    _scen(109, 'confirmation_cost', 617.1, 69.34, 959.43, 'derived',
          'Tests named by the cited source (PMID 20301688, PMID 28755196) at CY2026 CLFS ($69.34) + 81403 x2 + 99204 = $617.10 (batch-1 Dravet convention); lab-only $69.34, with full-gene sequencing and 99205 $959.43. Named tests: GeneReviews / Quebec NTBC protocol: succinylacetone blood and urine (priced at 82542 chromatography $24.09 x2; assignment assumed), plasma amino acids (82139 $16.87), prothrombin time (85610 $4.29) = $69.34; 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(109, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = nitisinone plus low-Phe/low-Tyr diet for life. Nitisinone price is not in the local CMS files and no published US annual cost was found; the incremental action cost over 40 years is small only if the missed chil'
    SCEN_SEARCHED[(109, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    _scen(110, 'yield_per_100k', 0.075, 0.043, 0.155, 'proxy_published',
          '63 PA per 11,750,876 US births = 0.536/100k (Sontag 2020, PMID 32915168) x 14% late onset (Sass, cited in Grünert 2013, PMID 23305374; range 8-29%) = 0.075/100k.')
    SCEN_SEARCHED[(110, 'sensitivity')] = 'Large genomic deletions were 21.3% of PCCA alleles (Desviat 2009, PMID 19157943); the PCCA/PCCB split of late-onset PA is unknown.'
    SCEN_SEARCHED[(110, 'p_changed')] = 'Searched 2026-10-12; no credible published value matching the definition. Share of late-onset PA that C3 NBS misses. Late-onset cases are usually C3-positive and NBS lowers the age at diagnosis for late-onset organic acidurias (E-IMD: 8 days vs 363 days; Heringer 2016), so p_changed is the C3'
    SCEN_SEARCHED[(110, 'p_avoid')] = "Searched 2026-10-12; no credible published value matching the definition. Event = metabolic decompensation in late-onset PA. E-IMD: for PA 'the clinical benefit of NBS was less clear' (Heringer 2016); no event-rate contrast for late-onset PA by diagnosis timing and no PA CEA found. Kept as a s"
    SCEN_SEARCHED[(110, 'qaly_per_event')] = "Searched 2026-10-12; no credible published value matching the definition. Event = metabolic decompensation in late-onset PA. E-IMD: for PA 'the clinical benefit of NBS was less clear' (Heringer 2016); no event-rate contrast for late-onset PA by diagnosis timing and no PA CEA found. Kept as a s"
    SCEN_SEARCHED[(110, 'cost_avoided')] = "Searched 2026-10-12; no credible published value matching the definition. Event = metabolic decompensation in late-onset PA. E-IMD: for PA 'the clinical benefit of NBS was less clear' (Heringer 2016); no event-rate contrast for late-onset PA by diagnosis timing and no PA CEA found. Kept as a s"
    _scen(110, 'confirmation_cost', 597.95, 50.19, 940.28, 'derived',
          'Tests named by the cited source (PMID 22593918) at CY2026 CLFS ($50.19) + 81403 x2 + 99204 = $597.95 (batch-1 Dravet convention); lab-only $50.19, with full-gene sequencing and 99205 $940.28. Named tests: GeneReviews: plasma acylcarnitines (82017 $16.87), urine organic acids (83919 $16.45), plasma amino acids (82139 $16.87) = $50.19; 81403 $185.20 each; 99204 $177.36 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(110, 'action_cost')] = 'Searched 2026-10-12; no credible published value matching the definition. Action = protein-restricted diet, carnitine, sick-day plans (GeneReviews). No US cost found.'
    SCEN_SEARCHED[(110, 'harms_cost')] = 'Searched; no priced harm per 100,000 births. Exome-wide WES specificity 98.4% would give ~8,000 false positives per 500k Californian births vs 1,362 MS/MS false positives (Adhikari 2020, PMID 32778825).'
    SCEN_RESEARCHED_RANKS.update({107, 108, 109, 110, 84, 85, 87, 88, 89, 90})


def _batch3_screened_renal_scenarios_53_to_73():
    """ARPKD, Smith-Lemli-Opitz, mitochondrial disease and ADPKD scenarios."""
    _scen(53, 'yield_per_100k', 1.74, 1.41, 1.74, 'derived',
          'gnomAD v4.1 ClinVar P/LP PKHD1 allele frequency 0.0042 -> 1.74 biallelic births per 100,000 (script and raw output in this folder).')
    SCEN_SEARCHED[(53, 'sensitivity')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'p_changed')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'p_avoid')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'qaly_per_event')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'cost_avoided')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'confirmation_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'action_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(53, 'harms_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'yield_per_100k')] = 'gnomAD genotype frequency 10.5 per 100,000 does not match a live-born severe-SLO branch; no birth incidence found.'
    _scen(61, 'sensitivity', 0.92, 0.92, 0.96, 'derived',
          'DHCR7 mutation detection rate 96% in 84 biochemically confirmed SLO patients (Witsch-Baumgartner 2000, PMID 10677299) -> 0.92 for two alleles.')
    SCEN_SEARCHED[(61, 'p_changed')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'p_avoid')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'qaly_per_event')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'cost_avoided')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'confirmation_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'action_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(61, 'harms_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'yield_per_100k')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'sensitivity')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'p_changed')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'p_avoid')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'qaly_per_event')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'cost_avoided')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'confirmation_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'action_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(66, 'harms_cost')] = 'No credible published value found for this definition.'
    _scen(73, 'yield_per_100k', 93.0, 64.0, 108.0, 'published',
          'High-confidence PKD1/PKD2 pathogenic variants in 9.3 per 10,000 sequenced genomes (Lanktree 2018, PMID 30135240) = 93 per 100,000; 63.7-108 per 100,000 in Geisinger exomes (Chang 2022, PMID 36573973).')
    SCEN_SEARCHED[(73, 'sensitivity')] = 'PKD1/PKD2 variants found in 161 of 235 confirmed ADPKD patients by exome (Chang 2022, PMID 36573973); not a direct sensitivity measure.'
    _scen(73, 'p_changed', 0.36, 0.3, 0.42, 'proxy_published',
          'Of 235 confirmed ADPKD patients, 150 (63.8%) had a family history (Chang 2022, PMID 36573973) -> 0.36 without.')
    SCEN_SEARCHED[(73, 'p_avoid')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(73, 'qaly_per_event')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(73, 'cost_avoided')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(73, 'confirmation_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(73, 'action_cost')] = 'No credible published value found for this definition.'
    SCEN_SEARCHED[(73, 'harms_cost')] = 'No credible published value found for this definition.'


def _batch3_screened_renal_scenarios_79_to_106():
    """SCID, cystic fibrosis, sickle cell, beta-thalassemia, CAH and GAMT; marks all ten."""
    _scen(79, 'yield_per_100k', 1.6, 1.25, 2.17, 'derived',
          'California: 50 TREC-detected SCID plus 2 TREC-normal leaky SCID among 3,252,156 infants (Amatuni 2019, PMID 30683812) = 1.60 per 100,000; US 11-program 1 in 58,000 (95% CI 1/46,000-1/80,000) (Kwan 2014, PMID 25138334).')
    _scen(79, 'sensitivity', 0.81, 0.75, 0.83, 'derived',
          'Of 52 US NBS SCID infants, 39 had a defect in a known gene, 8 had no mutation in known SCID genes, 1 had tetrasomy 12p and 4 were untested (Kwan 2014, PMID 25138334) -> 39/48 = 0.81.')
    _scen(79, 'p_changed', 0.038, 0.0, 0.13, 'derived',
          'California TREC screening of 3,252,156 infants found 50 SCID; 2 delayed-onset leaky SCID with normal TREC presented at 7 and 23 months (Amatuni 2019, PMID 30683812) -> 2/52 = 0.038.')
    SCEN_SEARCHED[(79, 'p_avoid')] = "a published or derived value exists but is not applied alone: PIDTC: 5-year OS after HCT 92.5% for NBS-identified vs 79.9% for clinically identified SCID, 2010-2018 (Thakar 2023, PMID 37352885) -> 0.126 absolute. (valid only if: Death event: use only with a death-event qaly_per_event (discounted life-years lost over the 20-year horizon x a post-HCT utility). The analyst's qaly_per_event 6.0 and cost_avoided 300k are not tied to death; cost_avoided for a 'late (infected) HCT' event is a different event (see cost_avoided).)"
    SCEN_SEARCHED[(79, 'qaly_per_event')] = 'No published SCID post-HCT utility; Chan 2011 (PMID 21810544) borrowed utilities from other conditions.'
    SCEN_SEARCHED[(79, 'cost_avoided')] = 'Late HCT $360,000 vs early HCT $120,000 (Chan 2011, PMID 21810544); event differs from the death-event p_avoid, so not applied.'
    _scen(79, 'confirmation_cost', 524.0, 524.0, 573.0, 'derived',
          'Flow cytometry for T/B/NK and naive/memory T cells, standard after abnormal TREC (Kwan 2014, PMID 25138334), priced at CY2026 CMS rates = $524.', price_year=2026)
    _scen(79, 'action_cost', 0.0, 0.0, 120000.0, 'derived',
          'HCT is given in both arms; early HCT $120,000 (Chan 2011, PMID 21810544) is the upper bound.', price_year=2010)
    SCEN_SEARCHED[(79, 'harms_cost')] = 'No published harms cost.'
    _scen(81, 'yield_per_100k', 19.5, 19.0, 20.0, 'published',
          'US CF incidence in 2019 was 1:5130 live births (95% CI 1:4996-1:5267) after imputing delayed diagnoses (Stephenson 2023, PMID 36371312) = 19.5 per 100,000.')
    _scen(81, 'sensitivity', 0.97, 0.86, 0.99, 'proxy_published',
          'After full CFTR analysis of 188 Italian CF patients, 5 carried a large rearrangement (2.7%, PMID 15741992) -> 0.973; in California NBS false negatives 12 of 155 listed alleles were unknown or CFTRdele22,23 (PMID 38940324) -> 0.86 low.')
    _scen(81, 'p_changed', 0.06, 0.023, 0.092, 'derived',
          'CFFPR 2011-2020: 3.8% explicit NBS false negatives plus 11.8% delayed (>180 d) diagnoses, so US CF NBS achieved about 90% sensitivity (McGarry 2023, PMID 36237137); California 84/912 false negatives, 15/46 high-IRT misses diagnosed by meconium ileus (McGarry 2024, PMID 38940324).')
    SCEN_SEARCHED[(81, 'p_avoid')] = 'No published absolute risk difference for a priced severe early exacerbation by diagnosis timing; Wisconsin RCT (PMID 11134427) and CFFPR late-diagnosis study (PMID 37406853) report growth differences without event rates in the abstract.'
    SCEN_SEARCHED[(81, 'qaly_per_event')] = "No published QALY loss for the scenario's early nutrition/pulmonary event."
    SCEN_SEARCHED[(81, 'cost_avoided')] = 'No published cost of a severe early CF exacerbation avoided by earlier diagnosis; Grosse 2018 (PMID 30381911) gives all-age annual spending only.'
    _scen(81, 'confirmation_cost', 245.0, 245.0, 744.0, 'derived',
          'Sweat chloride test is the CFF diagnostic standard (Farrell 2017, PMID 28129811); priced at CY2026 CMS 89230 $3.01 + 82438 $5.00 + 99205 $236.81 = $245 (visit assumed).', price_year=2026)
    SCEN_SEARCHED[(81, 'action_cost')] = 'No published infant first-year CF care cost; all-age privately insured mean $131k in 2016 (PMID 30381911) is not age-specific and is dominated by modulators.'
    SCEN_SEARCHED[(81, 'harms_cost')] = 'No published dollar value for harms of genomic CF findings; NBS false-positive health-care use studied without costing (PMID 29025964).'
    _scen(82, 'yield_per_100k', 51.5, 49.4, 51.5, 'published',
          '39,422 confirmed SCD among 76,527,627 US newborns screened (1:1941) (Therrell 2015, PMID 25979783) = 51.5 per 100,000; >96% HbSS/HbSbeta0/HbSC in New York (PMID 25255366).')
    SCEN_SEARCHED[(82, 'sensitivity')] = 'HbSS and HbSC are SNV genotypes; no published US share of deletional beta-thal alleles in HbS/beta-thal was found (PMID 25255366 genotype mix).'
    _scen(82, 'p_changed', 0.021, 0.0, 0.085, 'derived',
          'Colorado NBS 1979-88: initial screen missed 4 of 47 SCD infants, 3 recovered by routine retesting (Githens 1990, PMID 2321611) -> 1/47 = 0.021; transfusion-related misses documented (Reed 2000, PMID 10657834).')
    SCEN_SEARCHED[(82, 'p_avoid')] = "a published or derived value exists but is not applied alone: PROPS: pneumococcal septicemia 13/110 placebo vs 2/105 penicillin over ~15 months (Gaston 1986, PMID 3086721); IPD in SCD children fell from 332 to 167 per 100,000 after PCV13 (Payne 2025, PMID 39655890); HbSS/HbSbeta0 1173 of 1911 NY SCD (PMID 25255366). (valid only if: Event is IPD only. The analyst's qaly_per_event (3.0) and cost_avoided (55k) are kept as assumptions on the same 'serious invasive infection' event; replace them together if an IPD-specific QALY loss and cost are found. PROPS: 3 deaths in 13 placebo-arm infections (case fatality 0.23) could anchor a)"
    SCEN_SEARCHED[(82, 'qaly_per_event')] = 'No published QALY loss per IPD event in SCD; PROPS case fatality 3/13 (PMID 3086721) noted for a future derivation.'
    SCEN_SEARCHED[(82, 'cost_avoided')] = 'No published cost of an IPD episode in a child with SCD found.'
    _scen(82, 'confirmation_cost', 263.0, 263.0, 438.0, 'derived',
          'Hemoglobin HPLC + CBC + hematology visit priced at CY2026 CMS rates = $263 (composition assumed).', price_year=2026)
    SCEN_SEARCHED[(82, 'action_cost')] = 'No published incremental cost of earlier SCD comprehensive care in infancy.'
    SCEN_SEARCHED[(82, 'harms_cost')] = 'No published harms cost.'
    SCEN_SEARCHED[(83, 'yield_per_100k')] = 'California detects about 5-7 HbE/beta-thal and 5-7 beta-thal major per ~530,000 newborns a year (Lorey 2000, PMID 11132231) = 1.9-2.6 per 100,000 in a high-prevalence state; no national figure found.'
    SCEN_SEARCHED[(83, 'sensitivity')] = 'No published share of deletional HBB alleles among US beta-thal major/HbE-beta-thal children.'
    SCEN_SEARCHED[(83, 'p_changed')] = 'England: 1 false negative among 67 beta-thal major cases at HbA <=1.5%, sensitivity 98.5%, 9 lost to follow-up (Daniel 2019, PMID 30249157).'
    SCEN_SEARCHED[(83, 'p_avoid')] = 'No published absolute risk difference by diagnosis route.'
    SCEN_SEARCHED[(83, 'qaly_per_event')] = 'No event-level QALY published.'
    SCEN_SEARCHED[(83, 'cost_avoided')] = 'No published cost for the event.'
    SCEN_SEARCHED[(83, 'confirmation_cost')] = 'Composition not named by a cited source; CMS component prices listed for reference.'
    SCEN_SEARCHED[(83, 'action_cost')] = 'No published incremental cost.'
    SCEN_SEARCHED[(83, 'harms_cost')] = 'No published harms cost.'
    _scen(86, 'yield_per_100k', 4.9, 4.9, 4.9, 'derived',
          'US classic CAH 1 in 14,300 (US NBS, cited in Sarafoglou 2025, PMID 38701341) x SW share 77/110 (Votava 2005, PMID 15941926) = 4.9 per 100,000.')
    _scen(86, 'sensitivity', 0.66, 0.6, 0.96, 'derived',
          'Deletions/conversions were 18.8% of classic CAH alleles in Croatia (PMID 27041116) and 22.7% in Chinese SW neonates (PMID 32959514) -> (1-0.188)^2 = 0.66 with both alleles required, 0.96 if a hemizygous point variant is flagged.')
    SCEN_SEARCHED[(86, 'p_changed')] = 'SW CAH: 0/143 missed in Sweden (PMID 24733564); 4 SW false negatives vs 45 classic true positives in Minnesota (PMID 23071209); 67% of unscreened SW crises present on or after day 14 (PMID 22241917).'
    _scen(86, 'p_avoid', 0.54, 0.54, 0.67, 'derived',
          '67% of SW crises in unscreened British newborns presented on or after day 14 (PMID 22241917); 6/6 unscreened vs 1/5 screened clinically unsuspected Australian males had salt-wasting (PMID 19012627) -> 0.67 x 0.8 = 0.54.')
    SCEN_SEARCHED[(86, 'qaly_per_event')] = 'No published event-level QALY.'
    SCEN_SEARCHED[(86, 'cost_avoided')] = 'No published cost of a neonatal SW crisis.'
    _scen(86, 'confirmation_cost', 350.0, 350.0, 437.0, 'derived',
          '17-OHP, electrolytes, renin, aldosterone, cortisol and an endocrinology visit at CY2026 CMS rates = $350 ($437 with ACTH stimulation) (composition assumed).', price_year=2026)
    SCEN_SEARCHED[(86, 'action_cost')] = 'No published incremental treatment cost; likely near 0 (comparator treated too).'
    SCEN_SEARCHED[(86, 'harms_cost')] = 'No published harms cost.'
    _scen(106, 'yield_per_100k', 0.25, 0.05, 0.89, 'derived',
          '2 GAMT cases among 811,310 NY/UT newborns screened (Hart 2021, PMID 34389248) = 0.25 per 100,000; ACHDNC review 0.5-2 per million (Ream 2023, PMID 37465909); gnomAD P/LP q^2 = 0.125 (script in this folder).')
    SCEN_SEARCHED[(106, 'sensitivity')] = 'No published variant-class spectrum for GAMT deficiency found (PMID 24071436, 24268530 abstracts give no deletion share).'
    SCEN_SEARCHED[(106, 'p_changed')] = 'not applied: the count of states screening (7, 35.5% of births) rests on state pages that were not opened, only search summaries: GAMT added to the RUSP January 2023 (Ream 2023, PMID 37465909); 7 states screening by mid-2026 (state program pages; KFF 2024 births) cover 35.5% of US births -> 0.645 unscreened x 44/48 not treated before 9 months (PMID 24268530) = 0.59.'
    SCEN_SEARCHED[(106, 'p_avoid')] = "a published or derived value exists but is not applied alone: DD/ID in 44 of 48 GAMT-deficient patients, while the 4 treated before 9 months had normal or almost normal development (Stockler-Ipsiroglu 2014, PMID 24268530); early-treated siblings outperformed older siblings (Caspi 2025, PMID 40469081). (valid only if: Event is DD/ID (any severity). The analyst's qaly_per_event (3.0) and cost_avoided (85k) were set for a 'severe developmental/seizure event' and are kept as assumptions; a lifetime ID QALY loss and cost over 40 years would be much larger than both, so apply 0.92 only with a matching DD/ID QALY and c)"
    SCEN_SEARCHED[(106, 'qaly_per_event')] = 'No published QALY loss for GAMT-related DD/ID.'
    SCEN_SEARCHED[(106, 'cost_avoided')] = 'No published event cost in PubMed; state cost-benefit PDF not opened.'
    _scen(106, 'confirmation_cost', 285.0, 285.0, 285.0, 'derived',
          'Plasma guanidinoacetate and creatine confirm the diagnosis (Ream 2023, PMID 37465909); priced 82542 x2 + 99205 at CY2026 CMS = $285 (codes assumed).', price_year=2026)
    SCEN_SEARCHED[(106, 'action_cost')] = 'No published supplement/diet cost for GAMT.'
    SCEN_SEARCHED[(106, 'harms_cost')] = 'No published harms cost.'
    SCEN_RESEARCHED_RANKS.update({106, 53, 61, 66, 73, 79, 81, 82, 83, 86})


def _batch3_syndromic_scenarios_52_and_62():
    """Classical Ehlers-Danlos syndrome and Usher syndrome scenarios."""
    _scen(52, 'yield_per_100k', 5.0, 5.0, 10.9, 'proxy_published',
          'cEDS prevalence printed as 1:20 000 (Aghajanyan 2019, PMID 30342098); gnomAD v4.1 ClinVar P/LP COL5A1+COL5A2 heterozygote frequency 10.9 per 100k (genotype upper bound).')
    _scen(52, 'sensitivity', 0.84, 0.8, 0.92, 'derived',
          'Of 102 patients meeting all major criteria, 86 had a sequenced COL5A1/COL5A2 mutation and 7 a COL5A1 null allele of unknown cause (Symoens 2012, PMID 22696272) -> 0.84; 145/168 probands had a type V collagen defect (Colman 2021, PMID 34265140).')
    SCEN_SEARCHED[(52, 'p_changed')] = 'No published age-at-diagnosis or pre-diagnosis management data for cEDS; GeneReviews says ~50% have an affected parent (PMID 20301422).'
    SCEN_SEARCHED[(52, 'p_avoid')] = 'GeneReviews lists preventive measures for cEDS but gives no risk reduction (PMID 20301422); no comparative study found.'
    SCEN_SEARCHED[(52, 'qaly_per_event')] = 'No cEDS utility or disutility study found.'
    SCEN_SEARCHED[(52, 'cost_avoided')] = 'Only an all-EDS annual excess cost exists ($17,000 per child, 2021, Schubart 2024, PMID 39022417), not a per-event cEDS cost.'
    _scen(52, 'confirmation_cost', 362.56, 362.56, 362.56, 'derived',
          'GeneReviews: diagnosis needs clinical features plus a molecular finding (PMID 20301422); CY2026 CLFS 81403 $185.20 + PFS 99204 $177.36 = $362.56.', price_year=2026)
    SCEN_SEARCHED[(52, 'action_cost')] = 'No cost study of cEDS preventive management.'
    SCEN_SEARCHED[(52, 'harms_cost')] = 'No study prices harms; genotype-clinical gap noted.'
    _scen(62, 'yield_per_100k', 3.45, 1.06, 16.7, 'published',
          'Calculated general-population prevalence of all Usher subtypes 1 in ~29,000 (range 1 in 15,000 to 1 in 94,000) (Redfield 2025, PMID 40248902).')
    _scen(62, 'sensitivity', 0.85, 0.77, 0.85, 'derived',
          'Of 427 patients, 107 MYO7A, 20 CDH23 and 236 USH2A (0.85); large rearrangements in 9% of patients (Bonnet 2016, PMID 27460420).')
    SCEN_SEARCHED[(62, 'p_changed')] = '8 of 11 USH2A children failed UNHS and were diagnosed as non-syndromic SNHL (Markova 2022, PMID 35452909); no uptake figure for genetic testing after UNHS found.'
    SCEN_SEARCHED[(62, 'p_avoid')] = 'Early-implanted USH1 reach 100% phoneme scores vs 12% when implanted >=8 y (Fehrmann 2024, PMID 38987893), but CI timing is driven by UNHS, not the genome.'
    SCEN_SEARCHED[(62, 'qaly_per_event')] = 'No Usher utility per avoided event; Dean 2017 (PMID 28082366) reports regression coefficients only.'
    SCEN_SEARCHED[(62, 'cost_avoided')] = 'No Usher cost study found.'
    _scen(62, 'confirmation_cost', 928.53, 743.33, 928.53, 'derived',
          'GeneReviews names electrophysiologic hearing and retinal tests plus molecular confirmation (PMID 20301442); CY2026 CLFS/PFS prices sum to $928.53. Bundle: 81403 x2 (two variant exons, compound heterozygote) $370.40 + 99204 $177.36 + 92652 auditory evoked potential threshold $107.88 + 92004 comprehensive eye exam $149.64 + 92273 full-field ERG $123.25 = $928.53. [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(62, 'action_cost')] = 'Surveillance components are listed in GeneReviews (PMID 20301442) but the incremental years are not published.'
    SCEN_SEARCHED[(62, 'harms_cost')] = 'No study prices harms.'


def _batch3_syndromic_scenarios_54_to_65():
    """Smith-Magenis, achromatopsia, Kabuki, Waardenburg, exostoses, Joubert, RDEB; marks nine."""
    _scen(54, 'yield_per_100k', 4.0, 4.0, 6.67, 'published',
          'SMS birth incidence 1 in 25,000, prevalence 1 in 15,000 (Falco 2017, PMID 29138588; Girirajan 2005, PMID 15788730).')
    _scen(54, 'sensitivity', 0.1, 0.1, 0.1, 'published',
          'About 10% of SMS patients carry an RAI1 mutation; the rest have a 17p11.2 deletion (Falco 2017, PMID 29138588; GeneReviews PMID 20301487).')
    SCEN_SEARCHED[(54, 'p_changed')] = 'GeneReviews: behavioral manifestations generally not recognized until >=18 months (PMID 20301487); no age-at-diagnosis distribution found.'
    SCEN_SEARCHED[(54, 'p_avoid')] = 'Tasimelteon improved worst-night sleep quality by 0.4 (Polymeropoulos 2021, PMID 34316024); no study measures events avoided by earlier diagnosis.'
    SCEN_SEARCHED[(54, 'qaly_per_event')] = 'No SMS utility found.'
    SCEN_SEARCHED[(54, 'cost_avoided')] = 'No SMS cost study found.'
    _scen(54, 'confirmation_cost', 362.56, 362.56, 1337.36, 'derived',
          'GeneReviews diagnosis by molecular testing (PMID 20301487); CY2026 CLFS 81403 $185.20 (variant) or 81229 $1,160 (deletion) + PFS 99204 $177.36.', price_year=2026)
    SCEN_SEARCHED[(54, 'action_cost')] = 'Surveillance list in GeneReviews (PMID 20301487); window years unpublished.'
    SCEN_SEARCHED[(54, 'harms_cost')] = 'No study prices harms.'
    _scen(55, 'yield_per_100k', 3.33, 1.76, 3.33, 'published',
          'Achromatopsia incidence approximately 1 in 30,000 (Zobor 2015, PMID 26304472; Tsang 2018, PMID 30578497); gnomAD engine-gene q^2 1.41/100k.')
    _scen(55, 'sensitivity', 0.8, 0.77, 0.815, 'derived',
          'CNGB3 in 485 of 1074 families, 17 with CNVs (Mayer 2017, PMID 28795510); CNGA3 in 385 of 1060 confirmed patients (Solaki 2022, PMID 35332618).')
    SCEN_SEARCHED[(55, 'p_changed')] = 'GeneReviews: nystagmus develops in the first few weeks after birth (PMID 20301591); no data on incremental management change.'
    SCEN_SEARCHED[(55, 'p_avoid')] = 'Natural course stationary (Eshel 2024, PMID 37920903); no specific therapy available (Zobor 2015, PMID 26304472).'
    SCEN_SEARCHED[(55, 'qaly_per_event')] = 'No condition-specific utility.'
    SCEN_SEARCHED[(55, 'cost_avoided')] = 'No cost study found.'
    _scen(55, 'confirmation_cost', 676.02, 490.82, 676.02, 'derived',
          'GeneReviews names exam, OCT, FAF, visual fields and ERG plus molecular confirmation (PMID 20301591); CY2026 prices sum to $676.02. Bundle: 81403 x2 $370.40 + 92004 comprehensive eye exam $149.64 + 92273 full-field ERG $123.25 + 92134 OCT $32.73 = $676.02. [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(55, 'action_cost')] = 'Components listed in GeneReviews (PMID 20301591); no cost study.'
    SCEN_SEARCHED[(55, 'harms_cost')] = 'No study prices harms.'
    _scen(56, 'yield_per_100k', 3.125, 3.125, 3.125, 'published',
          'Kabuki syndrome estimated prevalence 1 in 32 000 (Bokinni 2012, PMID 22437206).')
    _scen(56, 'sensitivity', 0.64, 0.55, 0.8, 'published',
          'KMT2D variants in 74 of 116 KS patients, 55-80% across cohorts (Banka 2012, PMID 22126750); KDM6A is 11.5% of molecular KS and 50% of KS with hyperinsulinism (Hoermann 2020, PMID 32533869); exon CNVs extremely rare (Priolo 2012, PMID 22840376).')
    SCEN_SEARCHED[(56, 'p_changed')] = 'In 24 KS-HH children, HH presented on day 1 but KS was diagnosed at 9 months to 14 years (Hoermann 2020, PMID 32533869).'
    SCEN_SEARCHED[(56, 'p_avoid')] = 'HH in 3.5% of KMT2D-KS vs 21.8% of KDM6A-KS (Hoermann 2020, PMID 32533869); CHOP recommends HH screening at KS diagnosis (Dortenzio 2025, PMID 39936499).'
    SCEN_SEARCHED[(56, 'qaly_per_event')] = 'None found.'
    SCEN_SEARCHED[(56, 'cost_avoided')] = 'None found.'
    _scen(56, 'confirmation_cost', 377.92, 362.56, 377.92, 'derived',
          'GeneReviews diagnostic criteria (PMID 21882399); HH screening at KS diagnosis recommended (Dortenzio 2025, PMID 39936499); CY2026 prices. Bundle: 81403 x1 $185.20 + 99204 $177.36 + hyperinsulinism screen at diagnosis (Dortenzio 2025) as a critical sample: glucose 82947 $3.93 + insulin 83525 $11.43 = $377.92 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(56, 'action_cost')] = 'None found.'
    SCEN_SEARCHED[(56, 'harms_cost')] = 'No study prices harms.'
    SCEN_SEARCHED[(58, 'yield_per_100k')] = 'a published or derived value exists but is not applied alone: WS global incidence 1/42,000 (Jin 2021, PMID 34456975); gnomAD engine-gene P/LP heterozygotes 10.3 per 100k (genotype). (valid only if: sensitivity is re-derived with the engine-gene share for the WS1/WS2/WS4 mix (between ~0.3 and ~0.9); the kept analyst 0.85 does not include the gene share, so do not apply this yield with it)'
    SCEN_SEARCHED[(58, 'sensitivity')] = 'MITF and SOX10 account for only 30% of WS2; EDNRB 5-6% (Issa 2017, PMID 28236341); MITF ~15% of WS2 (Read 1997, PMID 9279758).'
    SCEN_SEARCHED[(58, 'p_changed')] = 'HL in 71% of 417 WS patients, by type 52-92% (Song 2016, PMID 26100139); WS1 HL congenital, typically non-progressive (GeneReviews, PMID 20301703).'
    SCEN_SEARCHED[(58, 'p_avoid')] = 'No comparative study.'
    SCEN_SEARCHED[(58, 'qaly_per_event')] = 'No WS-specific utility.'
    SCEN_SEARCHED[(58, 'cost_avoided')] = 'None found.'
    _scen(58, 'confirmation_cost', 470.44, 362.56, 470.44, 'derived',
          'GeneReviews: molecular testing allows early screening of those at risk for hearing loss (PMID 20301703); CY2026 prices sum to $470.44. Bundle: 81403 x1 $185.20 + 99204 $177.36 + diagnostic auditory evoked potentials 92652 $107.88 = $470.44. [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(58, 'action_cost')] = 'None found.'
    SCEN_SEARCHED[(58, 'harms_cost')] = 'No study prices harms.'
    _scen(60, 'yield_per_100k', 2.08, 2.0, 2.08, 'derived',
          'HMO prevalence at least one in 50,000 with 96% penetrance (Schmale 1994, PMID 8027127; Bovee 2008, PMID 18271966) -> 2.08 genotype births per 100k.')
    _scen(60, 'sensitivity', 0.66, 0.63, 0.79, 'derived',
          'Sequencing found EXT1/EXT2 mutations in 43/63 (Jennes 2008, PMID 18165274) and 22/35 (Vink 2005, PMID 15586175) clinically diagnosed MO patients; MLPA added deletions in both.')
    SCEN_SEARCHED[(60, 'p_changed')] = 'Median age at diagnosis 3 years, ~90% with an affected parent, no accepted surveillance timeline (GeneReviews, PMID 20301413; Schmale 1994, PMID 8027127).'
    SCEN_SEARCHED[(60, 'p_avoid')] = 'Deformity rates 2-39% and average two operations (Schmale 1994, PMID 8027127); no timing-of-diagnosis effect published.'
    SCEN_SEARCHED[(60, 'qaly_per_event')] = 'None found.'
    SCEN_SEARCHED[(60, 'cost_avoided')] = 'None found.'
    _scen(60, 'confirmation_cost', 362.56, 362.56, 362.56, 'derived',
          'GeneReviews diagnostic criteria (PMID 20301413); CY2026 CLFS 81403 + PFS 99204 = $362.56.', price_year=2026)
    SCEN_SEARCHED[(60, 'action_cost')] = 'GeneReviews: no accepted timeline for surveillance (PMID 20301413).'
    SCEN_SEARCHED[(60, 'harms_cost')] = 'No study prices harms.'
    _scen(64, 'yield_per_100k', 1.7, 1.0, 1.97, 'published',
          'JS prevalence 1.7 per 100,000 aged 0-19 (Nuovo 2020, PMID 31969461); incidence 1/80,000-1/100,000 live births (Brancati 2010, PMID 20615230).')
    _scen(64, 'sensitivity', 0.24, 0.24, 0.4, 'derived',
          'AHI1 9.1%, TMEM67 8.2% and CEP290 6.9% of 219 tested JS probands; 131 solved (Nuovo 2020, PMID 31969461).')
    SCEN_SEARCHED[(64, 'p_changed')] = 'Mean age at JS diagnosis 6.67 +/- 8.10 years (Nuovo 2020, PMID 31969461); no incremental-surveillance share found.'
    SCEN_SEARCHED[(64, 'p_avoid')] = 'Retinal disease 30%, renal 25%, liver fibrosis 14% in 440 JS (Bachmann-Gagescu 2015, PMID 26092869); no avoidance estimate.'
    SCEN_SEARCHED[(64, 'qaly_per_event')] = 'None found.'
    SCEN_SEARCHED[(64, 'cost_avoided')] = 'None found.'
    _scen(64, 'confirmation_cost', 1033.75, 743.16, 1033.75, 'derived',
          'JS healthcare recommendations list molecular diagnosis, MRI, comprehensive eye exam, abdominal ultrasound, CBC, electrolytes, creatinine and urine osmolality at diagnosis (Bachmann-Gagescu 2020, PMID 31710777); CY2026 CLFS/PFS prices sum to $1,033.75. Bundle: 81403 x2 $370.40 + MRI brain 70551 $195.40 + eye exam 92004 $149.64 + abdominal US 76700 $114.23 + CBC 85025 $7.77 + electrolytes 80051 $7.01 + creatinine 82565 $5.12 + urine osmolality 83935 $6.82 + visit 99204 $177.36 = $1,033.75 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(64, 'action_cost')] = 'No priced schedule found.'
    SCEN_SEARCHED[(64, 'harms_cost')] = 'No study prices harms.'
    _scen(65, 'yield_per_100k', 0.305, 0.02, 0.665, 'published',
          'RDEB incidence 3.05 per million live births in the NEBR; published range 0.2-6.65 per million (Eichstadt 2019, PMID 31920360, citing Fine 2016, PMID 27463098).')
    _scen(65, 'sensitivity', 0.98, 0.98, 0.98, 'proxy_published',
          'COL7A1 mutations identified in 149 of 152 DEB families (98%) by sequencing (Vahidnezhad 2017, PMID 27899325).')
    SCEN_SEARCHED[(65, 'p_changed')] = 'B-VEC requires molecularly confirmed DEB (GeneReviews, PMID 20301481); label extended to birth 2025-09-15 (Krystal Biotech release).'
    SCEN_SEARCHED[(65, 'p_avoid')] = 'No timing-of-treatment estimate; Karakioulaki 2026 (PMID 40892156) unread (no abstract).'
    SCEN_SEARCHED[(65, 'qaly_per_event')] = 'DEB open-wound vignette utilities range 0.491 to -0.448 (Lewis 2026, PMID 42493719); no per-event duration.'
    SCEN_SEARCHED[(65, 'cost_avoided')] = 'DEB annual direct medical cost EUR 8,357 (Angelis 2022, PMID 36068590); no per-event US figure.'
    _scen(65, 'confirmation_cost', 547.76, 362.56, 547.76, 'derived',
          'GeneReviews: molecular testing establishes DEB, biopsy only if inconclusive (PMID 20301481); CY2026 prices. Bundle: 81403 x2 $370.40 + 99204 $177.36 = $547.76 [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]', price_year=2026)
    SCEN_SEARCHED[(65, 'action_cost')] = 'Not priced.'
    SCEN_SEARCHED[(65, 'harms_cost')] = 'No study prices harms.'
    SCEN_RESEARCHED_RANKS.update({52, 54, 55, 56, 58, 60, 62, 64, 65})


def _batch3_model_leftover_values():
    """Leftover model values: a DKA disutility, then Medicare visit, echo and counseling costs."""
    _research("neonatal_diabetes", "qaly_loss_dka", 0.05, "proxy_published",
              "disutility 0.05 per DKA episode (PSA 0 to 0.1) in an Australian childhood type 1 diabetes screening model: 'A disutility weighting "
              "of 0.05 was applied per DKA episode' (Chen 2025, PMID 41362419, Table 1, open full text), taken from McQueen 2020 (PMID 32327420); "
              "type 1 diabetes, a proxy for neonatal-diabetes DKA", rng=(0.0, 0.2), psa=(0.0, 0.1))
    CMS26.update({"81202": 280.00, "99213": round(2.85 * 33.4009, 2), "99214": round(4.06 * 33.4009, 2)})
    _research("marfan", "echo_cost", CMS26["93306"], "derived",
              f"transthoracic echocardiogram CPT 93306, CY2026 PFS non-facility 5.89 RVU x $33.4009 = ${CMS26['93306']:,.2f} {_CMS_TOKENS}",
              price_year=2026)
    _research("marfan", "clinic_visit_cost", CMS26["99214"], "derived",
              f"established-patient visit CPT 99214, CY2026 PFS non-facility = ${CMS26['99214']:,.2f} (99213 $95.19 to 99215 $192.39) {_CMS_TOKENS}",
              price_year=2026)
    for model, name, items, what in (
        ("marfan", "counselling_cost", [("81403", 3), ("99204", 2)], "targeted FBN1 confirmation and both parents' tests, genetics and cardiology visits"),
        ("cpvt", "counselling_cost", [("81403", 1), ("99204", 1)], "known-variant RYR2 confirmation and a visit"),
        ("long_qt", "counselling_cost", [("81403", 1), ("99204", 1)], "known-variant confirmation (the gene-specific LQT codes are not in the CY2026 file) and a visit"),
        ("gorlin", "counselling_cost", [("81403", 1), ("99204", 1)], "known-variant PTCH1/SUFU confirmation and a visit"),
        ("apc", "counselling_cost", [("81202", 1), ("99204", 1)], "APC known familial variant analysis (CPT 81202) and a visit"),
    ):
        v = _bundle(items)
        _research(model, name, v, "derived", f"{what}: {_bundle_text(items)} = ${v:,.2f} (CY2026 Medicare CLFS and PFS) {_CMS_TOKENS}; "
                  "bundle composition assumed (one of each test)", psa=(177.36, max(500.0, v)), price_year=2026)
    _research("gorlin", "derm_visit_cost", CMS26["99213"], "derived",
              f"annual dermatology review priced as established-patient visit CPT 99213, CY2026 PFS non-facility = ${CMS26['99213']:,.2f} "
              f"(99214 $135.61) {_CMS_TOKENS}", psa=(95.19, 135.61), price_year=2026)


def _batch3_model_leftover_notes():
    """Search notes on the parameters the researched models keep as assumptions."""
    # agent H: every kept parameter records what was searched (skipped-by-rule ones say why)
    _note_once('ctx', 'qaly_gain', 'no CTX utility, QALY or cost-effectiveness study; Zubarioglu 2025 (PMID 40702717, 86 patients) prints 100% neurological stabilization or improvement when treatment starts before 28, which corroborates the early-treatment share but gives no QALY')
    _note_once('retinoblastoma', 'qaly_loss_per_enucleation', 'no child utility for unilateral vision loss; amblyopia cost-utility analyses (Koc 2025, PMID 39756692) reuse the adult VA-based TTO utilities batch 1 already used, so the 1.07-4.36 bracket stands (owner decision on one unilateral decrement)')
    _note_once('dravet', 'preventable_share', 'no study of deaths prevented by earlier Dravet diagnosis (2024-2026 search added); 4 of 17 deaths from status epilepticus is a ceiling of 0.24 (Cooper 2016, PMID 27810515)')
    _note_once('dravet', 'utility_gain_per_year', 'no measured utility gain from earlier Dravet therapy; adjacent seizure-state utilities differ by 0.088-0.253 (Lo 2021, PMID 34774333)')
    _note_once('dravet', 'drug_cost_year', 'see param-batch1-agentB.json (dravet drug_cost_year)')
    _note_once('dravet', 'monitoring_cost', 'composition assumed: 95819 + 99204 + 2 x 99214 = $930.89 at CY2026 PFS (batch 1: about $840 at 2024 Medicare)')
    _note_once('marfan', 'screening_qaly_harm', 'no measured harm of a true presymptomatic result; parents rated a false-positive newborn screen at a median time trade-off of 0 (those who had one) to 1 week, about 0.019 QALY (Prosser 2008, PMID 18762606), and BabySeq found no persistent psychosocial effect of a monogenic risk finding (Pereira 2021, PMID 34424265)')
    _note_once('marfan', 'case_fatality', 'Marfan 30-day surgical mortality 19.5% (Farag 2023, PMID 34446289) plus a prehospital death share of 21% (men with acute aortic dissection, Marume 2023, PMID 38938331) to 48.6% (type A, OXVASC, Howard 2013, PMID 23599348): 0.21 + 0.79 x 0.195 = 0.36 (range 0.195-0.59); general-population proxy for the prehospital part')
    _note_once('marfan', 'residual_dissection', 'unchanged: interpolated between 0.06 (PMID 22133496) and 0.37 (PMID 27550511)')
    _note_once('marfan', 'ppv', 'unchanged')
    _note_once('marfan', 'post_dissection_decrement', 'unchanged: no preference-based utility for dissection survivors found')
    _note_once('marfan', 'drug_cost_year', 'unchanged')
    _note_once('marfan', 'share_known_family', 'unchanged')
    _note_once('stickler', 'share_unrecognised', "no series prints the share of Stickler carriers diagnosed only after a first RD; UK national service: diagnosis 'often overlooked, especially in adults' (Snead 2022, PMID 34611315); existing floor 0.14 (PMID 20179744, PMID 37180493)")
    _note_once('stickler', 'fellow_pro_usual', 'no US figure; in a Paris cohort 24 of 54 patients with an RD (44%) went on to bilateral RD, median 3.0 years later (Constant 2026, PMID 40930209; arithmetic on printed counts), prophylaxis status not printed')
    _note_once('stickler', 'q_label', 'see marfan screening_qaly_harm: TTO 0 to 1 week (about 0.019) for a false-positive newborn screen (PMID 18762606); no persistent psychosocial effect in BabySeq (PMID 34424265)')
    _note_once('stickler', 'q_pro_harm', 'unchanged')
    _note_once('stickler', 'visits_per_year', 'unchanged')
    _note_once('stickler', 'audio_per_year', 'unchanged')
    _note_once('stickler', 'age_pro', 'unchanged')
    _note_once('stickler', 'charge_nonocular', 'unchanged')
    _note_once('stickler', 'couple_fellow', 'unchanged')
    _note_once('cpvt', 'qaly_loss_per_death', '0.9 x 20.9 discounted life-years to birth for a death at the median pediatric CPVT onset age of 10.8 years (Roston 2015, PMID 25713214; SSA 2023 period life table, 3%) = 18.8; the 0.9 factor and the share of adult events are assumed')
    _note_once('cpvt', 'lifetime_multiplier', 'unchanged')
    _note_once('cpvt', 'surveillance_years', 'unchanged')
    _note_once('long_qt', 'surveillance_years', 'unchanged')
    _note_once('wilson', 'horizon', 'unchanged')
    _note_once('ctx', 'start_age', 'unchanged')
    _note_once('ctx', 'horizon', 'unchanged')
    _note_once('retinoblastoma', 'qaly_loss_per_death', 'see param-batch1-agentB.json')
    _note_once('gorlin', 'share_known_family', 'only 1 of 86 SUFU medulloblastomas (74 index patients, 12 relatives) was found by surveillance after presymptomatic testing (Guerrini-Rousseau 2022, PMID 35768194, PMC9613872): 1/86 = 0.012 (at most 12/86 = 0.14); SUFU only')
    _note_once('gorlin', 'qaly_loss_mb_death', '0.93 x 27.15 discounted life-years to birth for a death near age 3 after a SUFU medulloblastoma diagnosed at a median 1.5 years (PMID 35768194; SSA 2023 period life table, 3%) = 25.2; age at death and the 0.93 factor are assumptions')
    _note_once('gorlin', 'shift_to_localised', 'unchanged; 1 of 86 MBs found by surveillance (PMID 35768194)')
    _note_once('gorlin', 'morbidity_reduction_earlier_detection', 'unchanged')
    _note_once('gorlin', 'bcc_early_effect_sufu', 'unchanged; SUFU first BCC median age 43 (PMID 35768194)')
    _note_once('gorlin', 'bcc_disutility_per_year', 'unchanged')
    _note_once('gorlin', 'qaly_loss_rt_exposure', 'unchanged')
    _note_once('gorlin', 'p_sedation', 'unchanged; non-sedated MRI succeeded in 82% of selected children aged 1-7 (Jaimes 2021, PMID 32783551), not a population share')
    _note_once('gorlin', 'dental_cost_per_year', 'unchanged; 70355 = $19.37 component only')
    _note_once('gorlin', 'bcc_count_sufu', "unchanged; 'Half of them ... developed >20 BCC' among 18 SUFU patients with BCC data (PMID 35768194), selected")
    _note_once('gorlin', 'bcc_early_effect', 'unchanged')
    _note_once('gorlin', 'jaw_qaly_gain', 'unchanged')
    _note_once('gorlin', 'sedation_harm_qaly', 'unchanged')
    _note_once('gorlin', 'bcc_start_age', 'unchanged')
    _note_once('gorlin', 'usual_derm_start_age', 'unchanged')
    _note_once('gorlin', 'horizon', 'unchanged')
    _note_once('neonatal_diabetes', 'monitoring_cost', 'composition assumed: no guideline names a monitoring schedule for presymptomatic KCNJ11/ABCC8 infants (ISPAD 2022, PMID 36537518); unit prices 99214 $135.61, 82947 $3.93 (CY2026)')
    _note_once('hht', 'p_death_ich', 'no HHT-specific ICH case fatality; 21% died after a brain AVM hemorrhage in 383 radiosurgery patients, all ages (Karlsson 2020, PMID 32385636), an upper-middle proxy')
    _note_once('hht', 'harm_qaly_per_child_ct', 'one radiation-induced solid cancer per 330-480 pediatric chest CTs in girls (Miglioretti 2013, PMID 23754213), 0.0021-0.0030 per scan; QALY per induced cancer not sourced')
    _note_once('hht', 'harm_qaly_result_anxiety', 'see marfan screening_qaly_harm (PMID 18762606, PMID 34424265)')
    _note_once('hht', 'p_death_pavm_event', 'unchanged')
    _note_once('hht', 'loss_per_year_pavm_survivor', 'unchanged')
    _note_once('hht', 'p_ich_before_dx', 'unchanged')
    _note_once('hht', 'age_ich', 'unchanged')
    _note_once('tp53', 'result_anxiety_qaly', 'see marfan screening_qaly_harm')
    _note_once('tp53', 'years_lost_child_cancer_death', 'unchanged (horizon convention)')
    _note_once('aadc', 'k_age', 'younger age at eladocagene administration associated with faster and larger gains, not quantified (Curry 2026, PMID 41724580, PMC12925825)')
    _note_once('aadc', 'p_ind', 'unchanged')
    _note_once('aadc', 'p_confirm', 'unchanged')
    _note_once('aadc', 'lag', 'unchanged')
    _note_once('aadc', 'anxiety_qaly_loss', 'see marfan screening_qaly_harm')
    _note_once('rpe65', 'harm_early', 'no age-stratified CRA excess; CRA developed in all 18 young patients (Stephenson 2026, PMID 41679721) and in 50% of eyes (Sassen 2026, PMID 41379738)')
    _note_once('rpe65', 'p_u_treat', 'unchanged')
    _note_once('rpe65', 'p_late_treat', 'unchanged')
    _note_once('rpe65', 'f_late', 'unchanged')
    _note_once('rpe65', 'durability', 'unchanged')
    _note_once('rpe65', 'd_child', 'unchanged')
    _note_once('rpe65', 'p_accept', 'unchanged')
    _note_once('rpe65', 'anxiety_qaly_loss', 'see marfan screening_qaly_harm')
    _note_once('vhl', 'horizon', 'unchanged')


def _batch3_branch_yields():
    """Convention 1: the yield per 100,000 births of each researched scenario's branch genotype."""
    # (1) yield_per_100k of the nine researched scenarios: births per 100,000 with the branch genotype, the population their sourced
    # p_changed is a share of. gnomAD figures: tools/pediatric_branch_yields.py (summary and run log in param_research/yields_gnomad/).
    _G = " [web:gnomad-v4]"
    for rank, v, lo, hi, basis in (
        (102, 0.51, 0.17, 2.7, "minimum incidence of high-risk RET carriers born in Germany 1991-2000: ATA class C (codon 634) 3.7 and class D (M918T/A883F) "
                               "1.4 per million live births a year (Machens 2013, PMID 23211574) = 0.51 per 100,000 (clinical); gnomAD v4.1 genotype "
                               "prevalence of the same alleles 1.0 pooled to 2.7 US-weighted" + _G),
        (76, 0.10, 0.09, 0.56, "births with two null ARSA alleles, the genotype the row prices: ClinVar P/LP (>= 1 star) truncating alleles total q = 0.0013 in "
                               "gnomAD v4.1 non-Finnish Europeans (c.465+1G>A 74% of alleles), US-birth-weighted q^2 = 0.10 per 100,000 (genotype)" + _G +
                               "; the German/Austrian pilot found 2 infants the gate would price in 359,282 newborns, 0.56 (Laugwitz 2026, PMID 42834411)"),
        (51, 1.2, 1.18, 3.59, "KCNQ2 encephalopathy incidence 1.18 (Scotland) and 1.23 (Denmark) per 100,000 births, mean 1.2 (Lopez-Rivera 2020, PMID 32168371, "
                              "Table 1; Symonds 2019, PMID 31302675) (clinical); 2.93-3.59 predicted from de novo rates"),
        (104, 0.31, 0.15, 0.55, "11 infants with infantile Krabbe among more than 3.55 million screened (Ream 2025, PMID 40074005, open full text) = 0.31 per "
                                "100,000 (clinical, US screening); New York 1 in 394,000 (Orsini 2016, PMID 26795590)"),
        (80, 0.35, 0.11, 1.0, "5 infantile-onset Pompe infants in 1,443,903 screened: Illinois 3 of 684,290 (Burton 2020, PMID 33073003), Pennsylvania 2 of "
                              "531,139 (Ficicioglu 2020, PMID 33202836), North Carolina 0 of 228,474 (Crenshaw 2026, PMID 42691781) = 0.35 per 100,000 "
                              "(clinical, US screening); Richardson 2021 modeled 1.0 (PMID 33281187)"),
        (78, 0.25, 0.22, 0.82, "the non-deletion branch only (its p_changed 0.9 is a share of it): US screening confirmed 425 SMA in 6,244,825 infants (Belter "
                               "2024, PMID 39008286), all homozygous exon-7 deletions by design, and 3.6% of 5q SMA is deletion/point-mutation compound "
                               "heterozygous (Wirth 2000, PMID 10679938): 6.81 x 0.036 / 0.964 = 0.25 per 100,000; 10.7% (PMID 33062891) gives 0.82"),
        (57, 0.41, 0.30, 1.13, "ClinVar P/LP ATM alleles total q = 0.0021 in gnomAD v4.1 Europeans, US-birth-weighted q^2 = 0.41 per 100,000 (genotype)" + _G +
                               "; US case-finding 0.30 per 100,000 white births (Swift 1986, PMID 3788973), 1.13 in Michigan"),
        (103, 239.0, 225.0, 254.0, "carriers per 100,000 births of ClinVar P/LP MYBPC3 (159) and MYH7 (80) HCM alleles in gnomAD v4.1, US-weighted (genotype)" + _G +
                                   "; UK Biobank found HCM P/LP sarcomere variants in 0.25% of 200,584 participants (de Marvao 2021, PMID 34503678); gnomAD "
                                   "includes UK Biobank exomes, so the two are not independent"),
        (101, 335.0, 274.0, 391.0, "carriers per 100,000 births of ClinVar P/LP LDLR (333) and PCSK9 (2) alleles in gnomAD v4.1, US-weighted (genotype)" + _G +
                                   "; UK Biobank 1 in 288 Europeans, 21% of them APOB (Gratton 2023, PMID 37409534); Geisinger 1:256 with APOB (Abul-Husn 2016, "
                                   "PMID 28008010); APOB alone adds 71.5 (owner decision on APOB scope)"),
    ):
        SCEN_SEARCHED.pop((rank, "yield_per_100k"), None)
        _scen(rank, "yield_per_100k", v, lo, hi, "derived", basis)


def _batch3_assay_cost():
    """Convention 2: every scenario's assay_cost, the marginal analysis cost of one condition."""
    # (2) assay_cost of every modeled scenario: the MARGINAL analysis cost of one more condition on a genome already sequenced (reading (a)).
    fx = 1.3192                          # USD per GBP, 2025 annual average (Federal Reserve G.5A, released 2026-01-05)
    assay = round(1.0 * fx / 209, 4)
    for rank in sorted(SCEN_META):
        _scen(rank, "assay_cost", assay, round(0.5 * fx / 223, 4), round(1.5 * fx / 209, 4), "derived",
              "marginal analysis cost per condition per birth on a genome already sequenced: the Generation Study micro-costing prints "
              "'Bioinformatics and curation' at GBP 1 per newborn for the whole panel (Vu 2026, PMID 42153368, Table 1; 2025 GBP; reporting and "
              "confirmatory testing apply to positives and sit in confirmation_cost), over its 209 conditions in 463 genes (PMID 40684348) "
              f"x {fx} USD/GBP [web:fed-g5a-2026] = ${assay}; range from the table's rounding to whole pounds (GBP 0.5-1.5) and the earlier "
              "223-condition list; an equal share of the whole program cost ($6.11) is an average, not this parameter, and is not used; "
              "still never charged to the person (sequencing is sunk)", price_year=2025)


def _research_gates():
    """Allele gates for scenario rows whose gene gate admits alleles that are not the branch (2026-10-13; owner: "fix the mis-scoped gates").
    Each list names published per-allele classifications (record: docs/research/pediatric/param_research/gate_alleles.json, quotes checked
    against PubMed / PMC text; the ATA 2015 guideline full text is not open, owner-attested). Keys are GRCh38 "chrom-pos-ref-alt" as the
    engine's ClinVar table carries them; an allele the table does not list as P/LP is never priced and is left out of the lists."""
    def gate(rank, population, not_priced, exclude=(), include=()):
        g = {"population": population, "genotypes_not_priced": not_priced}
        if exclude:
            g["allele_exclude"] = sorted(exclude)
        if include:
            g["allele_include"] = sorted(include)
        SCEN_GATES.setdefault(rank, {}).update(g)

    # cystic fibrosis (ease rank 81): CF-causing CFTR genotypes only
    gate(81, "child with two CF-causing CFTR alleles (CFTR2 / CFTR-France classification)",
         "a CFTR genotype carrying an allele of varying clinical consequence: the 5T poly-T alleles c.1210-7_1210-6del (TG11-5T) and "
         "c.1210-11T>G (TG12-5T) and p.Arg117His, which are more frequent in the general population than in CF patients and rarely give a "
         "positive newborn screen (TG11-5T 0.03%, TG12-5T 0.3%; Boussaroque 2020, PMID 32327388). Non-CF-causing alleles (L997F, I148T, R75Q "
         "and others; Sosnay 2013, PMID 23974870) and p.Asp1152His (Terlizzi 2020, PMID 33322690) are not P/LP in the engine table, so they "
         "are never priced. p.Leu206Trp stays priced (CF-causing in CFTR2; owner decision flagged). R117H in cis with 5T can cause CF and "
         "phase is not read, so those children are left unpriced (under-prices)",
         exclude=("7-117548628-GTT-G", "7-117548630-T-G", "7-117530975-G-A"))
    # MEN2 (ease rank 102): the ATA high- and highest-risk codons
    gate(102, "child with a RET codon 634, 883 or 918 pathogenic variant (ATA highest / high risk; Wells 2015 ATA guideline, PMID 25810047, owner-attested)",
         "any other RET pathogenic variant (ATA moderate risk, e.g. p.Val804Met, which carried most of the admitted births, and "
         "Hirschsprung-only alleles): the branch value is early prophylactic thyroidectomy, which the guideline sets for the high and "
         "highest-risk codons; moderate-risk carriers are followed and operated on later (Wells 2015, PMID 25810047), a different action not priced here",
         include=("10-43114500-T-C", "10-43114500-T-G", "10-43114500-T-A", "10-43114501-G-A", "10-43114501-G-T", "10-43114501-G-C",
                  "10-43114502-C-G", "10-43114499-GT-TC", "10-43114499-GT-AA", "10-43114500-TG-CT", "10-43114501-GC-TT",
                  "10-43114502-CC-GG", "10-43121968-T-C", "10-43120120-GC-TT"))
    # with the gate on the ATA alleles every child the row reports is a high-risk carrier, so the yield is their genotype count: the clinical
    # minimum incidence (Machens 2013, 0.51) counts only carriers who were diagnosed and becomes the low bound
    _scen(102, "yield_per_100k", 2.764, 0.51, 3.455, "derived",
          "genotype prevalence of the ATA high and highest-risk RET alleles (codons 634, 883, 918; the row's allele gate) 2.717 per 100,000 "
          "US-weighted (gnomAD v4.1, tools/pediatric_scenario_harms.py, param_research/harms_admitted.json) / sensitivity 0.983 = 2.764, so the "
          "detected count is the genotype count; low 0.51 = the minimum clinical incidence of the same carriers born in Germany 1991-2000 "
          "(class C 3.7 and class D 1.4 per million live births a year, Machens 2013, PMID 23211574), which counts diagnosed carriers only; "
          "high +25%")
    # Waardenburg (ease rank 58): MITF E318K is a melanoma / renal cancer susceptibility allele
    gate(58, "child with a Waardenburg-causing PAX3, MITF or SOX10 variant",
         "MITF c.952G>A p.Glu318Lys (E318K; MANE c.1273G>A p.Glu425Lys): a melanoma and renal-cell carcinoma susceptibility allele "
         "(Yokoyama 2011, PMID 22080950; Bertolotto 2011, PMID 22012259), not a Waardenburg allele; the classification is inferred from these "
         "papers, which do not report Waardenburg in carriers. It carried 98.6% of the births the gate admitted",
         exclude=("3-69964940-G-A",))
    # CAH (ease rank 86): classic salt-wasting 21-hydroxylase deficiency
    gate(86, "child with two classic (severe) CYP21A2 alleles",
         "a CYP21A2 genotype carrying a non-classic allele (p.Val282Leu, p.Pro454Ser, p.Pro31Leu, p.Pro483Ser, p.Arg340His) or the "
         "simple-virilizing p.Ile173Asn: the milder allele sets the phenotype (Krone 2000, PMID 10720040; New 2013, PMID 23359698; Barbaro "
         "2015, PMID 24953648), so these children are not the salt-wasting branch. Gene conversions from the CYP21A1P pseudogene are not "
         "read reliably by short reads",
         exclude=("6-32040110-G-T", "6-32041006-C-T", "6-32038514-C-T", "6-32041093-C-T", "6-32040485-G-A", "6-32039426-T-A"))
    # Pompe (ease rank 80): infantile-onset
    gate(80, "child with two GAA alleles of infantile-onset Pompe",
         "a GAA genotype carrying c.-32-13T>G (IVS1, the common late-onset splice allele; Kroos 2007, PMID 17210890) or p.Trp746Cys "
         "(late-onset; Huang 2021, PMID 33657692): late-onset genotypes are followed, not started on enzyme replacement at birth. Other "
         "late-onset missense alleles are not listed, so some late-onset children stay priced (the onset-scope owner decision stays open)",
         exclude=("17-80104542-T-G", "17-80117016-G-C"))
    # Usher (ease rank 62): Usher syndrome, not USH2A non-syndromic retinitis pigmentosa
    gate(62, "child with two Usher-causing CDH23, MYO7A or USH2A alleles",
         "a USH2A genotype carrying p.Cys759Phe, the common non-syndromic retinitis pigmentosa allele (Rivolta 2000, PMID 10775529): "
         "homozygous or with a second missense allele it gives RP without hearing loss; with a truncating partner 8 of 31 had Usher II "
         "(Perez-Carro 2018, PMID 29912909). Phase and partner class are not modeled, so every C759F genotype is left unpriced "
         "(under-prices; owner decision)",
         exclude=("1-216247118-C-A",))
    # Krabbe (ease rank 104): infantile Krabbe
    gate(104, "child with two GALC alleles of infantile Krabbe",
         "a GALC genotype carrying a later-onset allele (p.Leu634Ser / legacy L618S, p.Gly286Asp / legacy G270D; Wenger 2021, PMID 34449528; "
         "Furuya 1997, PMID 9272171) or p.Gly284Ser (legacy G268S, varying consequence, De Gasperi 1996, PMID 8940268: owner decision); "
         "later-onset children are monitored, not transplanted at birth. p.Thr529Met, p.Tyr567Ser and p.Arg531His stay priced",
         exclude=("14-87939915-A-G", "14-87968386-C-T", "14-87968393-C-T"))
    # PKU (ease rank 87): classic PKU; PAH alleles with a published APV above 2.7 (mild PKU / mild HPA) set a milder genotype
    gate(87, "child with two classic-PKU PAH alleles (allelic phenotype value 2.7 or below)",
         "a PAH genotype carrying an allele whose published allelic phenotype value (APV) is above 2.7: the genotype phenotype is set by "
         "the milder allele (Garbade 2019, PMID 29997390: GPVs equal the higher-APV allele; 0.0-2.7 for classic PKU), so the child has mild "
         "PKU or mild hyperphenylalaninemia and is not the classic branch. 38 alleles listed; APVs as reprinted in open-access cohort tables "
         "(tools/pediatric_gate_lists.py, param_research/gate_lists.json); a PAH allele with no published APV stays priced",
         exclude=('12-102840472-C-T', '12-102840474-T-C', '12-102840477-C-T', '12-102840492-C-T', '12-102840507-G-A', '12-102843629-C-T', '12-102843676-T-C', '12-102843706-G-A', '12-102843731-T-A', '12-102844409-A-G', '12-102846904-C-G', '12-102846923-G-T', '12-102846938-G-A', '12-102846948-T-C', '12-102851687-C-T', '12-102851701-C-A', '12-102851709-C-T', '12-102852830-A-G', '12-102852923-A-G', '12-102852935-C-T', '12-102852936-G-A', '12-102855154-C-T', '12-102855177-T-C', '12-102855193-A-G', '12-102855211-G-T', '12-102855309-T-C', '12-102855313-C-G', '12-102855313-C-T', '12-102855315-C-A', '12-102866597-G-C', '12-102866599-C-T', '12-102866641-C-T', '12-102866668-G-C', '12-102877548-G-A', '12-102894804-T-A', '12-102894837-C-A', '12-102894883-T-A', '12-102912794-A-C'))
    # KCNQ2 (ease rank 51): developmental and epileptic encephalopathy
    gate(51, "child with a KCNQ2 variant rare enough to cause developmental and epileptic encephalopathy",
         "a KCNQ2 allele seen in more gnomAD v4.1 adults than a fully penetrant encephalopathy allele allows (Whiffin 2017, PMID 28518168: "
         "maximum credible allele frequency 9.24e-07 from prevalence 1.2 per 100,000, maximum allelic contribution 0.154 (upper bound of 3/48, "
         "Bidwell 2026, PMID 41250984), penetrance 1 assumed): " + 
         'p.Arg677Trp (allele count 33, at most 4 tolerated); p.Gly104Ser (allele count 9, at most 3 tolerated); p.Pro705ArgfsTer225 (allele count 4, at most 3 tolerated)' + 
         "; the test shows only that they are too frequent to be fully penetrant encephalopathy alleles, so they are not counted as the branch",
         exclude=('20-63407234-G-A', '20-63439718-C-T', '20-63407148-CG-C'))
    # Waardenburg: the E318K exclusion confirmed by the same calculation (Whiffin 2017, PMID 28518168): at the highest published
    # prevalence, 1 in 20,000 (PMID 40654559), with one allele causing every case and full penetrance, at most 51 carriers are tolerated
    # in 1,614,114 gnomAD v4.1 alleles; E318K has 4,491. Every other admitted PAX3/MITF/SOX10 allele passes (allele counts 3-9)
    SCEN_GATES[58]["genotypes_not_priced"] += ("; confirmed by calculation: at the highest published prevalence (1 in 20,000, PMID 40654559) "
                                               "and with one allele causing every case at full penetrance, a Waardenburg allele can have at most "
                                               "51 carriers among 1,614,114 gnomAD v4.1 alleles (Whiffin 2017, PMID 28518168); E318K has 4,491")


def _research_harms():
    """harms_cost of the analyst scenarios (2026-10-13): children the row reports who are not the branch x the scenario's own confirmation
    work-up. Applied only where the row's gate roughly matches its branch (implied PPV >= 0.5), its yield and confirmation cost are sourced
    and no gate decision is open; otherwise the computed figure and the reason are recorded. Record: param_research/harms.md."""
    # ── harms_cost (2026-10-13): children the row reports who are not the branch x the scenario's own confirmation work-up ──
    # computed by tools/pediatric_scenario_harms.py (docs/research/pediatric/param_research/harms_admitted.json)
    SCEN_SEARCHED[(73, 'harms_cost')] = "computed but not applied: its confirmation cost is not sourced; the row admits 109 births per 100,000 (heterozygous P/LP carriers in PKD1, PKD2, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.9829C>T 47.1; c.7065+9C>T 5.25; c.203dup 3.81); implied PPV 0.64 = 69.8 detected branch children (yield x sensitivity) / 109 genotype-positive births of the gated alleles, so 39.1 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $1,200.00 = $46,960 per 100,000 births"
    _scen(81, 'harms_cost', 1390.85, 1043.14, 2086.27, 'derived',
          "the row admits 24.6 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in CFTR, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1521_1523del 12; c.1624G>T 0.0202; c.2988+1G>A 0.0197); implied PPV 0.77 = 18.9 detected branch children (yield x sensitivity) / 24.6 genotype-positive births of the gated alleles, so 5.68 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $245.00 = $1,390.85 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(82, 'harms_cost', 3216.09, 2412.07, 4824.14, 'derived',
          "the row admits 58.6 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in HBB, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.20A>T 35; c.19G>A 2.99; c.364G>A 0.0003); implied PPV 0.79 = 46.4 detected branch children (yield x sensitivity) / 58.6 genotype-positive births of the gated alleles, so 12.2 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $263.00 = $3,216.09 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(84, 'harms_cost', 0.0, 0.0, 922.86, 'derived',
          "the row admits 0.397 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in SLC22A5, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.136C>T 0.0508; c.1400C>G 0.0162; c.248G>T 0.0099); implied PPV 1.00 = 1.4 detected branch children (yield x sensitivity) / 0.397 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $615.24 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    SCEN_SEARCHED[(78, 'harms_cost')] = "computed but not applied: no SMA PPV is derived: gnomAD SMN1 allele frequencies are unreliable at the SMN1/SMN2 paralog, and the row is now conditional on SMN1 copy number, which the pipeline does not read; the row admits 0.225 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in SMN1, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.5C>G 0.225; c.*3+1G>A 0); implied PPV 0.89 = 0.2 detected branch children (yield x sensitivity) / 0.225 genotype-positive births of the gated alleles, so 0.0249 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $773.56 = $19 per 100,000 births"
    _scen(85, 'harms_cost', 376.75, 282.57, 846.94, 'derived',
          "the row admits 5.94 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in ACADM, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.985A>G 2.96; c.199T>C 0.0588; c.600-18G>A 0.0571); implied PPV 0.89 = 5.27 detected branch children (yield x sensitivity) / 5.94 genotype-positive births of the gated alleles, so 0.667 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $564.63 = $376.75 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(86, 'harms_cost', 0.0, 0.0, 525.0, 'derived',
          "the row admits 0.593 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in CYP21A2, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.955C>T 0.165; c.1451G>C 0.0412; c.313C>G 0.0205); implied PPV 1.00 = 3.23 detected branch children (yield x sensitivity) / 0.593 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $350.00 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(51, 'harms_cost', 0.04, 0.03, 1822.9, 'derived',
          "the row admits 4.59 births per 100,000 (heterozygous P/LP carriers in KCNQ2, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.587C>G 0.378; c.833T>C 0.378; c.1720G>A 0.378); implied PPV 1.00 = 4.59 detected branch children (yield x sensitivity) / 4.59 genotype-positive births of the gated alleles, so 3.51e-05 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $1,215.27 = $0.04 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(61, 'harms_cost', 172.63, 129.48, 857.78, 'derived',
          "the row admits 3.77 births per 100,000 (live births: 8.36 biallelic P/LP conceptions (q^2) x live-birth fraction 0.45, implied prenatal demise 55%, inside the published range (42-88% of affected conceptuses die before birth: predicted conception incidence 1 in 11,435 (US carrier screening of 262,399) vs observed birth incidence 1 in 20,000 to 1 in 101,000 (Lazarin 2017, PMID 28166604)) in DHCR7, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.964-1G>C 4.5; c.452G>A 0.0428; c.907G>A 0.0114); implied PPV 0.92 = 3.47 detected branch children (yield x sensitivity) / 3.77 genotype-positive births of the gated alleles, so 0.302 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $571.85 = $172.63 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(52, 'harms_cost', 0.0, 0.0, 543.84, 'derived',
          "the row admits 3.03 births per 100,000 (heterozygous P/LP carriers in COL5A1, COL5A2, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.369+1G>T 0.525; c.196C>T 0.378; c.2701-25T>G 0.349); implied PPV 1.00 = 4.2 detected branch children (yield x sensitivity) / 3.03 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $362.56 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    SCEN_SEARCHED[(53, 'harms_cost')] = "computed but not applied: its confirmation cost is not sourced; the row admits 1.03 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in PKHD1, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.107C>T 0.0253; c.6992T>A 0.0083; c.9689del 0.0046); implied PPV 1.00 = 1.48 detected branch children (yield x sensitivity) / 1.03 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $1,500.00 = $0 per 100,000 births"
    SCEN_SEARCHED[(66, 'harms_cost')] = "computed but not applied: its confirmation cost is not sourced; the row admits 1.61 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in POLG, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.2209G>C 0.216; c.1399G>A 0.0914; c.2243G>C 0.0198); implied PPV 1.00 = 1.61 detected branch children (yield x sensitivity) / 1.61 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $2,500.00 = $0 per 100,000 births"
    _scen(62, 'harms_cost', 1910.35, 1432.76, 2865.52, 'derived',
          "the row admits 4.99 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in CDH23, MYO7A, USH2A, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.2299del 0.127; c.10073G>A 0.0896; c.12575G>A 0.0264); implied PPV 0.59 = 2.93 detected branch children (yield x sensitivity) / 4.99 genotype-positive births of the gated alleles, so 2.06 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $928.53 = $1,910.35 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(87, 'harms_cost', 746.37, 559.78, 1119.56, 'derived',
          "the row admits 4.85 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in PAH, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1222C>T 0.142; c.1315+1G>A 0.0825; c.194T>C 0.0314); implied PPV 0.73 = 3.53 detected branch children (yield x sensitivity) / 4.85 genotype-positive births of the gated alleles, so 1.32 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $564.63 = $746.37 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(54, 'harms_cost', 0.0, 0.0, 543.84, 'derived',
          "the row admits 0.177 births per 100,000 (heterozygous P/LP carriers in RAI1, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.3265C>T 0.0894; c.4678C>T 0.0872); implied PPV 1.00 = 0.4 detected branch children (yield x sensitivity) / 0.177 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $362.56 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(88, 'harms_cost', 0.0, 0.0, 846.94, 'derived',
          "the row admits 0.56 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in BTD, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1308A>C 0.0415; c.468G>T 0.0106; c.1301A>G 0.0087); implied PPV 1.00 = 0.567 detected branch children (yield x sensitivity) / 0.56 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $564.63 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(80, 'harms_cost', 0.03, 0.02, 1460.6, 'derived',
          "the row admits 0.741 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in GAA, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.2560C>T 0.0575; c.841C>T 0.0225; c.525del 0.0028); implied PPV 1.00 = 0.741 detected branch children (yield x sensitivity) / 0.741 genotype-positive births of the gated alleles, so 2.68e-05 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $973.73 = $0.03 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(89, 'harms_cost', 0.0, 0.0, 870.04, 'derived',
          "the row admits 0.333 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in GALT, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.404C>T 0.149; c.855G>T 0.0034; c.584T>C 0.0029); implied PPV 1.00 = 1.8 detected branch children (yield x sensitivity) / 0.333 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $580.03 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(55, 'harms_cost', 0.0, 0.0, 1014.03, 'derived',
          "the row admits 1.08 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in CNGA3, CNGB3, GNAT2, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1148del 0.402; c.1279C>T 0.0229; c.1694C>T 0.0059); implied PPV 1.00 = 2.66 detected branch children (yield x sensitivity) / 1.08 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $676.02 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(56, 'harms_cost', 0.01, 0.01, 566.88, 'derived',
          "the row admits 9.63 births per 100,000 (heterozygous P/LP carriers in KMT2D, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.14252-2A>G 3.9; c.5189-2A>G 0.959; c.4485C>A 0.938); implied PPV 1.00 = 9.63 detected branch children (yield x sensitivity) / 9.63 genotype-positive births of the gated alleles, so 2.03e-05 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $377.92 = $0.01 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(90, 'harms_cost', 0.0, 0.0, 846.94, 'derived',
          "the row admits 0.955 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in ACADVL, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.848T>C 0.212; c.829_831del 0.0078; c.1220G>C 0.0034); implied PPV 1.00 = 1.03 detected branch children (yield x sensitivity) / 0.955 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $564.63 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(76, 'harms_cost', 15.07, 11.3, 1343.06, 'derived',
          "the row admits 0.103 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in ARSA, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.465+1G>A 0.0558; c.418dup 0.0017; c.474C>A 0.0006); implied PPV 0.84 = 0.086 detected branch children (yield x sensitivity) / 0.103 genotype-positive births of the gated alleles, so 0.0168 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $895.37 = $15.07 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(57, 'harms_cost', 25.58, 19.18, 1350.11, 'derived',
          "the row admits 0.414 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in ATM, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.5908C>T 0.0118; c.4507C>T 0.0008; c.3802del 0.0007); implied PPV 0.93 = 0.385 detected branch children (yield x sensitivity) / 0.414 genotype-positive births of the gated alleles, so 0.0284 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $900.07 = $25.58 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(58, 'harms_cost', 0.0, 0.0, 705.66, 'derived',
          "the row admits 6.04 births per 100,000 (heterozygous P/LP carriers in PAX3, MITF, SOX10, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.887_894dup 0.785; c.706C>A 0.757; c.808C>T 0.639); implied PPV 1.00 = 6.04 detected branch children (yield x sensitivity) / 6.04 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $470.44 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(79, 'harms_cost', 0.0, 0.0, 786.0, 'derived',
          "the row admits 0.218 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in RAG1, RAG2, ADA, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.631C>T 0.0075; c.986C>T 0.0035; c.320T>C 0.0033); implied PPV 1.00 = 1.3 detected branch children (yield x sensitivity) / 0.218 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $524.00 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(60, 'harms_cost', 0.0, 0.0, 543.84, 'derived',
          "the row admits 34.3 births per 100,000 (heterozygous P/LP carriers in EXT1, EXT2, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1945C>T 9.26; c.1489_1495+12del 4.3; c.1506G>A 3.72); implied PPV 1.00 = 34.3 detected branch children (yield x sensitivity) / 34.3 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $362.56 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    SCEN_SEARCHED[(63, 'harms_cost')] = "computed but not applied: its confirmation cost is not sourced; the row admits 0.16 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in NPHP1, NPHP3, NPHP4, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.2694-2_2694-1del 0.0063; c.1271del 0.0034; c.859G>A 0.0031); implied PPV 1.00 = 0.16 detected branch children (yield x sensitivity) / 0.16 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $1,600.00 = $0 per 100,000 births"
    SCEN_SEARCHED[(83, 'harms_cost')] = "computed but not applied: its yield is not sourced; the row admits 1.23 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in HBB, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.364G>C 0.0806; c.92+5G>C 0.0733; c.79G>A 0.0232); implied PPV 0.69 = 0.85 detected branch children (yield x sensitivity) / 1.23 genotype-positive births of the gated alleles, so 0.383 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $1,400.00 = $536 per 100,000 births"
    _scen(64, 'harms_cost', 0.01, 0.01, 1550.62, 'derived',
          "the row admits 1.43 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in AHI1, CEP290, TMEM67, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.4813-2A>G 0.0341; c.1666dup 0.0333; c.622A>T 0.0081); implied PPV 1.00 = 1.43 detected branch children (yield x sensitivity) / 1.43 genotype-positive births of the gated alleles, so 1.04e-05 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $1,033.75 = $0.01 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(65, 'harms_cost', 0.0, 0.0, 821.64, 'derived',
          "the row admits 0.625 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in COL7A1, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.266+2T>C 0.0301; c.6527dup 0.0038; c.7120G>A 0.0028); implied PPV 1.00 = 0.625 detected branch children (yield x sensitivity) / 0.625 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $547.76 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(101, 'harms_cost', 12671.94, 9503.96, 19007.92, 'derived',
          "the row admits 335 births per 100,000 (heterozygous P/LP carriers in LDLR, PCSK9, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1444G>A 11.6; c.2230C>T 10.3; c.1027G>A 8.8); implied PPV 0.90 = 302 detected branch children (yield x sensitivity) / 335 genotype-positive births of the gated alleles, so 33.7 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $375.95 = $12,671.94 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(102, 'harms_cost', 0.29, 0.22, 1038.36, 'derived',
          "the row admits 2.72 births per 100,000 (heterozygous P/LP carriers in RET, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1900T>C 2.1; c.1901G>T 0.378; c.1900T>G 0.152); implied PPV 1.00 = 2.72 detected branch children (yield x sensitivity) / 2.72 genotype-positive births of the gated alleles, so 0.000417 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $692.24 = $0.29 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(103, 'harms_cost', 1492.03, 1119.02, 2238.04, 'derived',
          "the row admits 239 births per 100,000 (heterozygous P/LP carriers in MYBPC3, MYH7, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1504C>T 21.4; c.1790G>A 11.2; c.3330+5G>C 8.33); implied PPV 0.99 = 237 detected branch children (yield x sensitivity) / 239 genotype-positive births of the gated alleles, so 2.6 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $574.65 = $1,492.03 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(104, 'harms_cost', 0.0, 0.0, 1168.83, 'derived',
          "the row admits 0.0767 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in GALC, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1472del 0.0013; c.195G>C 0.0013; c.1586C>T 0.001); implied PPV 1.00 = 0.208 detected branch children (yield x sensitivity) / 0.0767 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $779.22 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(106, 'harms_cost', 0.0, 0.0, 427.5, 'derived',
          "the row admits 0.107 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in GAMT, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.327G>A 0.0184; c.522G>A 0.0018; c.59G>C 0.0015); implied PPV 1.00 = 0.212 detected branch children (yield x sensitivity) / 0.107 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $285.00 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(107, 'harms_cost', 0.0, 0.0, 846.94, 'derived',
          "the row admits 0.19 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in BCKDHA, BCKDHB, DBT, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.670G>T 0.0088; c.901C>T 0.006; c.832G>A 0.0048); implied PPV 1.00 = 0.306 detected branch children (yield x sensitivity) / 0.19 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $564.63 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(108, 'harms_cost', 0.0, 0.0, 873.82, 'derived',
          "the row admits 0.0384 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in CBS, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.572C>T 0.0136; c.341C>T 0.0016; c.1058C>T 0.001); implied PPV 1.00 = 0.339 detected branch children (yield x sensitivity) / 0.0384 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $582.55 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(109, 'harms_cost', 0.0, 0.0, 925.65, 'derived',
          "the row admits 0.106 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in FAH, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.1062+5G>A 0.0113; c.554-1G>T 0.0042; c.192G>T 0.0014); implied PPV 1.00 = 0.162 detected branch children (yield x sensitivity) / 0.106 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $617.10 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")
    _scen(110, 'harms_cost', 0.0, 0.0, 896.93, 'derived',
          "the row admits 0.236 births per 100,000 (biallelic P/LP genotypes, homozygous or unphased compound heterozygous, q^2 in PCCA, PCCB, gnomAD v4.1 US-weighted [web:gnomad-v4]; top: c.990dup 0.0261; c.1304A>G 0.0236; c.1899+4_1899+7del 0.0074); implied PPV 1.00 = 0.236 detected branch children (yield x sensitivity) / 0.236 genotype-positive births of the gated alleles, so 0 per 100,000 are reported but not the branch; each triggers the scenario's confirmation work-up $597.95 = $0.00 per 100,000 births; the false-positive work-up only (parental anxiety is a QALY harm, not this cost); high bound at least one such child per 100,000")


def _research_align():
    """Branch alignment (2026-10-13; owner: "fix the flagged gates too"): rows whose gate still admits mostly genotypes that are not the
    branch after every published allele list (implied PPV below 0.5). The row's yield becomes every genotype the gate admits, and the
    branch value is spread over them: p_changed x PPV, so an admitted child carries the branch's expected value, not its full value.
    harms is then 0 (the non-branch children are inside the row). Runs after _research_harms, which it overrides for these rows.
    Record: param_research/gates.md."""
    # ── branch alignment (2026-10-13): the gate admits more than the branch and no published allele list narrows it ──
    _scen(51, 'yield_per_100k', 4.7305, 3.5479, 5.9131, 'derived',
          "branch alignment: the row's gate admits 4.59 genotype-positive births per 100,000 (P/LP carriers in KCNQ2, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 1.16 (implied PPV 0.25); no published allele list separates the branch; the branch figure is the earlier sourced yield (1.2 per 100,000: KCNQ2 encephalopathy incidence 1.18 (Scotland) and 1.23 (Denmark) per 100,000 births, mean 1.2 (Lopez-Rivera 2020, PMID 32168371, Table 1; Symonds 2019, PMID 31302675) (clinical); 2.93-3.59 predicted from de novo rates); yield = every admitted genotype / sensitivity 0.97 = 4.73 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(51, 'p_changed')] = (0.2536710345147414, "branch alignment: the row's gate admits 4.59 genotype-positive births per 100,000 (P/LP carriers in KCNQ2, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 1.16 (implied PPV 0.25); no published allele list separates the branch; the branch figure is the earlier sourced yield (1.2 per 100,000: KCNQ2 encephalopathy incidence 1.18 (Scotland) and 1.23 (Denmark) per 100,000 births, mean 1.2 (Lopez-Rivera 2020, PMID 32168371, Table 1; Symonds 2019, PMID 31302675) (clinical); 2.93-3.59 predicted from de novo rates); the branch value applies to the branch share only, so p_changed = 0.35 x PPV 0.25 = 0.08879 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((51, 'harms_cost'), None)
    _scen(51, 'harms_cost', 0.0, 0.0, 1215.27, 'derived',
          "branch alignment: the row's gate admits 4.59 genotype-positive births per 100,000 (P/LP carriers in KCNQ2, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 1.16 (implied PPV 0.25); no published allele list separates the branch; the branch figure is the earlier sourced yield (1.2 per 100,000: KCNQ2 encephalopathy incidence 1.18 (Scotland) and 1.23 (Denmark) per 100,000 births, mean 1.2 (Lopez-Rivera 2020, PMID 32168371, Table 1; Symonds 2019, PMID 31302675) (clinical); 2.93-3.59 predicted from de novo rates); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(51, {})['branch_aligned'] = 0.2536710345147414
    _scen(80, 'yield_per_100k', 0.8715, 0.6536, 1.0894, 'derived',
          "branch alignment: the row's gate admits 0.741 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in GAA, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.297 (implied PPV 0.40); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.35 per 100,000: 5 infantile-onset Pompe infants in 1,443,903 screened: Illinois 3 of 684,290 (Burton 2020, PMID 33073003), Pennsylvania 2 of 531,139 (Ficicioglu 2020, PMID 33202836), North Carolina 0 of 228,474 (Crenshaw 2026, PMID 42691781) = 0.35 per 100,000 (clinical, US screening); Richardson 2021 modeled 1.0 (PMID 33281187)); yield = every admitted genotype / sensitivity 0.85 = 0.872 per 100,000, so the detected count is the gnomAD count")
    _scen(80, 'p_changed', 0.005221, 0.004418, 0.006024, 'derived',
          "branch alignment: the row's gate admits 0.741 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in GAA, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.297 (implied PPV 0.40); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.35 per 100,000: 5 infantile-onset Pompe infants in 1,443,903 screened: Illinois 3 of 684,290 (Burton 2020, PMID 33073003), Pennsylvania 2 of 531,139 (Ficicioglu 2020, PMID 33202836), North Carolina 0 of 228,474 (Crenshaw 2026, PMID 42691781) = 0.35 per 100,000 (clinical, US screening); Richardson 2021 modeled 1.0 (PMID 33281187)); the branch value applies to the branch share only, so p_changed = 0.013 x PPV 0.40 = 0.005221")
    SCEN_SEARCHED.pop((80, 'harms_cost'), None)
    _scen(80, 'harms_cost', 0.0, 0.0, 973.73, 'derived',
          "branch alignment: the row's gate admits 0.741 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in GAA, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.297 (implied PPV 0.40); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.35 per 100,000: 5 infantile-onset Pompe infants in 1,443,903 screened: Illinois 3 of 684,290 (Burton 2020, PMID 33073003), Pennsylvania 2 of 531,139 (Ficicioglu 2020, PMID 33202836), North Carolina 0 of 228,474 (Crenshaw 2026, PMID 42691781) = 0.35 per 100,000 (clinical, US screening); Richardson 2021 modeled 1.0 (PMID 33281187)); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(80, {})['branch_aligned'] = 0.40159187158537873
    _scen(58, 'yield_per_100k', 7.1095, 5.3321, 8.8869, 'derived',
          "branch alignment: the row's gate admits 6.04 genotype-positive births per 100,000 (P/LP carriers in PAX3, MITF, SOX10, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.85 (implied PPV 0.14); no published allele list separates the branch; the branch figure is the analyst's assumed yield (1 per 100,000), so the PPV is an assumption; yield = every admitted genotype / sensitivity 0.85 = 7.11 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(58, 'p_changed')] = (0.14065707243714035, "branch alignment: the row's gate admits 6.04 genotype-positive births per 100,000 (P/LP carriers in PAX3, MITF, SOX10, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.85 (implied PPV 0.14); no published allele list separates the branch; the branch figure is the analyst's assumed yield (1 per 100,000), so the PPV is an assumption; the branch value applies to the branch share only, so p_changed = 0.15 x PPV 0.14 = 0.0211 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((58, 'harms_cost'), None)
    _scen(58, 'harms_cost', 0.0, 0.0, 470.44, 'derived',
          "branch alignment: the row's gate admits 6.04 genotype-positive births per 100,000 (P/LP carriers in PAX3, MITF, SOX10, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.85 (implied PPV 0.14); no published allele list separates the branch; the branch figure is the analyst's assumed yield (1 per 100,000), so the PPV is an assumption; after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(58, {})['branch_aligned'] = 0.14065707243714035
    _scen(56, 'yield_per_100k', 15.0479, 11.2859, 18.8099, 'derived',
          "branch alignment: the row's gate admits 9.63 genotype-positive births per 100,000 (P/LP carriers in KMT2D, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 2 (implied PPV 0.21); no published allele list separates the branch; the branch figure is the earlier sourced yield (3.125 per 100,000: Kabuki syndrome estimated prevalence 1 in 32 000 (Bokinni 2012, PMID 22437206).); yield = every admitted genotype / sensitivity 0.64 = 15 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(56, 'p_changed')] = (0.20766973617513831, "branch alignment: the row's gate admits 9.63 genotype-positive births per 100,000 (P/LP carriers in KMT2D, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 2 (implied PPV 0.21); no published allele list separates the branch; the branch figure is the earlier sourced yield (3.125 per 100,000: Kabuki syndrome estimated prevalence 1 in 32 000 (Bokinni 2012, PMID 22437206).); the branch value applies to the branch share only, so p_changed = 0.4 x PPV 0.21 = 0.08307 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((56, 'harms_cost'), None)
    _scen(56, 'harms_cost', 0.0, 0.0, 377.92, 'derived',
          "branch alignment: the row's gate admits 9.63 genotype-positive births per 100,000 (P/LP carriers in KMT2D, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 2 (implied PPV 0.21); no published allele list separates the branch; the branch figure is the earlier sourced yield (3.125 per 100,000: Kabuki syndrome estimated prevalence 1 in 32 000 (Bokinni 2012, PMID 22437206).); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(56, {})['branch_aligned'] = 0.20766973617513831
    _scen(60, 'yield_per_100k', 52.0187, 39.014, 65.0234, 'derived',
          "branch alignment: the row's gate admits 34.3 genotype-positive births per 100,000 (P/LP carriers in EXT1, EXT2, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 1.37 (implied PPV 0.04); no published allele list separates the branch; the branch figure is the earlier sourced yield (2.08 per 100,000: HMO prevalence at least one in 50,000 with 96% penetrance (Schmale 1994, PMID 8027127; Bovee 2008, PMID 18271966) -> 2.08 genotype births per 100k.); yield = every admitted genotype / sensitivity 0.66 = 52 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(60, 'p_changed')] = (0.0399856257866729, "branch alignment: the row's gate admits 34.3 genotype-positive births per 100,000 (P/LP carriers in EXT1, EXT2, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 1.37 (implied PPV 0.04); no published allele list separates the branch; the branch figure is the earlier sourced yield (2.08 per 100,000: HMO prevalence at least one in 50,000 with 96% penetrance (Schmale 1994, PMID 8027127; Bovee 2008, PMID 18271966) -> 2.08 genotype births per 100k.); the branch value applies to the branch share only, so p_changed = 0.4 x PPV 0.04 = 0.01599 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((60, 'harms_cost'), None)
    _scen(60, 'harms_cost', 0.0, 0.0, 362.56, 'derived',
          "branch alignment: the row's gate admits 34.3 genotype-positive births per 100,000 (P/LP carriers in EXT1, EXT2, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 1.37 (implied PPV 0.04); no published allele list separates the branch; the branch figure is the earlier sourced yield (2.08 per 100,000: HMO prevalence at least one in 50,000 with 96% penetrance (Schmale 1994, PMID 8027127; Bovee 2008, PMID 18271966) -> 2.08 genotype births per 100k.); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(60, {})['branch_aligned'] = 0.0399856257866729
    _scen(64, 'yield_per_100k', 5.9693, 4.477, 7.4616, 'derived',
          "branch alignment: the row's gate admits 1.43 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in AHI1, CEP290, TMEM67, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.408 (implied PPV 0.28); no published allele list separates the branch; the branch figure is the earlier sourced yield (1.7 per 100,000: JS prevalence 1.7 per 100,000 aged 0-19 (Nuovo 2020, PMID 31969461); incidence 1/80,000-1/100,000 live births (Brancati 2010, PMID 20615230).); yield = every admitted genotype / sensitivity 0.24 = 5.97 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(64, 'p_changed')] = (0.2847884404170576, "branch alignment: the row's gate admits 1.43 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in AHI1, CEP290, TMEM67, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.408 (implied PPV 0.28); no published allele list separates the branch; the branch figure is the earlier sourced yield (1.7 per 100,000: JS prevalence 1.7 per 100,000 aged 0-19 (Nuovo 2020, PMID 31969461); incidence 1/80,000-1/100,000 live births (Brancati 2010, PMID 20615230).); the branch value applies to the branch share only, so p_changed = 0.35 x PPV 0.28 = 0.09968 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((64, 'harms_cost'), None)
    _scen(64, 'harms_cost', 0.0, 0.0, 1033.75, 'derived',
          "branch alignment: the row's gate admits 1.43 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in AHI1, CEP290, TMEM67, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.408 (implied PPV 0.28); no published allele list separates the branch; the branch figure is the earlier sourced yield (1.7 per 100,000: JS prevalence 1.7 per 100,000 aged 0-19 (Nuovo 2020, PMID 31969461); incidence 1/80,000-1/100,000 live births (Brancati 2010, PMID 20615230).); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(64, {})['branch_aligned'] = 0.2847884404170576
    _scen(65, 'yield_per_100k', 0.6378, 0.4784, 0.7973, 'derived',
          "branch alignment: the row's gate admits 0.625 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in COL7A1, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.299 (implied PPV 0.48); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.305 per 100,000: RDEB incidence 3.05 per million live births in the NEBR; published range 0.2-6.65 per million (Eichstadt 2019, PMID 31920360, citing Fine 2016, PMID 27463098).); yield = every admitted genotype / sensitivity 0.98 = 0.638 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(65, 'p_changed')] = (0.478208995534593, "branch alignment: the row's gate admits 0.625 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in COL7A1, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.299 (implied PPV 0.48); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.305 per 100,000: RDEB incidence 3.05 per million live births in the NEBR; published range 0.2-6.65 per million (Eichstadt 2019, PMID 31920360, citing Fine 2016, PMID 27463098).); the branch value applies to the branch share only, so p_changed = 0.2 x PPV 0.48 = 0.09564 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((65, 'harms_cost'), None)
    _scen(65, 'harms_cost', 0.0, 0.0, 547.76, 'derived',
          "branch alignment: the row's gate admits 0.625 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in COL7A1, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.299 (implied PPV 0.48); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.305 per 100,000: RDEB incidence 3.05 per million live births in the NEBR; published range 0.2-6.65 per million (Eichstadt 2019, PMID 31920360, citing Fine 2016, PMID 27463098).); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(65, {})['branch_aligned'] = 0.478208995534593
    _scen(110, 'yield_per_100k', 0.2777, 0.2083, 0.3471, 'derived',
          "branch alignment: the row's gate admits 0.236 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in PCCA, PCCB, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.0638 (implied PPV 0.27); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.075 per 100,000: 63 PA per 11,750,876 US births = 0.536/100k (Sontag 2020, PMID 32915168) x 14% late onset (Sass, cited in Grünert 2013, PMID 23305374; range 8-29%) = 0.075/100k.); yield = every admitted genotype / sensitivity 0.85 = 0.278 per 100,000, so the detected count is the gnomAD count")
    SCEN_SCALE[(110, 'p_changed')] = (0.27010050028369004, "branch alignment: the row's gate admits 0.236 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in PCCA, PCCB, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.0638 (implied PPV 0.27); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.075 per 100,000: 63 PA per 11,750,876 US births = 0.536/100k (Sontag 2020, PMID 32915168) x 14% late onset (Sass, cited in Grünert 2013, PMID 23305374; range 8-29%) = 0.075/100k.); the branch value applies to the branch share only, so p_changed = 0.05 x PPV 0.27 = 0.0135 (the unscaled p_changed is the analyst's assumption, so this stays an assumption: scaled, not sourced)")
    SCEN_SEARCHED.pop((110, 'harms_cost'), None)
    _scen(110, 'harms_cost', 0.0, 0.0, 597.95, 'derived',
          "branch alignment: the row's gate admits 0.236 genotype-positive births per 100,000 (biallelic P/LP genotypes, q^2 in PCCA, PCCB, gnomAD v4.1 US-weighted [web:gnomad-v4]; tools/pediatric_scenario_harms.py) of which the branch is 0.0638 (implied PPV 0.27); no published allele list separates the branch; the branch figure is the earlier sourced yield (0.075 per 100,000: 63 PA per 11,750,876 US births = 0.536/100k (Sontag 2020, PMID 32915168) x 14% late onset (Sass, cited in Grünert 2013, PMID 23305374; range 8-29%) = 0.075/100k.); after alignment the non-branch children are inside the row and their confirmation is charged per detected child, so no separate false-positive cost remains (high bound one extra work-up per 100,000)")
    SCEN_GATES.setdefault(110, {})['branch_aligned'] = 0.27010050028369004
    # nephronophthisis: no admitted child is outside the branch, checked independently of the gnomAD count (2026-10-13)
    SCEN_SEARCHED.pop((63, "harms_cost"), None)
    _scen(63, "harms_cost", 0.0, 0.0, 0.0, "derived",
          "the row admits 0.16 short-variant genotype births per 100,000 (gnomAD v4.1), below the independent estimate of the branch, "
          "0.39-0.49 (incidence 1 in 50,000 to 1 in 61,800, PMID 4470904 and PMID 10196704, x the short-variant share 0.24, König 2017, "
          "PMID 29146700), so no admitted child is outside the branch: false positives x confirmation cost = 0 whatever the confirmation "
          "cost (which is not sourced)")
    SCEN_GATES.setdefault(63, {})["harms_zero_checked"] = True


def _research_step3():
    """SMA, mitochondrial and nephronophthisis rows (2026-10-13; owner: "fix mitochondrial, nephronophthisis and SMA too"). Each row's
    branch is restated as what the engine can read; the analyst_scenario record keeps the analyst's own branch. Record: param_research/gates.md."""
    # ── SMA (ease rank 78): the branch is one SMN1 deletion allele (invisible to short reads) in trans with a point mutation ──
    SCEN_GATES[78] = {
        "single_heterozygote": True,
        "population": ("child with one SMN1 point-mutation P/LP allele whose other SMN1 allele is deleted (deletion/point-mutation SMA, "
                       "missed by exon-7 newborn screening)"),
        "genotypes_not_priced": ("a homozygous or two-allele SMN1 point-mutation call: SMN1-specific point-mutation calling from short "
                                 "reads is not established because SMN1 and SMN2 are near-identical paralogs (Chen 2020, PMID 32066871), "
                                 "so these calls are not priced; the branch child carries ONE visible allele"),
        "conditional_context": ("priced only if SMN1 copy-number analysis shows one SMN1 copy (the other allele deleted); no SMN1 copy "
                                "number was read for this run (the DRAGEN SMN caller output, <prefix>.smn.tsv or <prefix>.targeted.json, "
                                "which calls it from genomes, Chen 2020, PMID 32066871), so the value is shown in the conditional ledger "
                                "and not in the totals"),
        # read from the SMN caller output when supplied (core.smn_calls, 2026-10-13): one SMN1 copy prices the row in the totals; zero
        # (homozygous deletion, found by exon-7 newborn screening) or two or more (a second SMN1 allele present) refuse it
        "copy_number_gate": {"gene": "SMN1", "copies": 1},
    }
    # ── mitochondrial (ease rank 66): the readable, actionable subgroup is biallelic POLG, for which valproate is contraindicated ──
    SCEN_GATES[66] = {
        "genes": ["POLG"],
        "population": "child with two POLG P/LP alleles, for whom valproate is contraindicated (FDA label)",
        "genotypes_not_priced": (
            "SURF1 (Leigh syndrome): no disease-modifying treatment is available (Ling 2025, PMID 40893166), so a genomic result changes "
            "no action that is priced here; mtDNA variants are not read by this row. The analyst's branch, a 'treatable nuclear/mtDNA "
            "subgroup', is restated as the POLG valproate decision, the one action with a label and outcome data (owner decision flagged)"),
    }
    _scen(66, "yield_per_100k", 1.6052, 1.2039, 2.0065, "derived",
          "biallelic P/LP POLG genotypes (homozygous or unphased compound heterozygous, q^2 within ancestry) 1.6052 per 100,000 births, "
          "gnomAD v4.1 US-weighted (tools/pediatric_scenario_harms.py; top c.2209G>C, c.1399G>A p.Ala467Thr, c.2243G>C p.Trp748Ser); "
          "the valproate contraindication covers every POLG mitochondrial disorder, so every biallelic genotype is the branch; +-25%")
    SCEN_SEARCHED[(66, "sensitivity")] = ("not researched (2026-10-13): the restated branch is defined as the short-variant POLG genotype the "
                                          "engine reads, so no measured sensitivity applies; POLG copy-number changes and deep-intronic "
                                          "alleles outside it are not counted")
    SCEN_SCALE[(66, "sensitivity")] = (1 / 0.65, "set to 1 by the branch definition: the branch is the short-variant POLG genotype the "
                                                 "engine reads (not a measured sensitivity)")
    _scen(66, "p_changed", 0.225, 0.123, 0.375, "derived",
          "9 of 40 French children with biallelic POLG variants (all 9 in the 24-child neurologic subset) were given valproate 'prescribed "
          "by professionals unaware of mitochondrial dysfunction' before diagnosis (Rötig 2024, PMID 38975049, open full text); Wilson 95% "
          "interval; a national referral series")
    _scen(66, "p_avoid", 0.444, 0.189, 0.733, "derived",
          "event = death from valproate-precipitated hepatic failure: 4 of the 9 valproate-exposed children died of it and 5 of 9 did not "
          "develop hepatic dysfunction (Rötig 2024, PMID 38975049); Wilson 95% interval. Consistent with the systematic review: 53 of 102 "
          "published valproate-exposed POLG patients died, 8 of them of causes unrelated to valproate, 45/102 = 0.44 (Ratnaike 2024, "
          "PMID 38860231, open full text; case-report literature). A measured effect, not the avoid-the-drug E=1 evidence tier")
    SCEN_SEARCHED.update({
        (66, "qaly_per_event"): ("set by the analyst on the old 'treatable subgroup' event; for the valproate death no QALY figure was found "
                                 "(searched: POLG valproate liver failure cohort/QALY/utility). Children with childhood-onset POLG died at "
                                 "3 months to 10 years and 6 of 40 survived (Rötig 2024, PMID 38975049), so a death avoided gains a short "
                                 "and impaired survival, which the analyst's 2.0 may overstate"),
        (66, "cost_avoided"): ("set by the analyst on the old event; no cost of valproate-induced liver failure in POLG found (searched: "
                               "POLG valproate liver transplant cost; acute liver failure pediatric cost); 2 of 26 A467T/W748S patients "
                               "had a liver transplant (Tzoulis 2006, PMID 16638794)"),
        (66, "action_cost"): ("set by the analyst on the old event; the new action is choosing another anticonvulsant, which the child "
                              "receives either way, so the incremental cost is probably near zero; no priced source found"),
        (66, "confirmation_cost"): ("set by the analyst on the old event; POLG targeted confirmation and parental testing were not priced "
                                    "(no POLG-specific CPT row in the CY2026 CLFS file)"),
    })
    # ── nephronophthisis (ease rank 63): the readable branch is a biallelic short-variant genotype ──
    SCEN_GATES[63] = {
        "population": ("child with a biallelic short-variant NPHP1, NPHP3 or NPHP4 genotype before CKD signs (an NPHP1 deletion in trans "
                       "with a point mutation reads as a homozygous point mutation and is included)"),
        "genotypes_not_priced": ("the homozygous whole-gene NPHP1 deletion, the analyst's branch and the commonest genotype (60 of 97 "
                                 "genetically solved children, König 2017, PMID 29146700): a short-variant screen cannot see it, and the "
                                 "engine's CNV/SV reader treats a deletion as supporting evidence only, never as a priced genotype "
                                 "(owner decision flagged: the branch is redefined)"),
    }
    _scen(63, "yield_per_100k", 0.1597, 0.1198, 0.49, "derived",
          "biallelic P/LP NPHP1/NPHP3/NPHP4 short-variant genotypes 0.1597 per 100,000 births, gnomAD v4.1 US-weighted (NPHP1 0.017, NPHP3 "
          "0.092, NPHP4 0.051; tools/pediatric_scenario_harms.py); low -25%; high 0.49 = the clinical incidence, 1 in 50,000 (Lirenman 1974, "
          "PMID 4470904) to 1 in 61,800 (Ala-Mello 1999, PMID 10196704), x the short-variant-detectable share 37/152 = 0.24 (König 2017, "
          "PMID 29146700): 0.39-0.49. The gnomAD count is about a third of the incidence-based figure (ClinVar lists only known alleles)")
    SCEN_SCALE[(63, "sensitivity")] = (1 / 0.8, "set to 1 by the branch definition: the branch is the short-variant genotype the engine "
                                                "reads (not a measured sensitivity)")
    SCEN_SEARCHED[(63, "sensitivity")] = ("no measured sensitivity applies to the restated branch (2026-10-13); for the analyst's branch: "
                                          + SCEN_SEARCHED[(63, "sensitivity")])
    _scen(63, "p_changed", 0.65, 0.524, 0.758, "derived",
          "39 of 60 children with nephronophthisis-related ciliopathy were diagnosed after an incidental raised creatinine or non-specific "
          "CKD symptoms (Tang 2022, PMID 33323469), read as diagnosed after CKD was established; Wilson 95% interval; a Chinese cohort")



def _research_step4():
    """Smith-Lemli-Opitz and Smith-Magenis rows (2026-10-13): both admitted mostly genotypes that are not their branch (implied PPV 0.11
    and 0.14) and no published per-allele list separates the branch. Smith-Magenis is restated as what the engine can read; Smith-Lemli-
    Opitz gets a sourced branch figure. Both are then branch-aligned in _research_align. Record: param_research/gates.md."""
    # ── Smith-Magenis (ease rank 54): the readable branch is an intragenic RAI1 variant; ~90% of SMS is the 17p11.2 deletion ──
    SCEN_GATES[54] = {
        "population": "child with an intragenic RAI1 P/LP variant (point-mutation Smith-Magenis syndrome, about 10% of SMS)",
        "genotypes_not_priced": ("the 17p11.2 deletion, about 90% of SMS (Falco 2017, PMID 29138588): a short-variant screen cannot see it, "
                                 "and the engine's CNV/SV reader treats a deletion as supporting evidence only, never as a priced genotype "
                                 "(owner decision flagged: the branch is restated); and every RAI1 likely-pathogenic missense allele in the "
                                 "engine's ClinVar table. Three are seen in gnomAD v4.1 adults, p.Arg592Trp (4 carriers), p.Arg1147Gln (5) and "
                                 "p.Arg1198Ser (1): SMS is a de novo childhood disorder, so an allele carried by unaffected adults is not "
                                 "counted as the branch (owner decision, 2026-10-13: \"exclude the RAI1 missense alleles\"). The other three, "
                                 "17-17793577-C-G, 17-17793670-C-G and 17-17798017-G-A, are absent from gnomAD and are excluded as a class "
                                 "(owner decision, 2026-10-13: \"exclude the other three RAI1 missense too\"). No published per-allele "
                                 "classification excludes any of the six; truncating RAI1 variants stay priced"),
        "allele_exclude": sorted(("17-17793577-C-G", "17-17793670-C-G", "17-17794722-C-T", "17-17796388-G-A", "17-17796542-G-T",
                                  "17-17798017-G-A")),
    }
    _scen(54, "yield_per_100k", 0.4, 0.4, 0.6667, "derived",
          "SMS birth incidence 1 in 25,000 = 4.0 per 100,000 (Falco 2017, PMID 29138588; Girirajan 2005, PMID 15788730) x the share with an "
          "RAI1 mutation rather than the 17p11.2 deletion, about 10% (Falco 2017; GeneReviews PMID 20301487) = 0.4 intragenic-RAI1 births per "
          "100,000; high: prevalence 1 in 15,000 x 0.10 = 0.667")
    SCEN_SOURCED[54].pop("sensitivity", None)
    SCEN_SCALE[(54, "sensitivity")] = (1 / 0.8, "set to 1 by the branch definition: the branch is the intragenic RAI1 variant the engine "
                                                "reads (not a measured sensitivity); the 10% RAI1 share that was the sensitivity is now in the yield")
    SCEN_SEARCHED[(54, "sensitivity")] = ("no measured sensitivity applies to the restated branch (2026-10-13); for the analyst's branch "
                                          "(deletion or variant) 0.10, the RAI1 share (Falco 2017, PMID 29138588)")
    # ── Smith-Lemli-Opitz (ease rank 61): a sourced live-birth incidence replaces the scenario's standardized yield ──
    SCEN_SEARCHED.pop((61, "yield_per_100k"), None)
    _scen(61, "yield_per_100k", 3.7736, 1.4213, 4.4053, "published",
          "incidence of SLOS in Ontario at least 1 in 26,500 pregnancies, 5 unrelated 7DHC-confirmed cases among 132,000 births in 12 months, "
          "1999-2000 (Nowaczyk 2001, PMID 11471166; owner decision 2026-10-13: \"use the Ontario incidence for SLO\"); high: at least 1 in "
          "22,700 in Ontarians of European origin (same study); low: the Canadian national minimum, 1 in 70,358 live births, 35 confirmed "
          "cases in 3 years of pediatric surveillance, 18% mildly affected (Nowaczyk 2004, PMID 15480380). The gnomAD genotype count is "
          "higher because 42-88% of affected conceptuses die before birth (Lazarin 2017, PMID 28166604)")
    # the confirmation work-up, priced from the CY2026 CMS schedules (project decision 2026-10-13: "price the SLO confirmation work-up from CMS")
    SCEN_SEARCHED.pop((61, "confirmation_cost"), None)
    _scen(61, "confirmation_cost", 571.85, 386.65, 721.49, "derived",
          "GeneReviews: the diagnosis is established by an elevated 7-dehydrocholesterol level and/or biallelic DHCR7 pathogenic variants; "
          "serum cholesterol is normal in about 10% and is not used (PMID 20301322). CY2026 CLFS/PFS prices sum to $571.85. Bundle: 82542 "
          "plasma 7-DHC by chromatography/mass spectrometry $24.09 + 81403 x2 (two variant sites, compound heterozygote) $370.40 + 99204 "
          "$177.36 = $571.85; low 81403 x1 (homozygous) $386.65; high + 92004 comprehensive eye exam $149.64 for the cataract, ptosis and "
          "strabismus evaluation GeneReviews lists after diagnosis = $721.49 (owner decision 2026-10-13: \"price the SLO confirmation "
          "work-up from CMS\"). [web:cms-clfs-2026] [web:cms-pfs-2026-rvu]", price_year=2026)


# ── COST RESEARCH (2026-10-15): US prices first for the assumption-tier costs ──
#: The project's rule of 2026-10-15: everything has a cost. A US price is used wherever one exists (CY2024 Medicare claims averages from
#: the data.cms.gov inpatient, physician and outpatient files, read through the public API); a figure from another health system is
#: converted at a stated exchange rate (econ/currency.py) only where no US figure exists, and is labeled as a transfer. A Medicare
#: figure is ADULT-WEIGHTED, so where a US pediatric cost study exists it bounds the range from above. Where nothing prices the
#: quantity, the assumption stays and says what was searched. Every range bound is one of the research's own sourced options; the
#: replaced assumption is not kept as a bound unless the basis says so. Research record:
#: docs/research/pediatric/param_research/costs_2026-10-15.md and the agent file beside it.
RESEARCHED_2026_10_15: dict[str, dict[str, dict]] = {}

#: CY2024 Medicare national averages read on 2026-10-15 (inpatient: average total payment per discharge by MS-DRG; physician: average
#: allowed amount by HCPCS code and place of service, F facility, O office; outpatient: average allowed amount per comprehensive APC).
CMS24 = {"drg027": 26_108.47, "drg192": 6_574.79, "drg408": 38_900.26, "drg409": 20_590.19, "drg410": 15_568.53, "drg628": 36_601.53,
         "drg629": 21_414.26, "drg630": 14_554.07, "drg405": 63_019.20, "drg406": 31_740.25, "capc5627_77371": 7_603.90,
         "62270F": 61.52, "62270O": 123.71, "00635F": 120.85, "82542O": 23.53, "83497O": 12.62, "83150O": 21.96, "81403O": 184.94,
         "99205O": 213.67, "99214O": 119.71, "87070O": 8.44, "85025O": 7.59, "77080O": 29.74, "76700O": 98.56, "01922F": 142.24,
         "61624F": 1_070.77, "36224F": 377.44, "01926F": 239.25, "61682F": 3_442.82, "00216F": 579.94, "61781F": 226.86,
         "61798F": 1_383.36, "77432F": 423.04, "61800F": 149.63, "48146F": 1_371.42, "00794F": 469.21, "00790F": 238.80,
         "74300F": 11.85, "88348O": 142.86, "30100O": 119.26}


def _searched_2026_10_15(model: str, name: str, note: str):
    """Keep an assumption and record what the 2026-10-15 cost research searched for it."""
    p = MODELS[model][1][name]
    assert p["tier"] == "assumption", (model, name)
    p["basis"] = p["basis"] + "; searched 2026-10-15 (US-first cost research), no credible value: " + note
    RESEARCHED_2026_10_15.setdefault(model, {})[name] = {"was": p["value"], "was_tier": "assumption", "now": p["value"],
                                                         "tier": "assumption", "searched_only": True}


def _research_costs_2026_10_15():
    from econ.parameters.currency import to_usd
    c = CMS24
    PHYS, OUTP, INP, DRG = ("[web:cms-physician-by-service-2024]", "[web:cms-outpatient-by-service-2024]",
                            "[web:cms-inpatient-by-drg-2024]", "[web:cms-msdrg-v41]")

    def r(model, name, value, tier, basis, rng, psa, price_year=CMS_PRICE_YEAR):
        cents = lambda pair: tuple(round(x, 2) for x in pair)
        _research(model, name, round(value, 2), tier, basis, rng=cents(rng), psa=cents(psa), price_year=price_year,
                  record=RESEARCHED_2026_10_15)

    # AADC: the biochemical confirmation, a floor
    workup = (c["62270F"] + c["00635F"] + c["82542O"] + c["83497O"] + c["83150O"] + c["82542O"] + c["82542O"] + 2 * c["81403O"]
              + c["99205O"])
    office_lp = workup - c["62270F"] - c["00635F"] + c["62270O"]
    r("aadc", "c_workup", workup, "derived",
      f"per reported carrier, the biochemical confirmation at CY2024 Medicare national average allowed amounts: lumbar puncture 62270 "
      f"${c['62270F']} + anesthesia 00635 ${c['00635F']} + CSF neurotransmitter panel 82542 + 83497 + 83150 "
      f"${c['82542O'] + c['83497O'] + c['83150O']:.2f} + plasma AADC activity 82542 ${c['82542O']} + 3-OMD dried blood spot priced as "
      f"one 82542 ${c['82542O']} (an analogue: its code is not established, and a sponsor program has offered it at no cost) + "
      f"parental tests 2 x 81403 ${2 * c['81403O']:.2f} + visit 99205 ${c['99205O']} = ${workup:,.2f}; billing codes from the performing "
      f"laboratory's test pages [web:mng-labs-aadc] {PHYS}. A FLOOR: the hospital facility fee for an infant lumbar puncture under "
      f"anesthesia is not in the 2024 claims files, and specialty neurotransmitter laboratories bill commercial payers above these "
      f"chemistry rates (not sourced); three core tests are required for gene-therapy eligibility (PMID 42563827). Range: an office "
      f"lumbar puncture without anesthesia ${office_lp:,.2f} to the $6,000 assumption this replaces; the PSA ceiling of $3,000 allows "
      f"about $2,100 of facility fee and laboratory mark-up (an assumption). Was an assumed $6,000 (2026-10-12: a Medicare floor of "
      f"about $778 was found and not used)",
      (office_lp, 6000.0), (office_lp, 3000.0))

    # CHI: near-total pancreatectomy and post-pancreatectomy diabetes (both inert at base: p_subtotal_avoided = 0)
    fees = c["48146F"] + c["00794F"]
    surg = c["drg629"] + fees
    r("chi", "c_surgery", surg, "derived",
      f"admission for a near-total (Child-type) pancreatectomy at CY2024 Medicare: MS-DRG 629, other endocrine, nutritional and "
      f"metabolic O.R. procedures with CC (E16.1 principal with PCS 0FBG0ZZ, excision of pancreas, groups to 628-630 {DRG}), national "
      f"average total payment ${c['drg629']:,.2f} {INP} + surgeon 48146 ${c['48146F']:,.2f} + anesthesia 00794 ${c['00794F']} {PHYS} = "
      f"${surg:,.2f}. The CC level is a judgment (no source gives these infants' coded comorbidities): DRG 630 gives "
      f"${c['drg630'] + fees:,.2f} and 628 ${c['drg628'] + fees:,.2f}; the pancreas-specific DRGs 405-407, reachable only with an "
      f"MDC 7 principal diagnosis, give ${c['drg406'] + fees:,.2f} (406) to ${c['drg405'] + fees:,.2f} (405), the one-way ceiling. "
      f"ADULT-WEIGHTED: no US pediatric pancreatectomy cost study was found, and a children's-hospital stay is likely costlier. Only "
      f"enters when p_subtotal_avoided > 0. Was an assumed $100,000 (the UK cost model, PMID 30029695, names it the dominant cost)",
      (c["drg630"] + fees, c["drg405"] + fees), (c["drg630"] + fees, c["drg628"] + fees))
    from econ.totals.modeled_total import CPI_MEDICAL_CARE as _cpi
    crossen22 = round(17_060 * _cpi[2022] / _cpi[2012])
    r("chi", "c_dm_year", 12_022.0, "proxy_published",
      f"annual medical cost attributable to diagnosed diabetes in the US, $12,022 per person in 2022 dollars (Parker 2024, PMID "
      f"37909353, abstract), restated to {COST_YEAR} by the engine's index; all ages and types, mostly adult type 2, so a proxy for "
      f"insulin-requiring diabetes after pancreatectomy, whose years here are mostly adult. Floor: adults with type 1 diabetes, "
      f"$11,002 a year diabetes-related (Joish 2020, PMID 32105172, abstract, price year not stated). Ceiling: children with type 1 "
      f"diabetes, $17,060 a year in mid-2012 dollars including all-cause hospital and ED costs (Crossen 2020, PMID 32061049), "
      f"${crossen22:,} in 2022 dollars. Only enters when p_subtotal_avoided > 0. Was an assumed $8,000 (UK GBP 2,183-2,925, "
      f"PMID 30029695)",
      (11_002.0, float(crossen22)), (11_002.0, float(crossen22)), price_year=2022)
    _searched_2026_10_15("chi", "c_early_action",
                         f"no source prices the increment of bringing expert-center care forward, which needs two unsourced counts (transfers "
                         f"that would not otherwise happen, and extra expert-center days net of local days); the pieces are one specialty "
                         f"ground transport 2024 Medicare A0434 $918.36 plus $9.46 a mile, a rotary-wing transport $5,614.02 {PHYS}, and "
                         f"about $5,388 an inpatient day among US infants with CHI (ISPOR 2026 abstract, unindexed)")

    # HHT: sedation for a screening MRI, and treating a screen-detected brain AVM
    r("hht", "cost_sedation", c["01922F"], "derived",
      f"the payer increment for sedating one pediatric brain MRI at CY2024 Medicare: the anesthesia professional fee 01922 "
      f"(facility) national average allowed ${c['01922F']} per claim line {PHYS}, and $0 for the hospital, which is paid the same MRI "
      f"APC with or without sedation because anesthesia, recovery and sedation supplies are packaged into the procedure (42 CFR "
      f"419.2(b) [web:ecfr-42cfr419-2]); consistent with this model's Medicare-priced MRI. ADULT Medicare claims for the same code, "
      f"and a medically directed case bills two lines; the provider-cost increment at three US children's hospitals, $842 sedated "
      f"against $262 unsedated = $580 (Hayatghaibi 2023, PMID 36541593, abstract, owner-attested (paywalled), price year not stated), "
      f"is the ceiling. Was an assumed $900",
      (c["01922F"], 580.0), (c["01922F"], 580.0))
    emb_fees = c["61624F"] + c["36224F"] + c["01926F"]
    emb = c["drg027"] + emb_fees
    micro = c["drg027"] + c["61682F"] + c["00216F"] + c["61781F"]
    srs = c["capc5627_77371"] + c["61798F"] + c["77432F"] + c["61800F"] + c["01922F"]
    r("hht", "cost_bavm_treatment", emb, "derived",
      f"treating one screen-detected, unruptured brain AVM in a child, with endovascular embolization as the base modality (an "
      f"analyst choice: no source gives the modality mix), at CY2024 Medicare: MS-DRG 027, craniotomy and endovascular intracranial "
      f"procedures without CC/MCC (Q28.2 principal with PCS 03LG3DZ groups to 025-027, not to the hemorrhage DRGs 020-022 {DRG}), "
      f"national average total payment ${c['drg027']:,.2f} {INP} + embolization 61624 ${c['61624F']:,.2f} + selective angiography "
      f"36224 ${c['36224F']} + anesthesia 01926 ${c['01926F']} {PHYS} = ${emb:,.2f}; microsurgical resection ${micro:,.2f}; "
      f"outpatient radiosurgery ${srs:,.2f} (C-APC 5627 {OUTP} plus professional fees), the floor; a staged second embolization "
      f"${2 * emb:,.2f}, the PSA ceiling. ADULT-WEIGHTED: the only US pediatric figure, $48,677-$64,811 per intervention admission in "
      f"the Kids' Inpatient Database 2016 and 2019 (Brandel 2024, PMID 38788230, abstract, owner-attested (paywalled), price year not "
      f"stated), includes ruptured AVMs; $64,811 is the one-way ceiling. CORRECTED 2026-10-15: the earlier note's floor, 'CMS OPPS "
      f"CPT 61624 $18,728.69', was the CY2026 outpatient amount for 37242 (pulmonary AVM embolization); 61624 is an inpatient-only "
      f"procedure. Was an assumed $60,000",
      (srs, 64_811.0), (srs, 2 * emb))

    # RPE65: the value already in force stays; the specific subretinal-injection code is the cross-check
    p = MODELS["rpe65"][1]["c_admin"]
    p["basis"] = (p["basis"] + "; cross-checked 2026-10-15: 0810T, the specific 2024 code for subretinal injection with vitrectomy, "
                  "averages $1,481.99 on 20 claims against 67036's $1,158.35, which would make the two eyes $11,215.52, inside the ranges")

    # PCD: the adjunct tests (no US price exists: a transfer), the exacerbation (US-priced, with the pediatric admission as ceiling)
    both = to_usd(107.5, "EUR", 2019, country="CYP", target_year=CMS_PRICE_YEAR)
    nno = to_usd(27.5, "EUR", 2019, country="CYP", target_year=CMS_PRICE_YEAR)
    tem = c["88348O"] + c["30100O"]
    r("pcd", "c_adjunct_tests", both.value, "derived",
      f"the PCD-center adjunct tests after a genotype result, nasal nitric oxide (tidal breathing, PMID 41611251) and high-speed video "
      f"microscopy. No US price or code exists for either (the exhaled-NO code 95012 is a different test), so the EU micro-costing is "
      f"transferred: consumables plus operator time, nNO EUR 15 + 0.5 h x EUR 25 = EUR 27.50 and HSVM EUR 30 + 2 h x EUR 25 = EUR 80, "
      f"together EUR 107.50 (Kouis 2019, PMID 31196140, full text, Cyprus/EU labor rates; no price year is printed, so the "
      f"publication year 2019 is assumed). {both.label} [web:fed-g5a-archive] [web:worldbank-ppp]. A floor twice over: equipment "
      f"capital (a EUR 40,000 analyser over 15 years) is excluded, and the market rate understates US prices. Range: nNO alone "
      f"(${nno.value:,.2f}) to both tests plus US-priced electron microscopy of a nasal biopsy, 88348 ${c['88348O']} + 30100 "
      f"${c['30100O']} {PHYS} = ${both.value + tem:,.2f}. Was an assumed $500",
      (nno.value, both.value + tem), (nno.value, both.value + tem))
    _searched_2026_10_15("pcd", "c_care_other_year",
                         f"no US or foreign annual PCD care cost exists (a PubMed search found 17 records, none a PCD cost study); a review's "
                         f"USD 23,687 a year for children with bronchiectasis (PMID 37423293, abstract) is a total cost including admissions "
                         f"and visits from a study that is probably Australian, not this quantity; the components have 2024 Medicare prices "
                         f"(sputum culture 87070 $8.44, audiometry 92557 $36.09, airway-clearance instruction 94667 $26.47 {PHYS}) but "
                         f"their annual counts are not sourced")
    h = 30 / 264
    out_ep = c["99214O"] + c["87070O"]
    blend = lambda share, adm: share * adm + (1 - share) * out_ep
    exac = blend(h, c["drg192"])
    adm_au = to_usd(30_182.0, "AUD", 2016, country="AUS", target_year=CMS_PRICE_YEAR)
    lo_share = 0.0808                                    # Wilson 95% interval of 30/264: 0.081-0.158
    r("pcd", "c_exac", exac, "derived",
      f"one PCD exacerbation, blended: 30 of 264 (11.4%) exacerbation episodes were hospitalized among children with bronchiectasis "
      f"(Lovie-Toon 2019, PMID 31409413, abstract; Australia and New Zealand, not PCD), priced at MS-DRG 192 (J47.1 bronchiectasis "
      f"with exacerbation, without CC {DRG}), national average total payment ${c['drg192']:,.2f} {INP}, and the other 88.6% as an "
      f"office episode, 99214 ${c['99214O']} + sputum culture 87070 ${c['87070O']} = ${out_ep:.2f} {PHYS}, = ${exac:,.2f} (CY2024 "
      f"Medicare; the visit level is a judgment). ADULT-WEIGHTED: a Medicare COPD stay is short, while pediatric bronchiectasis "
      f"admissions averaged 12.3 days at AUD 30,182 (2016 AUD, Queensland Children's Hospital, Goyal 2020, PMID 32358912, abstract): "
      f"{adm_au.label} [web:fed-g5a-archive] [web:worldbank-ppp]. At that admission cost the blend is ${blend(h, adm_au.value):,.2f}, "
      f"the ceiling; the floor takes the share's 95% Wilson interval floor, 8.1%, ${blend(lo_share, c['drg192']):,.2f}. The same "
      f"share now blends the QALY loss per exacerbation (q_exac). Was an assumed $2,000",
      (blend(lo_share, c["drg192"]), blend(h, adm_au.value)), (blend(lo_share, c["drg192"]), blend(h, adm_au.value)))
    q = MODELS["pcd"][1]["q_exac"]
    _research("pcd", "q_exac", round(h * 0.011 + (1 - h) * 0.0015, 5), "assumption",
              "QALY loss per exacerbation: CF EQ-5D 0.760 within a week of a hospitalized exacerbation against 0.904 beforehand and "
              "0.84-0.86 afterwards (PMID 27097977) gives about 0.011 QALY for a hospitalized event; outpatient events about 0.0015; "
              "blended with the hospitalized share that prices c_exac, 30 of 264 = 11.4% (PMID 31409413), = 0.0026. Re-blended "
              f"2026-10-15: it was blended with an assumed 15% ({q['value']}), so one exacerbation carried two admission shares; not "
              "measured in PCD", record=RESEARCHED_2026_10_15)

    # Gaucher: surveillance of a screen-detected child before treatment
    surv = c["99214O"] + c["85025O"] + c["77080O"]
    r("gaucher", "c_surv_child", surv, "derived",
      f"surveillance per child-year of a screen-detected child before treatment, priced on the guideline schedule for PRE-SYMPTOMATIC "
      f"children, 'annual examinations (including bone density)' (Kaplan 2013, PMID 22772880, abstract, owner-attested (paywalled) "
      f"full text): one visit 99214 ${c['99214O']} + blood count 85025 ${c['85025O']} + DXA 77080 ${c['77080O']} = ${surv:.2f} at "
      f"CY2024 Medicare national average allowed amounts {PHYS}. The earlier note priced the schedule for children with disease "
      f"(every 6 months, with skeletal imaging), which this cost is not paid for; that schedule costs $761.35-$1,133.20 a year before "
      f"sedation, the one-way ceiling. PSA ceiling: an abdominal ultrasound added, 76700 ${c['76700O']} = "
      f"${surv + c['76700O']:.2f}; a glucosylsphingosine biomarker would add about $23.53 (its billing code is unverified). "
      f"Adult-weighted Medicare prices for the same codes. Was an assumed $1,500",
      (surv, 1_133.20), (surv, surv + c["76700O"]))

    # Alagille: the Kasai admission avoided when the genotype shows Alagille syndrome
    k_fees = c["00790F"] + c["74300F"]
    kasai = c["drg409"] + k_fees
    nis_w = round(0.377 * 34_074 + 0.623 * 57_914)
    r("alagille", "c_kasai", kasai, "derived",
      f"the admission in which an infant has a Kasai portoenterostomy, at CY2024 Medicare: MS-DRG 409, biliary tract procedures "
      f"except only cholecystectomy, with CC (Q44.2 principal with PCS 0F170ZB groups to 408-410 {DRG}), national average total "
      f"payment ${c['drg409']:,.2f} {INP} + anesthesia 00790 ${c['00790F']} + intra-operative cholangiography 74300 ${c['74300F']} "
      f"{PHYS} = ${kasai:,.2f}. The surgeon's fee (47701) has no Medicare claims and is not priced, and the CC level is a judgment "
      f"(410 gives ${c['drg410'] + k_fees:,.2f}, the floor; 408 ${c['drg408'] + k_fees:,.2f}). ADULT-WEIGHTED: US pediatric hospital "
      f"costs per Kasai admission are $34,074 when operated by 60 days of age and $57,914 after (National Inpatient Sample 2000-2011, "
      f"Townsend 2018, PMID 29773306, abstract, owner-attested (paywalled), price year not stated); weighted by that study's 37.7% "
      f"operated by 60 days, ${nis_w:,}, the PSA ceiling; $57,914 is the one-way ceiling. The old ceiling, USD 283,035, was the 3-year "
      f"cumulative cost of biliary atresia (PMID 40023994), not an operation price, and is dropped. Was an assumed $60,000",
      (c["drg410"] + k_fees, 57_914.0), (c["drg410"] + k_fees, float(nis_w)))


#: More CY2024 Medicare national average allowed amounts, office ('O') rows unless noted (a laboratory or an EEG is paid globally there),
#: read through the data.cms.gov physician API on 2026-10-15.
CMS24_B = {"95819O": 440.05, "99204O": 160.28, "99214O": 119.71, "99205O": 213.67, "81403O": 184.94, "81251O": 46.30, "82657O": 21.69,
           "82542O": 23.53, "80076O": 7.99, "82977O": 7.02, "82239O": 16.70, "85610O": 4.19, "82306O": 28.96, "84446O": 13.84,
           "84590O": 11.33, "84597O": 13.43, "80048O": 8.27, "82140O": 14.27, "82139O": 16.52}


def _research_costs_2026_10_15_b():
    """Second batch of the 2026-10-15 cost research: assumed visit, laboratory and counseling bundles priced from the unit prices above.
    The unit prices are sourced and the COUNTS are the modeler's, so each basis says so (a labeled default). Genetic counseling is
    priced as a new-patient office visit (99204): CPT 96041 has no Medicare payment."""
    c = CMS24_B
    PHYS = "[web:cms-physician-by-service-2024]"

    def r(model, name, value, basis, rng=None, psa=None):
        cents = lambda pair: None if pair is None else tuple(round(x, 2) for x in pair)
        _research(model, name, round(value, 2), "derived", basis, rng=cents(rng), psa=cents(psa), price_year=CMS_PRICE_YEAR,
                  record=RESEARCHED_2026_10_15)

    visit = c["99204O"]
    counsel = (f"genetic counseling after a positive result, priced as a new-patient office visit, CPT 99204 ${visit} at the CY2024 Medicare "
               f"national average allowed amount {PHYS}; the genetic counseling code 96041 has no Medicare payment. A labeled default: "
               f"one visit is the modeler's count. Was an assumed ")
    for model, name, was in (("otc", "counselling_cost", 300), ("hfi", "c_counsel", 300), ("alagille", "c_counselling", 300), ("chi", "c_counsel", 400)):
        r(model, name, visit, counsel + f"${was}")

    lab = c["82140O"] + c["82139O"]
    review = c["99214O"] + lab
    for model, name, extra in (("otc", "monitor_cost_year", " Was an assumed $400 (no unit cost found)."),
                               ("hfi", "c_follow_year", " Was an assumed $400, 'the same value as the OTC model', so it is priced on the same bundle.")):
        r(model, name, review,
          f"one metabolic-clinic review a year with an ammonia and a quantitative amino-acid panel, at CY2024 Medicare national average "
          f"allowed amounts: established-patient visit 99214 ${c['99214O']} + ammonia 82140 ${c['82140O']} + amino acids 82139 ${c['82139O']} "
          f"= ${review:.2f} {PHYS}. A labeled default: the content of the review is the modeler's.{extra}")

    mon = c["95819O"] + c["99204O"]
    r("dravet", "monitoring_cost", mon + 2 * c["99214O"],
      f"baseline EEG and neurology visits after a birth result, at CY2024 Medicare national average allowed amounts: EEG awake and asleep "
      f"95819 ${c['95819O']} (global) + new-patient visit 99204 ${c['99204O']} + 2 x established-patient visit 99214 ${c['99214O']} = "
      f"${mon + 2 * c['99214O']:,.2f} {PHYS}. A labeled default: the visit count is the modeler's (one follow-up visit gives "
      f"${mon + c['99214O']:,.2f}, four ${mon + 4 * c['99214O']:,.2f}, the one-way bounds). Was an assumed $2,000",
      rng=(mon + c["99214O"], mon + 4 * c["99214O"]))

    seq = c["81403O"]
    r("hht", "cost_confirmation_counselling", c["99205O"] + seq,
      f"the confirmation visit and targeted sequencing at CY2024 Medicare national average allowed amounts: new-patient visit 99205 "
      f"${c['99205O']} (also the counseling) + known-variant analysis 81403 ${seq} {PHYS} = ${c['99205O'] + seq:,.2f}. The sequencing "
      f"code is the modeler's choice of a level-4 analysis; the ceiling swaps in single-gene sequencing, 81407 $846.27 (CY2026 CLFS, as "
      f"recorded in the repo's CHI dossier, not re-read). Was ${640} (an assumed $400 for sequencing)",
      rng=(c["99205O"], c["99205O"] + 846.27), psa=(c["99205O"] + seq, c["99205O"] + 846.27))

    g = c["81251O"] + c["82657O"] + c["82542O"] + 2 * c["81403O"] + c["99205O"]
    r("gaucher", "c_confirm", g,
      f"confirmation of a reported result at CY2024 Medicare national average allowed amounts: GBA common-variant analysis 81251 "
      f"${c['81251O']} (claims exist, so it is paid) + glucocerebrosidase enzyme activity 82657 ${c['82657O']} + glucosylsphingosine as "
      f"82542 ${c['82542O']} (its billing code is unverified) + two parental known-variant tests 2 x 81403 ${2 * c['81403O']:.2f} + "
      f"new-patient visit 99205 ${c['99205O']} = ${g:,.2f} {PHYS}. Long-range checks of the pseudogene region are not priced. A labeled "
      f"default: the composition is the modeler's. Was an assumed $600")

    vit = c["80076O"] + c["82977O"] + c["82306O"] + c["84446O"] + c["85610O"]
    r("alagille", "c_surv_labs", vit,
      f"the annual liver panel and fat-soluble vitamin levels, at CY2024 Medicare national average allowed amounts: hepatic panel 80076 "
      f"${c['80076O']} + GGT 82977 ${c['82977O']} + vitamin D 82306 ${c['82306O']} + vitamin E 84446 ${c['84446O']} + prothrombin time "
      f"85610 ${c['85610O']} = ${vit:.2f} {PHYS}. A labeled default: the panel's content is the modeler's. Was an assumed $100")
    base = vit + c["82239O"] + c["84590O"] + c["84597O"] + c["80048O"]
    r("alagille", "c_baseline_labs", base,
      f"baseline laboratory work-up, at CY2024 Medicare national average allowed amounts: the annual panel ${vit:.2f} (above) + total bile "
      f"acids 82239 ${c['82239O']} + vitamin A 84590 ${c['84590O']} + vitamin K 84597 ${c['84597O']} + basic metabolic panel 80048 "
      f"${c['80048O']} = ${base:.2f} {PHYS}. A labeled default: the panel's content is the modeler's. Was an assumed $200")
    for key in ("c_mra", "c_workup"):
        _searched_2026_10_15("alagille", key,
                             "the physician-file prices exist (brain MRI with contrast 70553 $229.98 and MR angiography of the head 70544 "
                             "$158.84 as global office amounts; a liver scan 78226 $225.77 and a percutaneous liver biopsy 47000 $220.48) but the "
                             "hospital outpatient facility fee, which is what a sedated infant study or a short admission would carry, is not in "
                             "the 2024 claims files")


def _research_costs_2026_10_15_c():
    """Third batch of the 2026-10-15 cost research (round 2; evidence: docs/research/pediatric/param_research/costs_2026-10-15_round2_evidence.json).
    US prices where they exist (Medicaid drug utilization, NADAC-free specialty drugs at the Medicaid gross price, Medicare DRGs and codes,
    published US cost studies); a published figure in an older year is stored in its own year and restated once by `restate`. A model that is
    not restated (legacy) takes the restated 2024 value instead. Three items stay assumptions, with what was found."""
    PHYS, INP = "[web:cms-physician-by-service-2024]", "[web:cms-inpatient-by-drg-2024]"

    def r(model, name, value, tier, basis, rng, psa, price_year=CMS_PRICE_YEAR):
        cents = lambda pair: None if pair is None else tuple(round(x, 2) for x in pair)
        _research(model, name, round(value, 2), tier, basis, rng=cents(rng), psa=cents(psa), price_year=price_year,
                  record=RESEARCHED_2026_10_15)

    r("dravet", "drug_cost_year", 25_949.20, "derived",
      "the annual cost of stiripentol, the only Dravet-specific drug labeled across the whole window this model moves earlier (about 6 "
      "months to 1.7 years; with clobazam, which both arms take): 50 mg/kg/day x 11.45 kg (the 18.5-month CDC median weight, repo-recorded) "
      "= 572.5 mg/day x 365 x $0.12418/mg = $25,949.20, the Medicaid State Drug Utilization gross reimbursement per mg BEFORE manufacturer "
      "rebates (it overstates the net payer cost; NADAC lists none of the three specialty drugs) [web:medicaid-sdud-2024]. OWNER DECISION: the "
      "basis never said which drug 'syndrome-specific' means. Cannabidiol is labeled from age 1, $6,581-$13,163 a year, and fenfluramine "
      "from age 2, $20,220-$70,771. Was an assumed $8,000 (a European annual drug cost spans 2,000-16,476, PMID 41388477)",
      (6_581.46, 70_770.83), (6_581.46, 40_440.48))

    f09 = cost_factor(2009)
    SCENARIOS.setdefault("dravet", {})["net of a 30% manufacturer rebate on the Medicaid gross price"] = {"drug_cost_year": round(25_949.20 * 0.70, 2)}
    # (review F5: the full-cost sign turns on the price basis; the break-even drug cost is $18,339, a 29% discount, since the seizure
    # cost is restated from its 2017 dollars (decision D-012), and Medicaid brand rebates are of that order, so the gross price does not
    # determine the sign: the 30% rebate scenario is positive)
    r("tsc", "dre_cost_pv", 79_879.52 * f09, "proxy_published",
      f"the excess cost of drug-resistant epilepsy in a child with TSC, present value at birth at 3%: $5,744 a year, the adjusted epilepsy-related "
      f"excess of uncontrolled over stable epilepsy in US children under 12 (Cramer 2014, PMID 24561658; claims payments, 2009 dollars assumed from the claims years, "
      f"not printed), from age 1 to 20 = $79,879.52 in 2009 dollars, restated to {COST_YEAR} with the engine's CPI-U medical index (x{f09:.4f}) because "
      f"this model is not restated. 'Uncontrolled' means an added anti-seizure drug within a year, softer than ILAE drug resistance, and the "
      f"population is epilepsy of any cause, not TSC (no TSC-specific contrast was found; Betts 2020, PMID 33181900, compares TSC with non-TSC). The age-20 horizon "
      f"matches the model's QALY term. Range: the overall adjusted cost to age 20, $54,347, to the lifelong child-then-adult figure, "
      f"$186,712 (both 2009 dollars, restated). Was an assumed $180,000",
      (54_347.0 * f09, 186_712.14 * f09), (54_347.0 * f09, 186_712.14 * f09), price_year=COST_YEAR)
    r("tsc", "vigabatrin_cost", 21_104.30, "derived",
      f"preventive vigabatrin and vision monitoring per treated infant, the INCREMENT over conventional treatment, at the Medicaid gross price "
      f"$61.86 per 500 mg [web:medicaid-sdud-2024] and CY2024 Medicare eye examinations {PHYS}: 135 mg/kg/day x 9.6 kg (assumed weight) = 2.592 packets a "
      f"day; EPISTOP timing (Kotulska 2021, PMID 33180985) gives 130.84 extra drug days (preventive from day 96, conventional in 84% from day 131) = $20,979.12; vision checks 8 "
      f"assessments less 84% x 8 conventional = 1.28 x $97.80 = $125.18; total $21,104.30. Per-NDC prices vary ninefold: the cheapest generic gives "
      f"$7,250.46 (the floor) and Sabril $65,310.76 (the ceiling); the gross preventive course is $102,439. Children who keep seizing stay on the "
      f"drug beyond age 2, which lowers the true increment (not quantified). Was an assumed $5,000",
      (7_250.46, 65_310.76), (7_250.46, 65_310.76))

    f13 = cost_factor(2013)
    r("aadc", "c_odyssey", 4_200.0, "proxy_published",
      f"the diagnostic odyssey avoided for a child diagnosed under usual care: the mean diagnostic-testing cost in a US pediatric neurogenetic "
      f"odyssey, $4,200 in 2013 dollars (Richards 2015, PMID 26320197, leukodystrophy children, an analogue for AADC, which is misdiagnosed as cerebral palsy or "
      f"epilepsy; activity-based cost; restated once to {COST_YEAR} by the engine, x{f13:.4f}). Cross-check, a CY2024 Medicare bundle (MRI with "
      f"anesthesia, EEG, epilepsy panel 81419, metabolic screens, 2 new and 4 follow-up visits) = $4,112.22; the high option is $19,100 (Soden "
      f"2014, PMID 25473036, price year unstated). No AADC-specific odyssey cost was found. Was an assumed $15,000",
      (round(4_112.22 / _to_cms_year(2013), 2), 19_100.0), (round(4_112.22 / _to_cms_year(2013), 2), 19_100.0), price_year=2013)
    # (the floor is a CY2024 figure and the parameter is held in 2013 dollars, which `restate` multiplies by x1.3263, so the floor is
    # stored in 2013 dollars; review F6: it entered the tornado and the PSA as $5,454, not $4,112.22)

    r("rpe65", "c_ae", 1_753.47, "derived",
      f"the expected cost of treatment complications per child (both eyes), the label's eye adverse reactions priced at CY2024 Medicare rates "
      f"{PHYS}: per eye (15 x $3,126.09 + 8 x $181.71 + 4 x $334.92 + 3 x $5,429.14 + $5,284.13 + 7 x $90.86) / 81 reactions x 81/41 eyes per child "
      f"= $1,753.47. A labeled default: every label cataract is assumed operated, an unsourced upper bound (half operated gives $1,181.62, none "
      f"$609.78). ADULT-WEIGHTED, and the label trials ran from age 4 to 44, so a children's hospital would cost more; the one-way ceiling is twice "
      f"the base, the modeler's bound. Was an assumed $10,000",
      (609.78, 3_506.94), (609.78, 1_753.47))

    r("otc", "cost_crisis_late", 14_516.22, "derived",
      f"a first late-onset hyperammonemic crisis admission: MS-DRG 642, inborn and other disorders of metabolism, which E72.4 groups to (no severity "
      f"split), national average total payment CY2024 Medicare $14,516.22 {INP}. A category average that understates an ICU crisis with IV "
      f"scavenger therapy or dialysis; the US pediatric metabolic mean was $9,000 in 2016 (KID, mostly diabetic ketoacidosis), the floor, and the "
      f"earlier assumed $40,000 is kept as an unsourced ICU ceiling. Was an assumed $40,000",
      (9_000.0, 40_000.0), (9_000.0, 14_516.22))
    r("hfi", "c_crisis", 12_634.42, "derived",
      f"a severe fructose-crisis admission: hereditary fructose intolerance (E74.12) groups to MS-DRG 391/392; a severe crisis takes the MCC level "
      f"(a judgment): DRG 391, CY2024 Medicare average total payment $12,634.42 {INP}; DRG 392 without MCC $7,830.14 is the floor and acute liver "
      f"failure coded principal, DRG 441 $18,914.53, the ceiling. ADULT-WEIGHTED, and no US pediatric HFI study exists. CORRECTED 2026-10-15: the "
      f"earlier anchor, HCUP Statistical Brief 163's $55,000 for 31 days in 2011, is the newborn respiratory-distress row, not a metabolic crisis. Was "
      f"an assumed $55,000",
      (7_830.14, 18_914.53), (7_830.14, 18_914.53))
    r("hfi", "c_odyssey", 758.67, "derived",
      f"the diagnostic work-up avoided by an early genotype-led diagnosis, a labeled default at CY2024 Medicare allowed amounts {PHYS}: one new "
      f"gastroenterology or metabolic visit 99205 + three follow-ups 99214 + abdominal ultrasound 76700 + two hepatic panels, a metabolic panel, "
      f"glucose, lactate, urate, phosphate, prothrombin time and amino and organic acids = $758.67. Every count is the modeler's, and no HFI odyssey "
      f"cost exists; ALDOB sequencing is billed as unlisted 81479, which has no national rate, so it is not priced. The neurological-odyssey analogue "
      f"(Richards 2015, 2013 dollars) is $4,200, the ceiling. Was an assumed $5,000",
      (758.67, 4_200.0), (758.67, 4_200.0))

    r("pde", "c_formula_year", 6_615.24, "derived",
      f"the lysine-free protein substitute per year at the Medicare tube-feeding formula fee for metabolic formula, B4162 $4.28 per 100 kcal {PHYS}: "
      f"0.85 g protein equivalent/kg/day (Dixon 2024, PMID 38736635) x 14 kg (the mean weight over the 8 years, assumed) = 11.9 g/day = 423.3 kcal of GA1 formula (466 kcal per "
      f"13.1 g) = 4.233 units x $4.28 x 365 = $6,615.24. The dose and weight are assumptions (the published dose table, Dixon 2024, should be "
      f"checked against its text). Medicare covers only tube feeding, so this prices the product. Range: 0.8 g/kg at 10 kg, $4,447.22, to 1.0 g/kg at "
      f"18 kg, $10,006.24. Was an assumed $6,000",
      (4_447.22, 10_006.24), (4_447.22, 10_006.24))
    r("pde", "c_arg_year", 55.13, "derived",
      "arginine 200 mg/kg/day (a stated infant dose, PMID 38736635, applied to all years) x 14 kg (assumed mean weight) = 2.8 g/day x 365 = 1,022 g at $24.49 per "
      "454 g, a 2026 web retail listing [web:vitacost-arginine-2026] (no payer price exists; not restated) = $55.13; 10 kg gives $39.38 and 25 kg $98.45. Was an assumed $600",
      (39.38, 98.45), (39.38, 98.45), price_year=2026)
    r("pde", "c_pyr_year", 49.93, "derived",
      "pyridoxine at a representative 300 mg a day (the adult range is 200-500, PMID 40832147) = three 100 mg tablets x $0.0456 x 365 = $49.93, a 2026 web retail "
      "listing [web:wellbefore-b6-2026] (no payer price exists; not restated; dosing PMID 40832147); 100 mg a day gives $16.64 and 500 mg $107.49. Was an assumed $120",
      (16.64, 107.49), (16.64, 107.49), price_year=2026)

    r("xlh", "therapy_cost_year", 905.65, "derived",
      "conventional therapy, drugs only, for a child of 11.45 kg (the 18.5-month CDC median weight, repo-recorded) at 2024 drug acquisition prices "
      "[web:medicaid-nadac-2026]: phosphorus 41 mg/kg/day = 1.878 tablets x $0.16513 x 365 = $113.18 + calcitriol 26 ng/kg/day as the 1 mcg/mL "
      "solution (an infant cannot take capsules) 0.2977 mL x $7.2931 x 365 = $792.47 = $905.65; the capsule route is $167.75 (the floor) and adding "
      "quarterly monitoring, a renal ultrasound and visits gives $1,710.25 (the ceiling; counts unsourced). Burosumab is $116,027.06 a year at the "
      "CY2024 Medicare allowed amount for J0584 and is not in this model. Was an assumed $2,000",
      (167.75, 1_710.25), (167.75, 1_710.25))
    r("gorlin", "dental_cost_per_year", 50.50, "proxy_published",
      "the added dental cost of the annual orthopantogram, because routine periodic examinations (D0120) happen in both arms: CDT D0330, panoramic "
      "radiograph, $50.50 (South Carolina Medicaid fee schedule effective 2023-01-01 [web:scdhhs-dental-2023], the one US fee read directly; Medicaid fees are below "
      "commercial ones; the ADA fee survey is paywalled). Adding an extra review (D0120) gives $74.50, the ceiling; Medicare's D0330 average is "
      "$62.48 on 21 claims. Was an assumed $150",
      (50.50, 74.50), (50.50, 74.50), price_year=2023)
    r("neonatal_diabetes", "monitoring_cost", 853.08, "derived",
      f"early glucose monitoring of a presymptomatic infant for six months, a labeled default at CY2024 Medicare DMEPOS and allowed amounts "
      f"{PHYS}: a home meter and two checks a day for 180 days $102.39 + six monthly visits 99214 $718.23 + six laboratory glucoses and one HbA1c "
      f"$32.45 = $853.08. Every count is the modeler's (no guideline names a schedule). One check a day and three visits give $439.64, the "
      f"floor; continuous glucose monitoring for six months with the visits $2,612.89 (off-label in infants for most devices), the ceiling. Was an "
      f"assumed $500",
      (439.64, 2_612.89), (439.64, 2_612.89))
    r("gaucher", "c_admin_inf", 262.56, "proxy_published",
      "administration of one enzyme-replacement infusion, weighted by site of care (36% home $180, 32% infusion center $249, 32% hospital outpatient "
      "$369; Nalysnyk 2018, PMID 30247105, commercial claims in adults with Gaucher type 1, 2017 dollars, restated once by the engine) = $262.56. A children's start is "
      "in hospital or an infusion center more often. The Medicare office floor, 96365 + 96366, is $79.91 (2024), the one-way floor; the hospital "
      "facility fee for the administration code is not in the 2024 claims files. Was an assumed $250",
      (round(79.91 / _to_cms_year(2017), 2), 369.0), (180.0, 369.0), price_year=2017)   # the 2024 floor stored in 2017 dollars (review F6)

    # not priced: what was found, so the assumption's search is on record
    _searched_2026_10_15("otc", "cost_crisis_neonatal",
                         "no US cost of a neonatal hyperammonemic crisis admission exists; the closest is a US newborn hemodialysis admission at $218,514 "
                         "(Elgendy, which may be charges, price year assumed 2017); a component default, an intensive-care day x 25 days plus 3 dialysis "
                         "sessions, comes to $44,179, but its day cost is the newborn respiratory-distress row (2011) and the 25 days are unsourced")
    _searched_2026_10_15("pcd", "c_undx_year",
                         "no US or foreign cost of an undiagnosed child with PCD exists; a component default (4 acute visits, 3 antibiotic courses, a "
                         "chest X-ray, 0.25 tympanostomy episodes a year, $807.85) has unsourced counts, and the model uses c_year_dx minus c_undx_year, "
                         "so pricing this term while c_care_other_year stays an assumption could flip the sign of the net earlier-care cost")
    _searched_2026_10_15("hht", "cost_early_mgmt_shift",
                         "iron infusions are measured at 0.523 a year (Al-Samkari 2025; $880.51 each, J1439 + 96365) but the ENT hemostatic procedure "
                         "rate (0.1 a year) and the share of care received anyway while undiagnosed are unsourced; the bundle is $8,179.09 unnetted and "
                         "$4,089.55 netted by half, iron alone $4,586.13; reviews and labs are already charged through the annual-visit cost")


#: Further CY2024 Medicare national average allowed amounts (office rows), read 2026-10-15.
CMS24_D = {"97802O": 30.62, "97803O": 26.82, "81406O": 275.56, "81407O": 821.26, "72148O": 144.78, "70553O": 229.98,
           "77080O": 29.74, "85025O": 7.59, "82542O": 23.53, "99214O": 119.71, "81403O": 184.94}


def _research_costs_2026_10_15_d():
    """Fourth batch (same day): the last assumed visit, laboratory and imaging bundles that Medicare unit prices cover. Counts are the
    modeler's, so each basis says labeled default. Alagille's JAG1 confirmation stays an assumption: single-gene sequencing has a rate
    (81406 $275.56) but the deletion/duplication analysis is billed as an unlisted code with no national rate."""
    c = CMS24_D
    PHYS = "[web:cms-physician-by-service-2024]"

    def r(model, name, value, basis, rng=None, psa=None):
        cents = lambda pair: None if pair is None else tuple(round(x, 2) for x in pair)
        _research(model, name, round(value, 2), "derived", basis, rng=cents(rng), psa=cents(psa), price_year=CMS_PRICE_YEAR,
                  record=RESEARCHED_2026_10_15)

    img = lambda years: (c["77080O"] + c["72148O"]) / years
    base = c["99214O"] + c["85025O"] + c["82542O"]
    r("gaucher", "c_surv_adult", base + img(3),
      f"surveillance per adult-year for a never-treated person, a labeled default at CY2024 Medicare national average allowed amounts {PHYS}: an "
      f"annual review 99214 ${c['99214O']} + blood count 85025 ${c['85025O']} + glucosylsphingosine as 82542 ${c['82542O']} (its billing code is "
      f"unverified) + skeletal imaging every third year (DXA 77080 ${c['77080O']} + lumbar MRI 72148 ${c['72148O']}, divided by 3; the schedule is "
      f"every 2-4 years, PMID 41146229) = ${base + img(3):.2f}. Every 2 years gives ${base + img(2):.2f} and every 4 ${base + img(4):.2f}. Was an "
      f"assumed $600",
      (base + img(4), base + img(2)), (base + img(4), base + img(2)))
    diet = c["97802O"] * 2 + 5 * 2 * c["97803O"]
    r("pde", "c_dietitian_year", diet,
      f"metabolic dietitian monitoring per year, a labeled default at CY2024 Medicare national average allowed amounts {PHYS}: six visits of two "
      f"15-minute units, the first 97802 ${c['97802O']} a unit and five reassessments 97803 ${c['97803O']} a unit = ${diet:.2f} (PMID 38736635 "
      f"describes dietitian monitoring; the visit count and length are the modeler's). One unit a visit gives ${c['97802O'] + 5 * c['97803O']:.2f} "
      f"and three ${3 * (c['97802O'] + 5 * c['97803O']):.2f}. Was an assumed $600 (about six visits at about $100)",
      (c["97802O"] + 5 * c["97803O"], 3 * (c["97802O"] + 5 * c["97803O"])), (c["97802O"] + 5 * c["97803O"], 3 * (c["97802O"] + 5 * c["97803O"])))
    r("alagille", "c_parents", 2 * c["81403O"],
      f"two parental known-variant tests, 2 x CPT 81403 ${c['81403O']} = ${2 * c['81403O']:.2f} at the CY2024 Medicare national average allowed "
      f"amount {PHYS} (it was the CY2026 CLFS $185.20 each, $370.40, recorded and not re-read); one parent gives ${c['81403O']}, the floor. Was an "
      f"assumed $370.40",
      (c["81403O"], 2 * c["81403O"]), None)
    _searched_2026_10_15("alagille", "c_confirm_child",
                         f"JAG1 single-gene sequencing has a rate, 81406 ${c['81406O']} (and 81407 ${c['81407O']}) at CY2024 Medicare {PHYS}, but the "
                         f"deletion/duplication analysis and NOTCH2 are billed as an unlisted code with no national rate, so the bundle is not priced")
    r("nf2", "cost_incidental", c["70553O"] + c["99214O"],
      f"work-up of an incidental MRI finding, a labeled default at CY2024 Medicare national average allowed amounts {PHYS}: a repeat brain MRI "
      f"with and without contrast 70553 ${c['70553O']} (global) + a specialist visit 99214 ${c['99214O']} = ${c['70553O'] + c['99214O']:.2f}. The "
      f"composition is the modeler's. Was an assumed $500",
      None, None)


_RESEARCH_APPLIED = False


#: 2026-10-16 parameter research for the five weakest models (CHI, NF1, Gaucher, HFI, HHT), ranked by the influence each parameter has
#: on full-cost NMB (econ/research_grade.py). Every value carries a source the researcher fetched in the session; a parameter nobody
#: measured keeps its value and records what was searched. Findings: docs/research/pediatric/param_research/weakest_2026-10-16.json.
RESEARCHED_2026_10_16: dict[str, dict[str, dict]] = {}
_PHYS24 = "[web:cms-physician-by-service-2024]"


def _searched_2026_10_16(model: str, name: str, note: str, rng: tuple | None = None):
    """Keep the value and tier; record what was searched; optionally re-anchor the one-way range on the evidence found."""
    p = MODELS[model][1][name]
    p["basis"] = p["basis"] + "; searched 2026-10-16, no value measuring this quantity: " + note
    RESEARCHED_2026_10_16.setdefault(model, {})[name] = {"was": p["value"], "was_tier": p["tier"], "now": p["value"], "tier": p["tier"],
                                                         "searched_only": True}
    if rng is not None:
        lo, hi = min(rng[0], p["value"]), max(rng[1], p["value"])
        RANGES[model] = [r for r in RANGES.get(model, []) if r[0] != name] + [(name, lo, hi)]
        ps = next(((a, b) for k, a, b in PSA_RANGES.get(model, []) if k == name), None)
        if ps and (ps[0] < lo or ps[1] > hi):
            PSA_RANGES[model] = [r for r in PSA_RANGES[model] if r[0] != name] + [(name, max(ps[0], lo), min(ps[1], hi))]


def _research_2026_10_16():
    rec = RESEARCHED_2026_10_16
    r = lambda m, k, v, tier, basis, **kw: _research(m, k, v, tier, basis, record=rec, **kw)

    # ── CHI ──
    # CORRECTED 2026-10-18: the live result day is the registry-wide RESULT_DAY_US (34 days; `_revise_round2` replaces CHI's own 13), so the
    # Kapoor band is "after day 30" (5/63), not "after day 14" (6/63, 0.095), which was matched to a 13-day result the model does not use
    r("chi", "p_onset_after_return", round(5 / 63, 4), "derived",
      "share of biallelic K-ATP infants presenting after the result day (the registry's 34 days): Kapoor 2013 (PMID 23345197) supplementary "
      "tables list age at presentation for all 63 recessive ABCC8/KCNJ11 patients; 5 of 63 presented after day 30 (6 after day 14, 8 after day "
      "7, used in the 13-day rapid scenario). Referral-center cohort; clinical presentation lags first hypoglycemia. Range: a result after day "
      "120 (2/63) to one by day 2 (11/63)", rng=(0.032, 0.175))
    # the rapid scenario moves both inputs that depend on the result day
    SCENARIOS.setdefault("chi", {}).setdefault("rapid result (13 days)", {})["p_onset_after_return"] = round(6 / 63, 4)
    # rd_ndi KEEPS 0.25: the third cohort found (Roeper 2020, PMID 33424766, 12/19 vs 17/60 = 0.349) defines delay as more than 15 HOURS from
    # symptoms to first treatment, while this model's gradient runs on DAYS to expert-center care (Helleskov's > 5 days), so it is a
    # construct mismatch and widens the range only
    _searched_2026_10_16("chi", "rd_ndi", "a third cohort, Roeper 2020 (PMID 33424766), gives 0.349 for a delay of more than 15 hours from "
                         "symptoms to first treatment, a different construct from days to expert care; it widens the range only",
                         rng=(0.0, 0.35))
    r("chi", "horizon", 79.0, "published",
      "US life expectancy at birth 79.0 years in 2024 (NCHS Data Brief 548) [web:nchs-db548]; general population, not CHI survival", rng=(70.0, 80.0))
    _searched_2026_10_16("chi", "sev_share", "a third anchor, 9 of 28 delayed children with cognitive deficit (Ludwig 2018, PMID 29151084), "
                         "widens the range to 0.32-0.69; 0.5 stays the midpoint", rng=(0.32, 0.69))
    _searched_2026_10_16("chi", "anxiety_qaly_loss", "Prosser 2008 (PMID 18762606, owner-attested, abstract only): parents who lived a false-"
                         "positive newborn screen gave a median time trade-off of 0, parents valuing it hypothetically 1 week (0.019)", rng=(0.0, 0.0192))
    _searched_2026_10_16("chi", "p_subtotal_avoided", "no study measures pancreatectomies avoided by a birth genotype; the guideline (PMID "
                         "37454648) makes surgery conditional on failed medical therapy, and usual care already uses rapid K-ATP testing for the "
                         "surgical decision (PMID 21378087), so 0 is the evidence-consistent base and the 0.1 upper bound is unsupported")
    for k in ("w_causal", "delay_saturation_days", "median_days_expert_care", "p_act", "penetrance", "p_confirm", "c_early_action"):
        _searched_2026_10_16("chi", k, "PubMed and guideline search found no direct measurement (CHI parameter research, see the findings file)")

    # ── NF1 ──
    r("nf1", "confirm_cost", 345.22, "derived",
      f"targeted known-variant NF1 confirmation CPT 81403 $184.94 + new-patient visit 99204 $160.28, CY2024 Medicare national average allowed "
      f"amounts, office rows {_PHYS24}; 81403 covers a known variant identified by a genomic sequencing procedure. Was an assumed $600",
      rng=(345.22, 690.44), price_year=2024)
    r("nf1", "gt_cost", 2073.09, "derived",
      f"usual-care diagnostic work-up: NF1 full-gene sequencing CPT 81408 $1,830.10 + deletion/duplication 81405 $242.99 (a proxy: NF1 del/dup "
      f"has no code of its own), CY2024 Medicare national average allowed amounts {_PHYS24}. Usual care often diagnoses NF1 clinically without "
      f"a gene test; the share tested is not modeled, so this overstates the avoided cost. Was an assumed $1,500", rng=(1830.10, 2301.35),
      price_year=2024)
    r("nf1", "p_bilateral", 0.31, "derived",
      "share of permanent OPG vision loss that is bilateral: 11% both eyes / 36% worse eye with moderate-severe loss in 45 children followed 10+ "
      "years (Kinori 2021, PMID 32283094); upper bound 16.7% / 31.5% (Thiagalingam 2004, PMID 15019338)", rng=(0.142, 0.53))
    r("nf1", "horizon", 71.5, "proxy_published",
      "median survival in NF1 71.5 years, North West England genetic register (Evans 2011, PMID 21694737); register-ascertained, so genotype-first "
      "carriers probably live longer", rng=(55.0, 78.4))
    _searched_2026_10_16("nf1", "label_harm", "Prosser 2008 (PMID 18762606, owner-attested, abstract only): median time trade-off 0 among "
                         "parents who lived a false-positive screen, 1 week (0.019) hypothetical; a false-positive metabolic screen, not a true "
                         "lifelong label", rng=(0.0, 0.019))
    _searched_2026_10_16("nf1", "opg_onset_span", "31-36% of NF1 OPGs are diagnosed after age 6 (Thiagalingam 2004, PMID 15019338; Segal 2010, "
                         "PMID 20451859); a uniform onset with mean 5.2 years spans 10.4", rng=(3.0, 10.4))
    for k in ("other_benefit", "avoidable", "a_susp", "p_parent_known", "a_result"):
        _searched_2026_10_16("nf1", k, "PubMed search found no direct measurement (NF1 parameter research, see the findings file)")

    # ── Gaucher ──
    r("gaucher", "years_over", 54.0, "derived",
      "years on ERT of an over-treated person from age 18: to the 72-year life expectancy of non-splenectomized GD1 patients (Weinreb 2008, ICGG, "
      "PMID 18980271); ERT is lifelong once started (drug holidays are not maintenance, PMID 20542712; ICGG 20-year imiglucerase, PMID 33485799). "
      "Was an assumed 20. Childhood over-treatment (biomarker-triggered starts at 9 months-5 years) is not in the model", rng=(50.0, 62.0))
    r("gaucher", "p_known_usual", 0.12, "derived",
      "the six US states screening every newborn for Gaucher disease (IL, MO, NJ, TN, OR, NM; PMID 40407517) held 434,757 of 3,591,328 US births "
      "in 2023 (NCHS VSRR No. 35 Table 4) = 0.121 [web:cdc-nchs-vsrr35]; follow-up loss (19 of 60 NJ screen-positives unconfirmed) gives 0.083; "
      "sibling and carrier-couple identification adds to it", rng=(0.08, 0.35))
    r("gaucher", "wt_child", 19.2, "derived",
      "the childhood ERT cost is charged only over the lead window (ages 3.0-7.8 for type 1); sex-averaged CDC 2000 median weight averaged over "
      "those ages = 19.2 kg [web:cdc-growth-wtage]. Was 35 kg, the 3-17 average", rng=(14.1, 28.8))
    r("gaucher", "dose_child", 47.0, "derived",
      "screen-detected US children start imiglucerase at 60 U/kg fortnightly (3 of 3 New Jersey, PMID 40407517; 5 of 5 CHOP, PMID 41050550) and "
      "the ICGG reports an average of about 40 U/kg after 1-2 years (PMID 33485799); over the 4.8-year lead window about 47", rng=(40.0, 60.0))
    r("gaucher", "a_s_t3", 0.5, "proxy_published",
      "median age at symptom onset 0.50 years in six newborn-screening-diagnosed Taiwanese patients, mostly neuronopathic (Lu 2023, PMID "
      "37715271); one type 3 child started ERT at 5 weeks", rng=(0.1, 1.4))
    r("gaucher", "p_ert_t2", 0.67, "derived",
      "newborn-screening-detected type 2 infants started on ERT: New Jersey 1 of 2 (PMID 40407517), north-east Italy 2 of 2 (PMID 38248631), "
      "Taiwan at least 1 of 2 (PMID 37715271): 4 of 6", rng=(0.5, 1.0))
    _searched_2026_10_16("gaucher", "p_overtreat", "counterfactual, unmeasured: about 0 under a treat-on-signs rule (north-east Italy, PMID "
                         "38248631), up to about 0.5 under a biomarker trigger (lyso-Gb1 rose in about half of untreated children, PMID "
                         "31234327; CHOP starts ERT on a rise, PMID 41050550)", rng=(0.0, 0.5))
    _searched_2026_10_16("gaucher", "f_nn", "a published Ashkenazi share now exists (Pew 2020: 2.4% of US adults Jewish, two-thirds Ashkenazi = "
                         "1.6% of adults, not births) [web:pew-jewish-americans-2020]; interpolated on the printed points it gives about 0.75; the "
                         "gnomAD calculation has not been re-run at 1.6%")
    _searched_2026_10_16("gaucher", "f_oo", "at the Pew 1.6% Ashkenazi share the interpolation gives about 0.077 (approximate; not re-run)")
    _searched_2026_10_16("gaucher", "pen_adult", "proxy only: 10 of 29 never-treated French adults started treatment over 6.5 years (GANT, "
                         "owner-attested, abstract only)")
    _searched_2026_10_16("gaucher", "d_sym", "proxy only: a Thai utility gap of 0.36 between treated and untreated (PMID 40301284) suggests the "
                         "0.25 ceiling is low", rng=(0.0, 0.36))
    for k in ("lead_ad", "s_avoid", "s_avoid_ad", "loss_irrev_qaly", "anx_qaly", "q_neuro_oo", "lead_t2", "qaly_t2", "wt_t2", "dose_t2"):
        if MODELS["gaucher"][1][k]["tier"] == "assumption":
            _searched_2026_10_16("gaucher", k, "PubMed and registry search found no direct measurement (Gaucher parameter research)")

    # ── HFI ──
    r("hfi", "c_confirm", 554.82, "derived",
      f"3 x known familial variant analysis CPT 81403 (child and both parents) at $184.94, CY2024 Medicare national average allowed amount "
      f"{_PHYS24}", rng=(554.82, 1500.0), price_year=2024)
    r("hfi", "c_follow_year", 278.79, "derived",
      f"HFI follow-up is diet, growth, liver and renal function (GeneReviews schedule via ClinGen AC008: every 6-12 months after year 1): per "
      f"visit 99214 $119.71 + 2 x dietitian reassessment 97803 $26.82 + comprehensive metabolic panel 80053 $10.33 + urinalysis 81003 $2.19 = "
      f"$185.86, CY2024 Medicare national average allowed amounts {_PHYS24}; 1.5 visits a year. Was the OTC ammonia/amino-acid bundle, which "
      f"is not HFI surveillance. A labeled default: the visit content and 1.5 visits a year are the modeler's reading of the schedule", rng=(185.86, 371.72), price_year=2024)
    r("hfi", "u_symp", 0.149, "proxy_published",
      "utility gain on diagnosis and diet in celiac disease, EQ-5D index +0.149 (Majsiak 2021, PMID 33663388; Gray 2010 0.56 -> 0.84, PMID "
      "20423498); a dietary-exclusion disease, recall-based and partly adult; HFI infants often self-limit through sweet aversion", rng=(0.0, 0.27))
    _searched_2026_10_16("hfi", "p_present", "the only figure, 5 diagnosed cases in 100,000 Swiss births (Gitzelmann 1973, not in PubMed, via the "
                         "Boston University HFI laboratory page), divided by genetic prevalence gives 0.16-1.0; ClinGen AC008: no penetrance "
                         "estimate among molecularly identified people", rng=(0.16, 1.0))
    _searched_2026_10_16("hfi", "u_diet", "PKU partial-restriction diet disutility 0.050 (Olofsson 2022, PMID 34842989, owner-attested, abstract "
                         "only) is the upper anchor; HFI patients keep their diet rather than pay EUR 900 a year for a pill (Janssen 2025, PMID "
                         "40505295)", rng=(0.0, 0.05))
    for k in ("p_sev", "q_sev", "a_death", "p_true", "hh_diet_year", "w_np", "anx_qaly", "follow_years_np", "u_life", "credit_early", "b_np"):
        if MODELS["hfi"][1][k]["tier"] == "assumption":
            _searched_2026_10_16("hfi", k, "PubMed search of HFI cohorts and registries found no direct measurement (HFI parameter research)")

    # ── HHT ──
    r("hht", "p_event_before_dx_pavm", 0.72, "proxy_published",
      "share of PAVM brain abscesses occurring before PAVM diagnosis: 29 of 37 current and 18 of 28 earlier UK series, 47 of 65 (Boother 2017 Table "
      "1, PMID 28430880); abscess only, adult referral center; 'most PAVMs remaining undiagnosed until the time of clinical stroke' (PMID 34880092). "
      "DEFINITION MISMATCH: this parameter is the share before the usual HHT diagnosis (age 37); Boother counts events before PAVM "
      "diagnosis, which can come years later, so 0.72 may overstate the share screening could reach",
      rng=(0.64, 0.84))
    r("hht", "share_known_family", 0.2, "derived",
      "share of carrier parents clinically known = diagnosed prevalence / genetic prevalence: Sweden 9.3 per 100,000 (Emanuelsson 2026, PMID "
      "42410718) over 35-51 per 100,000 P/LP genetic prevalence (Gaetani 2026, PMID 41610956) = 0.18-0.27", rng=(0.1, 0.5))
    r("hht", "loss_per_year_pavm_survivor", 0.18, "derived",
      "stroke utilities 0.87/0.68/0.52 minor/moderate/major (Tengs 2003, PMID 12558469) applied multiplicatively to a 0.85 baseline, weighted by "
      "US PAVF stroke discharge (60.4% home, PMID 34082575) and abscess residual deficits (PMID 28430880)", rng=(0.14, 0.22))
    r("hht", "age_event_pavm", 50.0, "derived",
      "median age at PAVM ischemic stroke 52 (Shovlin 2014, PMID 24586400) and brain abscess 44-50 (Boother 2017, PMID 28430880), weighted 34:15 "
      "by CHORUS event counts: about 50. Abscess is not younger, as the earlier basis assumed", rng=(44.0, 57.5))
    r("hht", "years_after_event_pavm", 30.0, "derived", "80-year horizon minus the age at event, 50 (PMID 24586400, PMID 28430880)", rng=(22.5, 36.0))
    r("hht", "p_death_pavm_event", 0.043, "derived",
      "in-hospital case fatality 1.8% for PAVF ischemic stroke (US NIS, PMID 34082575) and 10% for brain abscess in recent decades (meta-analysis, "
      "PMID 24477107), weighted 34:15", rng=(0.018, 0.10))
    _searched_2026_10_16("hht", "cost_early_mgmt_shift", "only the iron part has a bound: US claims give 0.523 iron infusions per HHT "
                         "patient-year (Al-Samkari 2025, PMID 40600700), age-weighted at the engine's $880.51 per infusion and discounted = "
                         "$3,214 at most, with nothing netted for iron the undiagnosed receive; the ENT procedure part is unsourced")
    _searched_2026_10_16("hht", "share_recoverable_early_mgmt", "CHORUS (PMID 41843464): 8% of first anemia diagnoses and 1% of first IV iron "
                         "fall before 18, and childhood epistaxis is mild (median severity 1.6), so there is little to recover early; 0 stays")
    for k in ("harm_qaly_result_anxiety", "eff_embolization"):
        _searched_2026_10_16("hht", k, "no trial (Cochrane: none for embolization) and no QALY measurement (BabySeq: no lasting distress)")


#: 2026-10-18: the project's "work on all" for four gaps the 2026-10-16 research turned up (NF1 one-eye vision loss and clinical expression,
#: Gaucher childhood over-treatment and type 3 weight and dose, HFI exposure timing). New parameters enter the bases at values that
#: reproduce the earlier structure and are set here, so the dated record can undo them.
RESEARCHED_2026_10_18: dict[str, dict[str, dict]] = {}


def _research_2026_10_18():
    rec = RESEARCHED_2026_10_18
    r = lambda m, k, v, tier, basis, **kw: _research(m, k, v, tier, basis, record=rec, **kw)
    # ── NF1 ──
    r("nf1", "u_loss_unilateral", 0.037, "proxy_published",
      "decrement when only one eye is affected (owner decision 2026-10-18; WAS 0, because the bilateral source bands by the BETTER-seeing eye, "
      "PMID 12799229): persistent unilateral amblyopia and/or strabismus in a population-based Dutch adult cohort, time-trade-off utility 0.963, a "
      "3.7% loss (standard gamble 0.9996) (van de Graaf 2010, PMID 20697731). A CROSS-SOURCE PAIRING: the bilateral 0.27 is measured against 0.88 "
      "in US ophthalmic patients, this against 1.0 in a different condition (amblyopia, not optic atrophy; no field loss)", rng=(0.0004, 0.07))
    r("nf1", "p_clinical", 0.55, "derived",
      "share of reported genotype-first NF1 carriers with clinically expressed NF1, the population the OPG risks were measured in: among "
      "germline-range NF1 P/LP carriers in the Penn Medicine BioBank 20-21 of 37-38 had an NF1 diagnosis = 0.54-0.55 (Safonov 2025, PMID 40169570, "
      "open full text read); 47% of carriers lack the diagnosis (Felker 2026, PMID 41277540). A LOWER BOUND for benefit: it assumes undiagnosed "
      "carriers carry no OPG risk; adult biobank, not birth. Scales benefit only. NOT reconciled with `manifest` (complete penetrance, AAP, from "
      "clinically ascertained families) or with the clinical birth-incidence yield", rng=(0.54, 1.0), psa=(0.54, 0.85))
    # ── Gaucher ──
    r("gaucher", "a_over_start", 2.4, "proxy_published",
      "age at a biomarker-triggered ERT start in a screen-detected child: New Jersey newborn screening, subject 2 started imiglucerase at 29 "
      "months (PMID 40407517); the CHOP screen-detected series started ERT between 9 months and 5 years (PMID 41050550). WAS 18 (adult years "
      "only), which left the childhood years of over-treatment out", rng=(0.75, 5.0), psa=(1.0, 4.0))
    r("gaucher", "wt_over_child", 35.6, "derived",
      "mean body weight of an over-treated child from 2.4 to 18 years: sex-averaged medians, the WHO standards under age 2 as CDC recommends and "
      "the CDC 2000 charts from 2, time-averaged [web:cdc-who-wtage] [web:cdc-growth-wtage]. Range: a start at 5 y (39.6 kg) to one at 9 months "
      "(33.2 kg)", rng=(33.2, 39.6), psa=(34.0, 38.0))
    r("gaucher", "wt_t3", 9.76, "derived",
      "mean body weight of a type 3 infant over its screen-to-usual ERT window (0.5 to 1.9 years): sex-averaged WHO median weight-for-age, the "
      "standard CDC recommends under age 2, time-averaged [web:cdc-who-wtage]. WAS charged at the type 1 lead window's weight", rng=(9.0, 10.45),
      psa=(9.3, 10.2))
    r("gaucher", "dose_t3", 60.0, "proxy_published",
      "imiglucerase U/kg a fortnight for a type 3 infant: screen-detected US children start at 60 U/kg (all 3 New Jersey type 1 children, PMID "
      "40407517; all 5 CHOP children, PMID 41050550), the US label maximum, and the type 3 window is the starting phase. Neuronopathic guidance: "
      "120 U/kg is not supported for neurological disease but may be needed for severe visceral disease (Vellodi 2009, PMID 19655269). The ICGG "
      "type 3 registry paper (PMID 28040394) gives no dose in its abstract; its full text could not be read", rng=(40.0, 120.0), psa=(45.0, 90.0))
    _searched_2026_10_16("gaucher", "p_overtreat", "2026-10-18: with the childhood years now charged, this unmeasured share is the model's "
                         "largest swing (full-cost NMB about -222,000 at 0 and -2,400,000 at 0.5)")
    # ── HFI ──
    r("hfi", "credit_split", 1.0, "assumption",
      "STRUCTURAL SWITCH, not evidence: 1 = crises are credited only if they would come after the result, while the symptomatic years, the "
      "diagnostic odyssey, the follow-up and the household diet are credited for every presenting child still undiagnosed at the result "
      "(2026-10-18). 0 reproduces the drafted structure, in which one credit share scaled all of them")
    r("hfi", "e_first6w", 0.06, "derived",
      "share of presenting infants first exposed to fructose or sucrose in the first 6 weeks, MODERN US: formula sucrose before day 34 = any "
      "formula by day 34 (0.381: 13.9% never breastfed + 86.1% x 22.6-33.6% of breastfed infants supplemented, CDC NIS-Child 2023 births) x 15.4% "
      "of formula-fed infants on a sucrose-containing formula (NHANES 2015-16, Young 2020, PMID 33198077) = 0.059 (0.051-0.066); symptom onset "
      "before weaning in 1 of 16 pooled cases (Tang 2022) agrees. Counts formula only (not oral sucrose analgesia or medicines), so a lower bound. "
      "WAS 0.55 (11 of 20, Baerlocher 1978, PMID 738900, a Swiss hospital series when sugared formulas were in use), now the upper end",
      rng=(0.051, 0.55), psa=(0.051, 0.2))


def _apply_research():
    """Apply the 2026-10-12 research once, after the wave-1 and hemochromatosis models are registered (where this module imports
    them, above). Called once, at the end of this module; it does nothing while wave 1 is unregistered (run as a script)."""
    global _RESEARCH_APPLIED
    if _RESEARCH_APPLIED or not globals().get("_WAVE1_REGISTERED"):
        return
    _RESEARCH_APPLIED = True
    _relabel_printed()
    _research_batch1()
    _research_batch2()
    _research_batch3()
    _research_gates()
    _research_step3()
    _research_step4()
    _research_harms()
    _research_align()
    _research_costs_2026_10_15()
    _research_costs_2026_10_15_b()
    _research_costs_2026_10_15_c()
    _research_costs_2026_10_15_d()
    _research_2026_10_16()
    _research_2026_10_18()
    from econ.research import pediatric_research_2026_10_30   # its own module: this one is over 1,500 lines
    pediatric_research_2026_10_30.apply(sys.modules[__name__])


_apply_research()


if __name__ == "__main__":
    res = run()
    for n, r in res.items():
        print(f"\n{n}: QALY {r['qaly_per_carrier']}, total cost ${r['cost_per_carrier']:,.0f} (payer ${r['payer_cost']:,.0f}, household ${r['cost_to_individual']:,.0f}); "
              f"NMB to the individual ${r['nmb_individual']:,}, full-cost NMB ${r['nmb_per_carrier']:,} per carrier; "
              f"${r['value_per_newborn_screened']:.4f} per newborn screened (yield range {r['value_per_newborn_at_yield_range']})")
        pa = r["psa"]
        print(f"   PSA ({pa['n']:,} draws): mean ${pa['mean_nmb']:,}, 95% ${pa['p2_5']:,} .. ${pa['p97_5']:,}, P(net benefit > 0) = {pa['prob_positive']:.0%}; "
              f"drivers: " + ", ".join(f"{k} {v:.0%}" for k, v in list(pa['variance_share'].items())[:3]))
        for t in r["one_way"]:
            be = t["breakeven"]
            print(f"   {t['parameter']:28s} [{t['tier']:10s}] NMB {t['nmb_at_low']:>12,} .. {t['nmb_at_high']:>12,}   break-even: "
                  + ("none in range" if be is None else f"{be:,.3f}"))
    if "--write" in sys.argv:
        print("\nwriting is done by tools/build_pediatric_models.py")
