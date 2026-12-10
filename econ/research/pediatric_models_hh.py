# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ped111 hereditary hemochromatosis (HFE C282Y/C282Y, autosomal recessive): a condition added to the pediatric registry 2026-10-13.

The author asked for it ("add it please", "build the hemochromatosis row now"); it is the registry's 111th condition (the other 110 are the
stage-3 evidence map). It is a researched model, not an analyst scenario.

WHAT IS PRICED. A BOY with two C282Y alleles (c.845G>A, p.Cys282Tyr, GRCh38 6-26092913-G-A) reported at birth by a genomic newborn screen,
recalled for iron studies as an adult, monitored for life and treated by venesection when ferritin rises, against today's care (about 4% of
homozygous men are diagnosed before symptoms). The value is the Markov replication of de Graaff 2017 that the adult row `carrier_hh_male`
already uses (econ/hfe_degraaff2017.py, PMID 29442300), restated at the engine's 3% and discounted to BIRTH, not to the age of
identification, so the child and the adult rows are one model read at two ages.

WHAT IS NOT. Girls: the source scores treatment as a quality-of-life loss for women (its utilities rise from Category 1 to 2), and only 1.2% of
homozygous women develop iron-overload-related disease (Allen 2008, PMID 18199861), so no female value is taken (as for the adult row).
C282Y/H63D compound heterozygotes and H63D or S65C alleles: not this genotype (allele gate).

THE EVIDENCE CAVEAT TRAVELS WITH THE NUMBER. The replication has 84.8% of untreated men from 30 entering the symptomatic category; HealthIron
(Allen 2008) found iron-overload-related disease in 28.4% of homozygous men over about 12 years. The base case keeps the replication as
published, for consistency with the adult row; the scenarios show the penetrance-calibrated value (the disease-state gain scaled by 28.4/84.8)
and the survival-only floor (utilities held equal in every category).
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pediatric_models_hh` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pediatric_models_hh"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pediatric_models_hh", _sys.modules[__name__])

from econ.pathways.iron import hfe_degraaff2017 as _dg
from econ.research.pediatric_models_base import _P, annuity

#: GRCh38 keys as the engine's ClinVar table carries them
C282Y = "6-26092913-G-A"
H63D = "6-26090951-C-G"
S65C = "6-26090957-A-T"

#: the share of homozygous men the replication has entering Category 3 (symptoms) from 30, untreated; HealthIron's 28.4% is the observed rate
MODEL_LIFETIME_DISEASE_SHARE = 0.848
HEALTHIRON_MEN = 0.284
CALIBRATION = round(HEALTHIRON_MEN / MODEL_LIFETIME_DISEASE_SHARE, 3)


def _gain(p):
    """(QALY gain, discounted category years) of identifying a homozygous man at `a_recall`, discounted to BIRTH at `disc`."""
    v = lambda k: p[k]["value"]
    a = int(round(v("a_recall")))
    mech = "dropout" if v("mech") >= 0.5 else "yearly"
    flat = (_dg.UTILITY["male"][0],) * 4 if v("util_flat") >= 0.5 else None
    full = _dg.per_identified_qaly("male", a, mech, v("disc"), a, flat)
    surv = _dg.per_identified_qaly("male", a, mech, v("disc"), a, (_dg.UTILITY["male"][0],) * 4)
    return surv + v("calib") * (full - surv), _dg.state_years_identified("male", a, mech, v("disc"), a)


def hh(p):
    v = lambda k: p[k]["value"]
    r = v("disc")
    a = v("a_recall")
    life = v("horizon")
    gain, sy = _gain(p)
    f = sy["factor"]
    retain = v("p_labs") * v("p_child_retain")
    qaly = retain * gain

    # payer costs, USD per boy with a reported result, discounted to birth
    c0 = v("c_confirm") + v("c_counsel")
    alive = f * sum(sy["treated"])                      # discounted years alive and monitored from the recall age (those not already diagnosed)
    monitor = (v("c_visit") * v("visits_yr") + v("c_lab_yr")) * alive
    a_over = v("a_overload")
    ann = lambda end, start=0.0: annuity(end, start, r)
    therapy = v("p_overload") * v("c_phleb") * (v("n_induct") * (1 + r) ** -a_over + v("n_maint_yr") * ann(life, a_over))
    avoided = v("calib") * f * (v("c_c3_year") * (sy["untreated"][2] - sy["treated"][2])
                                + v("c_c4_year") * (sy["untreated"][3] - sy["treated"][3]))
    cost = c0 + retain * (monitor + therapy - avoided)
    return qaly, cost


HH_BASE = {
    "disc": _P(0.03, "assumption", "3% annual discount rate to birth (HTA convention; brief); the replication's own 5% is restated"),
    "a_recall": _P(30.0, "published", "age at which the replication identifies a homozygous man and starts treatment: genotyping men at 30, 40% vs 3% "
                   "of homozygotes identified (de Graaff 2017, PMID 28035629 abstract; Markov model PMID 29442300)"),
    "mech": _P(0.0, "derived", "treated-arm adherence mechanics: 0 = adherence is a fresh probability each year (in the adult replication, econ/pathways/iron/hfe_degraaff2017.py at 5% "
               "discounting and age 30, this reproduces the screening CEA's implied 0.00414 QALY per man screened, PMID 28035629; this model's own "
               "output discounts 3% to birth and applies uptake and retention the source does not print, so it is not that figure); 1 = dropouts never resume (the replication's low end, which does not reproduce it)"),
    "util_flat": _P(0.0, "derived", "0 = the source's category utilities (0.88, 0.85, 0.59, 0.59; PMID 29442300 Table 2); 1 = utilities held equal in "
                    "every category, which leaves only the survival gain (mortality alone)"),
    "calib": _P(1.0, "assumption", f"1 = the replication as published; {CALIBRATION} = the disease-state gain scaled by HealthIron's 28.4% of homozygous "
                "men with iron-overload-related disease over about 12 years (Allen 2008, PMID 18199861) over the replication's 84.8% of untreated men "
                "entering Category 3 from 30 (computed from its Table 2 transitions); 0.452 = the same scaled to the UK Biobank's 38.3% of homozygous "
                "men with a core diagnosis (Pilling 2019, PMID 30651232)"),
    "p_labs": _P(0.688, "proxy_published", "99 of 144 adults told they were C282Y homozygous by research genomic screening (Geisinger MyCode, median age 62) had "
                 "a recommended laboratory test after disclosure (Wilson 95% interval 0.607 to 0.757); an adult disclosure, not a childhood one (PMID 37870835)"),
    "p_child_retain": _P(0.5, "assumption", "share of boys whose childhood result is kept and recalled in adulthood so that the adult follow-up above can "
                         "happen; no study follows children told they are C282Y homozygous into adult monitoring (searched 2026-10-13); relatives' testing "
                         "uptake 24% to 53% (PMID 14667749) and 27 of 28 adolescent homozygotes with iron indices measured (PMID 22234159) bound it"),
    "c_confirm": _P(65.36, "published", "CPT 81256 HFE gene analysis, CY2026 Medicare CLFS national limit $65.36 [web:cms-clfs-2026]", 2026),
    "c_counsel": _P(177.36, "published", "CPT 99204 new-patient visit, CY2026 PFS non-facility national $177.36 [web:cms-pfs-2026-rvu]", 2026),
    "c_visit": _P(95.19, "published", "CPT 99213 established-patient visit, CY2026 PFS non-facility national $95.19 [web:cms-pfs-2026-rvu]", 2026),
    "visits_yr": _P(1.0, "assumption", "monitoring visits per year; no US schedule found for a C282Y homozygote without iron overload (EASL 2022 gives ferritin "
                    "targets, 50 ug/L to deplete and 50 to 100 to maintain, not a visit interval, PMID 37440950)"),
    "c_lab_yr": _P(38.18, "published", "annual iron studies: ferritin 82728 $13.63 + iron 83540 $6.47 + iron-binding capacity 83550 $8.74 + venipuncture 36415 "
                   "$9.34, CY2026 CLFS national limits [web:cms-clfs-2026]", 2026),
    "horizon": _P(80.0, "assumption", "lifetime horizon in years for the maintenance course; mortality is not applied to it, which overstates the cost slightly"),
    "p_overload": _P(round(_dg.lifetime_share_category2("male"), 4), "derived", "share of homozygous men who ever need venesection: the share of the "
                     "replication's untreated men from 30 who are ever in Category 2 or beyond (elevated iron studies), computed from its Table 2 "
                     "transitions (PMID 29442300); the treated arm is kept in Category 1 by venesection, so the model needs the same share to be treated"),
    "a_overload": _P(44.0, "derived", "age at which venesection begins: 30 + 1/0.071, the mean wait for the source's untreated Category 1 -> 2 transition "
                     "(0.071 a year in men, PMID 29442300 Table 2)"),
    "n_induct": _P(16.0, "proxy_published", "mean phlebotomies to ferritin below 50 ug/L in 85 men with baseline ferritin below 1000 ug/L, SD 6.8 (Mousavi 2015, "
                   "Norway, PMID 26380265); 34.0 above 1000 ug/L"),
    "n_maint_yr": _P(3.5, "proxy_published", "maintenance venesections per year: 'therapeutic venesection (3-4 times annually)' (de Graaff 2017 model input, "
                     "Australia, PMID 29442300); a US patient survey gives about 6 a year (0.5 units a month, PMID 10378847)"),
    "c_phleb": _P(98.20, "published", "CPT 99195 phlebotomy, CY2026 PFS non-facility national $98.20 [web:cms-pfs-2026-rvu]", 2026),
    "c_c3_year": _P(0.0, "assumption", "annual payer cost of Category 3 (arthropathy, fatigue): no US figure found (searched 2026-10-13); the only "
                    "HH-cohort figure is Australian, AUD 3,681 a year in 2015 (government perspective, PMID 29442300), about USD 2,400 at the 0.65 rate the "
                    "repo assumes elsewhere; zero is the conservative base (no avoided cost) and that figure is the high end"),
    "c_c4_year": _P(12_022.0, "published", "annual payer cost of Category 4 (cirrhosis, hepatocellular carcinoma, diabetes, heart disease): the lowest US figure "
                    "among its components, the medical cost attributable to diabetes, $12,022 a person a year in 2022 dollars (ADA, PMID 37909353); the "
                    "cirrhosis figures are higher: compensated $20,996 and decompensated $47,631 a year, total cost of care, Medicare Advantage, 2021 "
                    "dollars (PMID 39773884)", 2022),
}

HH_RANGES = [
    ("a_recall", 30.0, 50.0), ("mech", 0.0, 1.0), ("util_flat", 0.0, 1.0), ("calib", CALIBRATION, 1.0), ("p_labs", 0.607, 0.757),
    ("p_child_retain", 0.1, 1.0), ("visits_yr", 0.5, 2.0), ("p_overload", 0.5, 1.0), ("n_maint_yr", 3.0, 6.0), ("n_induct", 9.2, 34.0),
    ("c_c3_year", 0.0, 2_400.0), ("c_c4_year", 12_022.0, 47_631.0),
]
HH_PSA_RANGES = [
    ("a_recall", 30.0, 45.0), ("calib", CALIBRATION, 1.0), ("p_labs", 0.607, 0.757), ("p_child_retain", 0.25, 0.75),
    ("visits_yr", 0.5, 1.5), ("p_overload", 0.7, 1.0), ("n_maint_yr", 3.0, 4.0), ("n_induct", 12.0, 20.0), ("c_c4_year", 12_022.0, 30_000.0),
]

HH_YIELD = (1.3693e-3, 1.1990e-3, 1.9900e-3,
            "BOYS with two C282Y alleles, per birth: gnomAD v4.1 allele frequencies by ancestry (exome plus genome, filters empty), q^2 within ancestry, "
            "weighted by US births (tools/pediatric_scenario_harms.py weights: non-Hispanic White 51.4%, Hispanic 27.9%, Black 14.1%, Asian 6.5%) = "
            "267.3 per 100,000 births (1 in 374), times 0.5 for boys. Low and high apply de Graaff's prevalence range for C282Y homozygotes, 0.44% to "
            "0.74% (PMID 29442300 Table 2), to the non-Hispanic White share of births and add the other ancestries' gnomAD contribution (7.9 per "
            "100,000). C282Y only: H63D and S65C alleles are refused by the allele gate.")

HH_SLOT_META = dict(
    population="boy with a reported C282Y/C282Y HFE genotype at birth (affected, not a carrier)",
    intervention="Newborn genomic screen reporting two HFE C282Y alleles, confirmation (CPT 81256) and counseling, recall for ferritin and transferrin "
                 "saturation from adulthood with annual monitoring, and venesection when iron indices rise",
    comparator="Usual care: diagnosis by symptoms, incidental iron studies or family testing (about 4% of homozygous men are identified before "
               "symptoms in the replication's pathway)",
    genes=["HFE"], require_tokens=[], exclude_tokens=["H63D", "S65C", "COMPOUND", "HIS63ASP", "SER65CYS", "C.187C>G", "RS1799945", "C.193A>T",
                                                     "RS1800730"],
    conditional_context="", inheritance="AR", sex="male",
    other_sex_reason=("no value for a girl: the source's female utilities rise from Category 1 to 2 (0.71 to 0.77), so it scores treatment as a loss, and "
                      "only 1.2% of homozygous women develop iron-overload-related disease (Allen 2008, PMID 18199861)"),
    allele_include=[C282Y], allele_exclude=[H63D, S65C], claims_pending=True, decision_key="hfe_venesection")

HH_PRICE_YEARS = {"c_confirm": 2026, "c_counsel": 2026, "c_visit": 2026, "c_lab_yr": 2026, "c_phleb": 2026, "c_c4_year": 2022}
HH_PRICE_YEAR_UNSTATED = ("visits_yr", "n_maint_yr", "n_induct", "c_c3_year")

#: scenarios shown beside the base case
HH_SCENARIOS = {
    "penetrance-calibrated to HealthIron (28.4% over the model's 84.8%)": {"calib": CALIBRATION},
    "penetrance-calibrated to UK Biobank (38.3% over the model's 84.8%)": {"calib": round(0.383 / MODEL_LIFETIME_DISEASE_SHARE, 3)},
    "dropouts never resume": {"mech": 1.0},
    "survival gain only (utilities equal)": {"util_flat": 1.0},
    "monitoring starts at 40": {"a_recall": 40.0},
}


def register(pm) -> None:
    """Register the model into `pm`, the pediatric_models module, which calls this with itself where it imports this module (after
    wave 1); idempotent."""
    if getattr(pm, "_HH_REGISTERED", False):
        return
    name = "hfe"
    assert name not in pm.MODELS, name
    pm.MODELS[name] = (hh, HH_BASE, 111)
    pm.YIELD[name] = HH_YIELD
    pm.RANGES[name] = list(HH_RANGES)
    pm.PSA_RANGES[name] = list(HH_PSA_RANGES)
    pm.SLOT_META[name] = HH_SLOT_META
    pm.PRICE_YEARS[name] = dict(HH_PRICE_YEARS)
    pm.PRICE_YEAR_UNSTATED[name] = tuple(HH_PRICE_YEAR_UNSTATED)
    pm.SCENARIOS[name] = dict(HH_SCENARIOS)
    pm._HH_REGISTERED = True
