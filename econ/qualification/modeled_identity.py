# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The identity and source context of every modeled-total row, authored at
the producer (2026-09-27).

WHY THIS EXISTS. `econ.modeled_total` priced each clinical decision once and
published the result, but carried no identity the canonical ledger could
check (`econ.double_counting`), so `econ.qualified_surface.collect()` never
saw it: every one of the 50 public-demonstration payloads had zero
headline-eligible results while the modeled total carried $90,492 for one of
them. The ledger's rule is that an identity is AUTHORED where the value is
produced and never synthesized downstream, so the pairs live here, beside the
producer, and `modeled_total._build` attaches them to its own rows.

WHAT AN IDENTITY IS HERE. (intervention, clinical outcome) of the decision,
the ledger's credit key. Where the repository already names a pair it is
reused, so a legacy row and a modeled row of the same decision collide rather
than pass as two credits:

  * the legacy credit ledger (`double_counting.LEDGER`): lipid lowering /
    atherosclerotic event, enhanced screening / breast cancer;
  * the PGx registry (`pgx_pathways.DECISION_IDENTITY`) for the drug
    decisions it declares.

A decision with no authored pair gets NO identity and is excluded from the
ledger and reported; it is never given a synthetic key.

TIME WINDOWS ARE DISJOINT CONSEQUENCES, NOT DUPLICATES. A lifetime drug
decision is published as two rows -- the next 10 years (sourced shares) and
the years after (shares held for life, research) -- and the antidepressant
decision as the trial-supported part and the modeled remainder. Each pair of
rows sums to one value by construction (`_lifetime_split`: v_life - v_10;
`antidepressant_long_horizon`: 0.381 - 0.010 QALY), and no event falls in both,
so each is its own credit on a windowed outcome id. A second MODEL of the
same consequence is a BENCHMARK_ALTERNATE, never a window.

THE SOURCE CONTEXT (population, intervention, comparator, setting, horizon,
discounting, the source's currency and price year, and the decision STAGE) is
transcribed from each model's own note and inputs. A field a source note does
not state is None, never filled in.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.modeled_identity` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.modeled_identity"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "modeled_identity", _sys.modules[__name__])

from econ.qualification.double_counting import Intervention as _IV, Outcome as _OC
from econ.pathways.pgx.pgx_pathways import decision_identity as _pgx_pair

CONSTRUCT = "NET_MONETARY_BENEFIT_QALY_BASED"
SOURCE = "AUTHORITATIVE_MODEL_SPEC"

#: The three stages a genomic result's value can be counted from (project
#: accounting brief, 2026-09-27). They charge different things: screening
#: charges the test per person screened; returning an already generated
#: result charges its disclosure (counseling and variant review) once;
#: acting on an established result charges neither.
STAGE_SCREENING = "a screening program's result, restated per carrier identified"
STAGE_RETURN = "returning an already generated result"
STAGE_ACTING = "acting on an established carrier result"

#: decision key -> (intervention_id, clinical_outcome_id)
DECISION_PAIR: dict[str, tuple[str, str]] = {
    # carrier decisions; the legacy ledger's pairs where it has one
    "colorectal_surveillance": (_IV.ENHANCED_SCREENING.value,
                                _OC.COLORECTAL_CANCER.value),
    "breast_screening": (_IV.ENHANCED_SCREENING.value,
                         _OC.BREAST_CANCER.value),
    "statin_initiation": (_IV.LIPID_LOWERING.value,
                          _OC.ATHEROSCLEROTIC_EVENT.value),
    "gynecologic_risk_reduction": (_IV.RISK_REDUCING_SURGERY.value,
                                   "gynecological_cancer"),
    "hfe_venesection": ("therapeutic_venesection",
                        "iron_overload_organ_damage"),
    "prostate_screening": (_IV.ENHANCED_SCREENING.value, "prostate_cancer"),
    # BRCA2 in a man (2026-09-27): Peters 2024 strategies; Guzauskas 2020 cascade
    "pancreatic_surveillance": (_IV.ENHANCED_SCREENING.value, "pancreatic_cancer"),
    "hboc_relatives_cascade": ("cascade_testing_of_relatives",
                               "breast_ovarian_cancer"),
    "ryr1_anesthesia": ("non_triggering_anesthesia",
                         "malignant_hyperthermia"),
    "hcm_surveillance": ("cardiomyopathy_surveillance",
                         "hypertrophic_cardiomyopathy_sudden_death"),
    "arvc_surveillance": ("cardiomyopathy_surveillance",
                          "arrhythmogenic_cardiomyopathy_sudden_death"),
    "lqt_treatment": ("beta_blocker_therapy", "long_qt_cardiac_event"),
    # drug decisions the PGx registry names
    "clopidogrel": _pgx_pair("benefit:pgx:clopidogrel"),
    "abacavir": _pgx_pair("benefit:pgx:abacavir"),
    "warfarin": _pgx_pair("benefit:pgx:warfarin_dosing"),
    "irinotecan": _pgx_pair("benefit:pgx:irinotecan_dosing"),
    "tacrolimus": _pgx_pair("benefit:pgx:tacrolimus_dosing"),
    "statin_slco1b1": _pgx_pair("benefit:pgx:simvastatin_myopathy_avoidance"),
    "thiopurine": _pgx_pair(
        "benefit:pgx:thiopurines_azathioprine_6_mercaptopurine"),
    "dpyd": _pgx_pair(
        "benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine"),
    # drug decisions the registry does not name, each a single decision
    "dpyd_breast": ("dpyd_guided_capecitabine_dosing",
                    "capecitabine_toxicity_metastatic_breast_cancer"),
    "clopidogrel_stroke": ("genotype_guided_antiplatelet_selection",
                           "recurrent_ischemic_stroke"),
    "antidepressant_selection": ("genotype_guided_antidepressant_selection",
                                 "depression_remission"),
    "opioid_analgesia": ("genotype_guided_opioid_selection",
                         "opioid_analgesic_failure_or_toxicity"),
    "naltrexone": ("genotype_guided_naltrexone_prescribing",
                   "alcohol_use_disorder_relapse"),
    "isoniazid": ("genotype_guided_isoniazid_dosing",
                  "isoniazid_hepatotoxicity"),
    # read from the PGx registry, like abacavir's: the HLA producer's row for the same decision resolves to this pair through the registry's alias,
    # so a producer row and a modeled row of the allopurinol decision collide instead of passing as two credits
    "allopurinol": _pgx_pair("benefit:pgx:allopurinol"),
    "carbamazepine_b1502": ("genotype_guided_carbamazepine_avoidance",
                            "carbamazepine_stevens_johnson_or_ten"),
    # polygenic decisions (F1, owner 2026-10-23: "author that identity in an engine change, so the ledger records the role the modeled
    # total already gives them"): each the (intervention, outcome) its research note states (research/polygenic_expected.md). The shared
    # decisions (statin initiation, breast screening) keep their pairs above; prostate screening reuses the carrier decision's pair, so a
    # BRCA2 man's two prostate values collide in the ledger instead of passing as two credits. The decisions that change nothing
    # ("none: BMI and waist are measured at visits") have no intervention to name and stay without a pair.
    "t2d": ("lifestyle_and_medical_diabetes_prevention", "type_2_diabetes"),
    "prostate_prs": (_IV.ENHANCED_SCREENING.value, "prostate_cancer"),
    "af_prs": ("earlier_wearable_af_screening", "atrial_fibrillation_stroke"),
    "alzheimers_prs": ("multidomain_prevention_programme", "dementia"),
    "hypertension_sbp_prs": (_IV.BLOOD_PRESSURE_CONTROL.value, _OC.HYPERTENSIVE_END_ORGAN.value),
    "ckd": ("albuminuria_screening_and_sglt2_inhibitor", "chronic_kidney_disease_progression"),
    "mdd_prs": ("indicated_prevention_minimal_contact_cbt", "major_depressive_episode"),
    "ibd_prs": ("direct_endoscopy_for_symptomatic_adult", "inflammatory_bowel_disease_diagnosis"),
    "asthma_prs": ("lower_threshold_diagnostic_spirometry", "asthma_diagnosis"),
    "ra_prs": ("earlier_antibody_testing_and_rheumatology_referral", "rheumatoid_arthritis_diagnosis"),
    "bmi_obesity_prs": ("counsellor_led_intensive_lifestyle_programme", "overweight_related_morbidity"),
    "biomarker_crp": ("hscrp_measurement_as_risk_enhancer", "atherosclerotic_cardiovascular_event"),
    "biomarker_liver": ("liver_panel_and_fib4_measurement", "advanced_liver_fibrosis"),
    "biomarker_hematology": ("complete_blood_count_measurement", "hematological_disorder_detection"),
    # wellness decisions a trial measured as null
    "wellness_vitamin_d": ("vitamin_d_testing_and_supplementation",
                           "fracture"),
    "wellness_b12": ("vitamin_b12_testing_and_supplementation",
                     "neurologic_decline"),
}

#: decision -> (base decision, window) for rows that are one disjoint part
#: of a decision's value. The `_after_10y` rows are read from their own
#: `decision_base`; this table holds the rest.
_WINDOWS: dict[str, tuple[str, str]] = {}
# (review 2026-09-28) the antidepressant rows were declared windows
# ("trial_supported" / "beyond_trials") of one value; they are two models of
# one strategy, grouped by their `decision_key`, one selected, one an
# alternative -- a second model of a consequence is never a window

#: WHICH WINDOWS OF ONE OUTCOME ARE DISJOINT BY CONSTRUCTION. A lifetime drug
#: decision is published as the next 10 years and the years after
#: (`_lifetime_split`: v_life - v_10), so no event falls in both and the two
#: rows add to the lifetime value. Declared here, beside `window_of`, because
#: this is the one place that creates windows: `econ.additivity` treats two
#: rows of the same (intervention, outcome) as legitimate only when their
#: windows are a declared pair, and as double credit otherwise (the same
#: window twice, a windowless row beside a windowed one, an undeclared pair).
DISJOINT_WINDOWS = frozenset({frozenset({"first_10y", "after_10y"})})


def decision_key_of(row: dict, carrier_keys=None) -> str:
    """The decision a row values (its selection key), window stripped."""
    d = str(row.get("decision") or "")
    k = str(row.get("key") or "")
    if not d and k.endswith("_cascade"):
        # relatives' cascade testing: the parent carrier value's decision
        return (carrier_keys or {}).get(k[:-len("_cascade")], "")
    if d in _WINDOWS:
        return _WINDOWS[d][0]
    if row.get("decision_base"):
        return str(row["decision_base"])
    return str(row.get("decision_key") or d)


def window_of(row: dict, lifetime_bases=frozenset()) -> str:
    """Which disjoint part of the decision's value this row is, or ""."""
    d = str(row.get("decision") or "")
    if d in _WINDOWS:
        return _WINDOWS[d][1]
    if row.get("decision_base"):
        return "after_10y"
    if d in lifetime_bases and str(row.get("horizon") or "").startswith(
            "the next 10 years"):
        return "first_10y"
    return ""


def identity(row: dict, role: str, lifetime_bases=frozenset(),
             carrier_keys=None) -> dict | None:
    """The serialisable identity of one row, or None when no pair is
    authored for its decision (excluded from the ledger and reported)."""
    key = decision_key_of(row, carrier_keys)
    pair = DECISION_PAIR.get(key)
    if not pair:
        return None
    if str(row.get("key") or "").endswith("_cascade"):
        # the same decision in relatives: its own intervention and outcome,
        # on its own arm, never the person's credit
        return {"pathway_id": f"modeled:cascade:{key}",
                "intervention_id": "cascade_testing_of_relatives",
                "clinical_outcome_id": pair[1] + "@relatives",
                "construct": CONSTRUCT, "role": role, "window": "",
                "source": SOURCE}
    win = window_of(row, lifetime_bases)
    return {"pathway_id": f"modeled:{key}",
            "intervention_id": pair[0],
            "clinical_outcome_id": pair[1] + (f"@{win}" if win else ""),
            "construct": CONSTRUCT, "role": role, "window": win,
            "source": SOURCE}


# ── source context, transcribed from each model's note ───────────────────

def _ctx(population, intervention, comparator, setting, horizon, discount,
         currency, price_year, stage, per, other_estimand=""):
    d = {"population": population, "intervention": intervention,
         "comparator": comparator, "setting": setting,
         "source_horizon": horizon, "source_discount_rate": discount,
         "source_currency": currency, "source_price_year": price_year,
         "stage": stage, "per": per}
    if other_estimand:
        # THE OTHER ECONOMIC QUESTION THE SAME SOURCE ANSWERS, shown beside
        # the value and never netted or added (project, 2026-09-28: post-
        # sequencing decision value and genome-first screening value must
        # never be silently mixed)
        d["other_estimand"] = other_estimand
    return d


#: THE LYNCH GENOME-FIRST SCREENING VALUE (estimand B), from the same source
#: row as the post-sequencing value (estimand A); recomputed from the
#: CarrierValue by tests/unit/test_closure_2026_09_28.py so it cannot drift
LYNCH_SCREENING_ESTIMAND = (
    "genome-first screening value, a different question (not netted, not added): "
    "a Lynch-only test at 200 USD per person is not cost-effective in Guzauskas 2022 "
    "(ICER 153,200 USD per QALY without cascade testing), so its net monetary benefit "
    "is negative per person screened and per carrier found; the value above starts "
    "after sequencing, so the test cost is sunk")


_BENNETTE = dict(setting="US, payer perspective", horizon="lifetime",
                 discount=0.03, currency="USD", price_year=2013,
                 stage=STAGE_RETURN, per="carrier identified")
_UKNSC = dict(setting="UK, NHS perspective (costs converted to USD at the "
                      "2022 rate; not a US adaptation)",
              horizon="lifetime", discount=0.035, currency="GBP",
              price_year=2022, stage=STAGE_ACTING,
              per="man with a known BRCA2 variant")
_ENGINE_LYNCH = dict(setting="US, health-care sector perspective (Medicare-based "
                             "costs); engine lifetime model from published inputs",
                     horizon="lifetime, to 80", discount=0.03,
                     currency="USD", price_year=2019, stage=STAGE_RETURN,
                     per="carrier identified")
_WRIGHT = dict(setting="US", horizon=None, discount=0.03,
               currency="USD", price_year=2020, stage=STAGE_ACTING,
               per="carrier identified")

MODEL_CONTEXT: dict[str, dict] = {
    "carrier_lynch_b45": _ctx(
        "generally healthy adults given an incidental finding from sequencing "
        "for an unrelated indication (Table 2, identified at 45; penetrance "
        "mainly from selected high-risk populations); applied here to a "
        "genome-first MLH1/MSH2 finding",
        "return of the finding, then guideline management",
        "the finding not returned", **_BENNETTE),
    "carrier_hboc_b45": _ctx(
        "generally healthy women given an incidental finding from sequencing "
        "for an unrelated indication (identified at 45); applied here to a "
        "genome-first BRCA1/2 finding",
        "return of the finding, then guideline management",
        "the finding not returned", **_BENNETTE),
    "carrier_mh_b45": _ctx(
        "a malignant-hyperthermia-susceptible context (see the conditional "
        "ledger)", "return of the finding, then non-triggering anesthesia",
        "the finding not returned", **_BENNETTE),
    "carrier_hcm_b45": _ctx(
        "the source's cardiomyopathy context", "return of the finding, then "
        "surveillance", "the finding not returned", **_BENNETTE),
    "carrier_arvc_b45": _ctx(
        "the source's cardiomyopathy context", "return of the finding, then "
        "surveillance", "the finding not returned", **_BENNETTE),
    "carrier_lqt_b45": _ctx(
        "the source's long-QT context", "return of the finding, then "
        "beta-blocker", "the finding not returned", **_BENNETTE),
    "carrier_lynch": _ctx(
        "US adults in population genomic screening (four Lynch genes "
        "pooled; applied to MLH1 and MSH2)",
        "colonoscopy surveillance after identification",
        "family history-based testing alone (the status quo)", "US, health-care sector perspective", "lifetime",
        0.03, "USD", 2021,
        STAGE_ACTING, "carrier in the source population (per person screened, divided "
        "by carrier prevalence; the source's $200 test excluded as sunk)",
        LYNCH_SCREENING_ESTIMAND),
    "carrier_hboc": _ctx(
        "US adults in population genomic screening (HBOC gene mix)",
        "risk-reducing surgery and surveillance after identification",
        "no genomic screening", "US, health-care sector perspective", "lifetime", 0.03, "USD", 2019,
        STAGE_ACTING, "carrier in the source population (per person screened, divided "
        "by carrier prevalence; the source's test excluded as sunk)"),
    "carrier_fh": _ctx(
        "US adults in population genomic screening for familial "
        "hypercholesterolemia", "statin treatment after identification",
        "no genomic screening", "US, health-care sector perspective", "lifetime", 0.03, "USD", 2021,
        STAGE_ACTING, "carrier in the source population (per person screened, divided "
        "by carrier prevalence; the source's $200 test excluded as sunk)"),
    "carrier_hh_male": _ctx(
        "men with HFE C282Y homozygosity (de Graaff's model with its untreated morbidity calibrated to the Melbourne cohort, "
        "restated per homozygote identified)",
        "iron studies and venesection after identification",
        "today's care: no diagnosis after the source's age 30 (an assumption)",
        "Australia, government perspective", "lifetime", 0.03, None, 2015,
        STAGE_SCREENING, "homozygote identified"),
    "carrier_hh_male_degraaff": _ctx(
        "men with HFE C282Y homozygosity (the source's screening program, restated per homozygote identified)",
        "iron studies and venesection after identification",
        "today's care: no diagnosis after the source's age 30 (an assumption)",
        "Australia, government perspective", "lifetime", 0.05, None, 2015,
        STAGE_SCREENING, "homozygote identified"),
    "carrier_msh6_gyn": _ctx(
        "women with an MSH6 variant", "hysterectomy with salpingectomy at "
        "40, oophorectomy at 50", "no intervention", **_WRIGHT),
    "carrier_pms2_gyn": _ctx(
        "women with a PMS2 variant", "hysterectomy with "
        "salpingo-oophorectomy at 50", "no intervention", **_WRIGHT),
    "carrier_xl_alport_early_raas": _ctx(
        "males with a hemizygous COL4A5 pathogenic variant identified before "
        "kidney failure (a model assembled from published components)",
        "RAAS blockade from the hematuria / microalbuminuria stage",
        "RAAS blockade from the proteinuria stage (usual care)",
        "US costs (USRDS), adult utilities (Wyld 2012)", "lifetime", 0.03,
        "USD", 2022, STAGE_ACTING, "male identified pre-failure"),
    "carrier_palb2_surveillance": _ctx(
        "women with a PALB2 variant",
        "annual MRI from 30 plus mammography from 40",
        "annual mammography 40-74 (the source's comparator, more intensive than average-risk screening)",
        "US (CISNET outcomes, US costs; built here from published components)",
        None, None, "USD", 2019, STAGE_ACTING, "carrier identified"),
}
#: the interval of each gene's optimal protocol (econ.lynch_surveillance.OPTIMAL, from Kastrinos 2021's comparison of schedules)
_LYNCH_INTERVAL = {"mlh1": 1, "msh2": 2, "msh6": 3, "pms2": 3}
for _g in ("mlh1", "msh2", "pms2", "msh6"):
    for _s in ("male", "female"):
        MODEL_CONTEXT[f"carrier_lynch_{_g}_{_s}"] = _ctx(
            f"a {'man' if _s == 'male' else 'woman'} with a "
            f"{_g.upper()} finding made by screening", f"colonoscopy every {_LYNCH_INTERVAL[_g]} years to 75",
            "no surveillance", **_ENGINE_LYNCH,
            # MLH1 and MSH2 are the genes Guzauskas 2022's screening result is applied to: its answer to the other question (is buying
            # the test worth it) travels beside the post-sequencing value, never netted or added (project, 2026-09-28)
            other_estimand=LYNCH_SCREENING_ESTIMAND if _g in ("mlh1", "msh2") else "")

_PGX = dict(stage=STAGE_RETURN, per="carrier for whom the decision arises")
MODEL_CONTEXT.update({
    "clopidogrel": _ctx(
        "patients with acute coronary syndrome undergoing PCI (Limdi 2020); "
        "per carrier: the per-patient value over the 32% who carry a "
        "loss-of-function allele",
        "genotype-guided escalation", "universal clopidogrel", "US", None,
        None, "USD", 2016, **_PGX),
    "clopidogrel_stroke": _ctx(
        "minor ischemic stroke or TIA on dual antiplatelet therapy "
        "(CHANCE-2; US utilities and costs, POINT CEA)",
        "ticagrelor-aspirin for loss-of-function carriers",
        "clopidogrel-aspirin", "US costs, Chinese trial effect", None, None,
        "USD", 2023, **_PGX),
    "warfarin": _ctx("patients starting warfarin (Meckley 2010 US policy "
                     "model)", "genotype-guided dosing", "standard dosing",
                     "US", None, None, "USD", 2007, **_PGX),
    "abacavir": _ctx("patients starting abacavir (Schackman 2008)",
                     "HLA-B*57:01 testing before abacavir",
                     "no testing", "US", None, None, "USD", 2006, **_PGX),
    "irinotecan": _ctx("patients receiving irinotecan (Butzke 2016)",
                       "UGT1A1-guided dosing", "standard dosing",
                       "Germany, payer perspective", None, None, "EUR",
                       None, **_PGX),
    "allopurinol": _ctx("patients starting allopurinol (Jutkowitz 2017)",
                        "HLA-B*58:01-guided avoidance (febuxostat)",
                        "allopurinol without testing", "US", None, None,
                        "USD", 2016, **_PGX),
    "dpyd": _ctx("stage III colon cancer (Brooks 2022)",
                 "DPYD-guided fluoropyrimidine dosing", "standard dosing",
                 "US", "5 years", None, "USD", 2020, **_PGX),
    "dpyd_breast": _ctx("women newly diagnosed with metastatic breast cancer "
                        "on capecitabine (Chiddarwar 2026)",
                        "DPYD-guided capecitabine dosing", "standard dosing",
                        "US", "lifetime", None, "USD", 2024, **_PGX),
    "isoniazid": _ctx("tuberculosis treatment (Rens 2020)",
                      "NAT2-guided dosing", "standard dosing",
                      "Brazil (2018 US$)", None, None, "USD", 2018, **_PGX),
    "carbamazepine_b1502": _ctx(
        "carbamazepine users (Chung 2011; Hsu 2016)",
        "HLA-B*15:02 screening before carbamazepine", "no screening",
        "Taiwan (effect), US (cost)", None, None, "USD", None, **_PGX),
    "antidepressant_selection": _ctx(
        "major depressive disorder (Skokou 2024, PREPARE psychiatry arm)",
        "pharmacogenomic-guided antidepressant selection",
        "usual prescribing", "Greece (trial); cost reduction not counted",
        None, None, None, None, **_PGX),
    "antidepressant_long_horizon": _ctx(
        "moderate-severe depression (Ghanbarian 2023, British Columbia)",
        "pharmacogenomic-guided antidepressant selection",
        "usual prescribing", "Canada (British Columbia)", "20 years", 0.015,
        None, None, **_PGX),
    "ryr1_anesthesia": _ctx(
        "an RYR1/CACNA1S carrier found by screening, facing future "
        "general anesthetics", "non-triggering anesthesia after the "
        "finding is returned", "the finding not returned (triggering "
        "agents possible)", "US; engine chain from published inputs",
        "remaining lifetime", 0.03, "USD", 2013, STAGE_RETURN,
        "carrier identified"),
})
_NULL = dict(setting=None, horizon=None, discount=None, currency=None,
             price_year=None, stage=STAGE_RETURN,
             per="person for whom the decision arises")
for _k, (_p, _i, _c) in {
        "tacrolimus": ("kidney transplant recipients (the trial: low immunological risk, living donors)",
                       "CYP3A5-guided tacrolimus dosing", "standard dosing"),
        "naltrexone": ("alcohol use disorder", "OPRM1-guided naltrexone",
                       "naltrexone regardless of genotype"),
        "statin_slco1b1": ("statin users (I-PICC)",
                           "SLCO1B1-guided statin prescribing",
                           "usual prescribing"),
        "thiopurine": ("thiopurine users (TOPIC)",
                       "TPMT-guided dosing", "standard dosing"),
        "opioid_analgesia": ("adults with acute or chronic pain",
                             "CYP2D6-guided opioid selection",
                             "usual analgesia"),
        "wellness_vitamin_d": ("adults (VITAL)", "vitamin D3 "
                               "supplementation", "placebo"),
        "wellness_b12": ("older adults", "vitamin B12 supplementation",
                         "placebo")}.items():
    MODEL_CONTEXT[_k] = _ctx(_p, _i, _c, **_NULL)

MODEL_CONTEXT["hboc_relatives_cascade"] = _ctx(
    "first-degree female relatives of a BRCA1/2 carrier (the source: US women "
    "screened at 30 or 45, eight HBOC genes pooled)",
    "cascade testing of relatives, then risk-reducing surgery and surveillance "
    "for the carriers found",
    "no cascade testing (the source's scenario without it)",
    "US, health care sector perspective", "lifetime", 0.03, "USD", 2019,
    STAGE_SCREENING, "person screened, divided by carrier prevalence")


#: THE AGE A VALUE IS SUPPORTED FOR, as each source states it (project,
#: 2026-09-27): "results eligible under available donor context" must say
#: which ages the evidence covers, rather than implying age independence.
#: Transcribed from each model's note and inputs; where a source states no
#: restriction, the row says so.
AGE_RESTRICTION: dict[str, str] = {
    "hboc_relatives_cascade": ("valued at the source's index age nearest the "
                               "person's (30 or 45), its scenario without "
                               "cascade testing"),
    "carrier_lynch_b45": "valued for identification at 45 (the source's Table 2 row)",
    "carrier_hboc_b45": "valued for identification at 45 (the source's row)",
    "carrier_mh_b45": "valued for identification at 45 (the source's row)",
    "carrier_hcm_b45": "valued for identification at 45 (the source's row)",
    "carrier_arvc_b45": "valued for identification at 45 (the source's row)",
    "carrier_lqt_b45": "valued for identification at 45 (the source's row)",
    "carrier_lynch": ("valued at the source's screening age of 30 (its "
                      "scenario without cascade testing)"),
    "carrier_hboc": "printed for women screened at 30 and 45",
    "carrier_fh": ("printed by the source at ages 20 and 35 only; interpolated between "
                   "them; no value at older ages"),
    "carrier_hh_male": ("men: no age is a printed result; every age is this engine's run of the source's model with its untreated "
                        "morbidity calibrated to the Melbourne cohort"),
    "carrier_hh_male_degraaff": "men: the source reports age 30; other ages are this engine's run of the source's parameters",
    "carrier_msh6_gyn": "the source's strategy: surgery at 40 and 50",
    "carrier_pms2_gyn": "the source's strategy: surgery at 50",
    "carrier_palb2_surveillance": "MRI from 30, mammography from 40",
    "carrier_xl_alport_early_raas": ("children (0-17), kidney function assumed "
                                     "not yet failed; no value for adults"),
    "ryr1_anesthesia": ("anesthetics counted from the person's age over the "
                         "remaining lifetime"),
    "wellness_vitamin_d": ("the trial (VITAL) enrolled men 50 and older and "
                           "women 55 and older; not shown at younger ages"),
    "wellness_b12": "the trial enrolled older adults",
}
for _g in ("mlh1", "msh2", "pms2", "msh6"):
    for _s in ("male", "female"):
        AGE_RESTRICTION[f"carrier_lynch_{_g}_{_s}"] = (
            "from identification at the person's age: surveillance to 75, "
            "benefit counted to 80")



def age_restriction(row: dict) -> str:
    """The ages a row's evidence covers, as its source states them."""
    d = str(row.get("decision") or row.get("decision_base") or "")
    if d in AGE_RESTRICTION:
        return AGE_RESTRICTION[d]
    base = str(row.get("decision_base") or d)
    if d.startswith("carrier_brca2_prostate_"):
        return "the source's screening schedule for men with a known BRCA2 variant"
    try:
        from econ.totals.modeled_total import DECISIONS
        dec = DECISIONS.get(base)
    except ImportError:
        dec = None
    if dec is not None and getattr(dec, "exposure_ages", None):
        lo, hi = dec.exposure_ages
        return f"the chance it arises was measured in insured adults {lo:g}-{hi:g}"
    if dec is not None and getattr(dec, "exposure_at", None):
        return "the chance it arises is taken from the source's age bands"
    return "no age restriction stated by the source"


def context(row: dict) -> dict | None:
    """The source context of one row, by its decision, or None."""
    d = str(row.get("decision") or "")
    if d in MODEL_CONTEXT:
        return dict(MODEL_CONTEXT[d], age_restriction=age_restriction(row))
    if d.startswith("carrier_brca2_pancreas_"):
        return dict(_ctx("men with a known BRCA2 variant, free of diagnosed "
                         "cancer (the source's cohort starts at 40)",
                         str(row.get("strategy") or "pancreatic surveillance"),
                         "no screening", "US, health care sector perspective",
                         "lifetime", 0.03, "USD", 2019,
                         "returning an already generated result", "man"),
                    age_restriction=("the source's cohort starts at 40; restated "
                                     "to the person's age below 50, before any "
                                     "strategy starts"))
    if d.startswith("carrier_brca2_prostate_"):
        return dict(_ctx("men with a known BRCA2 variant",
                         str(row.get("strategy") or "prostate screening"),
                         "no screening", **_UKNSC),
                    age_restriction=age_restriction(row))
    base = row.get("decision_base")
    if base and base in MODEL_CONTEXT:
        return dict(MODEL_CONTEXT[base], age_restriction=age_restriction(row))
    return None


def annotate(mt: dict, lifetime_bases=frozenset(), carrier_keys=None) -> None:
    """Attach identity and source context to every row of a modeled total,
    in place, by the role the producer gave it."""
    for key, role in (("decisions", "PRIMARY"),
                      ("alternatives", "BENCHMARK_ALTERNATE"),
                      ("conditional", "NON_AGGREGATABLE"),
                      ("other_beneficiaries", "NON_AGGREGATABLE")):
        for r in mt.get(key) or ():
            r["identity"] = identity(r, role, lifetime_bases, carrier_keys)
            r["model_context"] = context(r) or (
                context({"decision": str(r.get("key") or "")[:-len("_cascade")]})
                if str(r.get("key") or "").endswith("_cascade") else None)
