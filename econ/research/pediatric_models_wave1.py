# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Rare-disease wave 1 (2026-10-12): seven researched models ported from the author drafts in docs/research/pediatric/wave1/.

HFI (ped050), Stickler (ped022), PCD (ped023), NF2 (ped068), Gaucher (ped081), Alagille (ped095) and NF1 (ped008).

WHY A SEPARATE MODULE, REGISTERED LAST. econ/research/pediatric_models.py imports this module near its end and calls `register` with
itself, after every existing pass (`_apply_gap_closure`, `_repair_ranges`, `_stamp_price_years`, `_revise_round2`, `_revise_round3`)
has run. Those passes edit models by name and would otherwise reset the authors' ranges (round 2 sets the result-turnaround ranges to
3-45 days), re-stamp price years and re-tier parameters. `register` writes the models into pediatric_models.MODELS / YIELD / RANGES /
PSA_RANGES / SLOT_META / PRICE_YEARS / PRICE_YEAR_UNSTATED / BY_GENE / HOUSEHOLD / RESULT_DAY_PARAM / SCENARIOS, once. The helpers
come from econ/research/pediatric_models_base.py, never from pediatric_models, so the two form no import cycle: imported alone, this
module holds the tables as ported, and pediatric_models's research passes edit them in place when it is imported.

The model functions, parameters, tiers, bases, ranges, yields and price years are the authors' own and are copied verbatim (the
author's base case, run unrestated, is reproduced to the printed digits: tests/unit/test_pediatric_wave1_2026_10_12.py). What the
port changes, and nothing else: function and dict names are made unique, the repo's `_P`, `annuity`, `R` and `_disc` replace the
drafts' identical local copies (Gaucher keeps its own `annuity`, which returns 0 when years <= start), HFI's household cost is
carried inside the cost the repo's `split()` expects, and Stickler's two eye-risk classes are one model with gene-suffixed rows (the
hht / gorlin by-gene precedent).

VERDICTS (independent reviews, project round-3 rule): a labeled assumption that drives the result is kept; a logic error that credits
unearned benefit, or a base case that rests on assumptions alone, takes the row out of the engine as `modelled_not_wired` with its
reason; the output is kept as research. See data/pediatric_registry/README.md, "Rare-disease wave 1 (2026-10-12)".
"""
from __future__ import annotations
# Restructure Phase 5: `econ.pediatric_models_wave1` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.pediatric_models_wave1"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "pediatric_models_wave1", _sys.modules[__name__])

import math
import sys

from econ.research.pediatric_models_base import LAMBDA, R, _P, _disc, annuity, nmb  # noqa: F401  (the repo's own helpers)


# ── ped050 hereditary fructose intolerance (ALDOB, AR) ────────────────────────────────────────────────────────────────
def _hfi_g(p, k):
    return p[k]["value"]


def _hfi_shares(p):
    """Share of PRESENTING children (those who would be diagnosed after symptoms under usual care) whose first harmful exposure falls
    AFTER the screen result (full benefit), and the credited share overall. Exposure of the 'first 6 weeks' group is taken as uniform
    on (0, a_win); the rest are exposed at weaning, after any plausible result."""
    a_s, a_win, e6, ce = _hfi_g(p, "a_screen"), _hfi_g(p, "a_win"), _hfi_g(p, "e_first6w"), _hfi_g(p, "credit_early")
    after = max(0.0, (a_win - a_s) / a_win)
    full = (1.0 - e6) + e6 * after
    credited = full + e6 * (1.0 - after) * ce
    return full, credited


def _hfi_undiagnosed_at_result(p):
    """Share of PRESENTING children still undiagnosed when the result arrives (2026-10-18). A crisis is avoidable only if it would come
    after the result (`credited`), but the symptomatic years until the usual diagnosis, the diagnostic odyssey and the follow-up are the
    result's for every presenting child not already diagnosed by then -- including one exposed before the result whose symptoms are mild.
    Only a child whose severe crisis came before the result is diagnosed at that crisis in both arms. WAS: `credited` scaled all of them,
    so an early-exposed child's later symptomatic years were credited nothing."""
    if _hfi_g(p, "credit_split") < 0.5:
        return _hfi_shares(p)[1]          # the drafted structure: one credit share for everything
    a_s, a_win, e6 = _hfi_g(p, "a_screen"), _hfi_g(p, "a_win"), _hfi_g(p, "e_first6w")
    before = e6 * (1.0 - max(0.0, (a_win - a_s) / a_win))
    return 1.0 - before * _hfi_g(p, "p_sev")


def _hfi_payer_model(p):
    v = lambda k: _hfi_g(p, k)
    r = v("disc")
    ann = lambda y, st=0.0: annuity(y, st, r)
    L = v("life_exp")
    full, credited = _hfi_shares(p)
    undx = _hfi_undiagnosed_at_result(p)
    a_on, a_dx = v("a_wean"), v("a_dx")
    # years of symptomatic, undiagnosed life between first weaning exposure and the usual-care diagnosis (PV at birth)
    d_pv = max(ann(a_dx) - ann(a_on), 0.0) if a_dx > a_on else 0.0
    q_die = v("u_life") * (ann(L) - ann(v("a_death")))
    sev_loss = v("p_sev") * ((1.0 - v("cfr_sev")) * v("q_sev") + v("cfr_sev") * q_die)
    gain_present = credited * sev_loss + undx * d_pv * (v("u_symp") - v("u_diet"))
    # the rotavirus vaccine channel (2026-10-18): both US vaccines contain about 1 g of sucrose a dose and the first dose comes at 6 weeks or
    # later, after the result, so a crisis it would trigger in an undiagnosed child is avoidable; unmeasured, so 0 at base
    rv = undx * v("p_rv_crisis")
    gain_present += rv * ((1.0 - v("cfr_sev")) * v("q_sev") + v("cfr_sev") * q_die)
    loss_np = v("w_np") * v("u_diet") * (ann(L) - ann(v("a_screen")))
    m = v("p_present")
    qaly_true = m * gain_present - (1.0 - m) * loss_np + (1.0 - m) * v("b_np")
    qaly = v("p_true") * qaly_true - v("anx_qaly")
    # payer cost
    follow_pres = m * undx * v("c_follow_year") * max(ann(a_dx) - ann(v("a_screen")), 0.0)
    follow_np = (1.0 - m) * v("c_follow_year") * (ann(v("a_screen") + v("follow_years_np")) - ann(v("a_screen")))
    offset = m * (credited * v("p_sev") * v("c_crisis") * (1 + r) ** (-a_on) + undx * v("c_odyssey") * (1 + r) ** (-a_dx)
                  + rv * v("c_crisis") * (1 + r) ** (-v("a_rv")))
    cost = v("c_confirm") + v("c_counsel") + v("p_true") * (follow_pres + follow_np - offset)
    return qaly, cost


def hfi_implied_p_die(p):
    """Death before diagnosis among PRESENTING children = p_sev x cfr_sev (not a free parameter any more)."""
    return _hfi_g(p, "p_sev") * _hfi_g(p, "cfr_sev")


def hfi_genotype_death_share(p):
    """Share of ALL biallelic children who die before diagnosis = p_present x p_sev x cfr_sev (the quantity the gnomAD depletion bound limits)."""
    return _hfi_g(p, "p_present") * hfi_implied_p_die(p)


HFI_GNOMAD_DEPLETION_UPPER_95 = 0.374


def _hfi_household(p):
    """Cost the household bears (special foods, vitamin C and folate), PV at birth, same incremental diet-years as the payer follow-up."""
    v = lambda k: _hfi_g(p, k)
    r = v("disc")
    ann = lambda y, st=0.0: annuity(y, st, r)
    full, credited = _hfi_shares(p)
    m = v("p_present")
    L = v("life_exp")
    pres = m * _hfi_undiagnosed_at_result(p) * v("hh_diet_year") * max(ann(v("a_dx")) - ann(v("a_screen")), 0.0)
    npres = (1.0 - m) * v("w_np") * v("hh_diet_year") * (ann(L) - ann(v("a_screen")))
    return v("p_true") * (pres + npres)


HFI_BASE = {
    'disc': _P(0.03, 'assumption', '3% discounting to birth, set by the brief; the same rate as every model in econ/pediatric_models.py'),
    'life_exp': _P(78.4, 'published', 'US life expectancy at birth 78.4 years in 2023 (PMID 41661677, abstract read); used for the QALYs of a death and for the lifelong diet burden'),
    'a_screen': _P(34.0 / 365.25, 'proxy_published', 'age in years at which a genomic newborn screen result reaches the family: registry-wide US value 34 days (consent-to-report mean 32.5 days plus about 1.5 days, GUARDIAN, New York City, PMID 39446378; the turnaround is not in the abstract and is taken from the repo convention); the 13-day BabyScreen+ turnaround (PMID 41068466) is the rapid scenario'),
    'a_win': _P(0.115, 'derived', 'width of the early-exposure window: 11 of 20 hospitalized symptomatic infants first ingested fructose within the first 6 weeks of life (6 weeks = 0.115 years), Swiss series 1978 (PMID 738900, abstract); exposure inside the window is taken as uniform'),
    'e_first6w': _P(0.55, 'proxy_published', 'share of symptomatic infants first exposed within 6 weeks of birth: 11 of 20 (PMID 738900, Baerlocher 1978, abstract); a 1970s Swiss hospital series with sugared formulas in use and selected for symptoms; modern US neonatal cases exist (PMID 29510902 four neonates with acute liver failure on fructogenic formula; PMID 37207065 a 17-day-old on routine over-the-counter formula) but have no denominator'),
    'credit_split': _P(0.0, 'assumption', 'STRUCTURAL SWITCH, not evidence: 0 = the drafted structure (one credit share for crises, symptomatic years, odyssey, follow-up and household diet), 1 = the 2026-10-18 split (crises credited only after the result, the rest for every child undiagnosed at the result). The base is set to 1 in the 2026-10-18 batch, so the authors\' run can still be reproduced'),
    'p_rv_crisis': _P(0.0, 'assumption', 'probability that a rotavirus vaccine dose triggers a severe crisis in an undiagnosed presenting HFI infant. Both US vaccines list sucrose (RotaTeq: Each vaccine dose contains sucrose; Rotarix: sucrose, DailyMed labels read 2026-10-18 [web:dailymed-rotavirus]), about 1,080 and 1,073 mg a dose in the EU product information, whose leaflets say patients with hereditary fructose intolerance should not take them; neither US label mentions HFI. Searched 2026-10-18: no case report or series of an HFI crisis after a rotavirus dose. Unmeasured, so 0 at base; the range lets it run'),
    'a_rv': _P(2.0 / 12.0, 'published', 'age at the first rotavirus dose, 2 months on the US schedule (RotaTeq 6-12 weeks, Rotarix from 6 weeks, DailyMed labels [web:dailymed-rotavirus]); after the 34-day result'),
    'credit_early': _P(0.0, 'assumption', 'share of the pre-diagnosis harm still avoided for infants whose first exposure came BEFORE the result: zero at base, because the benefit window closes before the result arrives (brief rule); an upper range lets the result shorten the delay to usual-care diagnosis'),
    'a_wean': _P(0.5, 'derived', 'first symptoms at about 6 months of life, when fructose-containing foods are introduced (PMID 41829941, full text); 4 to 6 months typical (PMID 42206297)'),
    'a_dx': _P(2.5, 'published', 'mean age at diagnosis 2.5 +/- 3.6 years in 48 children with HFI followed in Naples, Italy (PMID 31591370, Di Dato 2019, full text); median 1.1 years, 51% diagnosed after age 1 and 17% at 5 years or later in the 41 patients whose per-patient table rows I read (derived, own arithmetic); includes a few diagnosed by family screening'),
    'p_present': _P(0.5, 'assumption', 'share of reported biallelic children who would present with symptoms in childhood and be diagnosed under usual care; the rest self-restrict (sweet aversion) and are never diagnosed or diagnosed late. NOBODY measured it: no genotype-first study of ALDOB; qualitative only (PMID 37701328 says the number of undiagnosed patients can be substantial; PMID 32709737 HFI likely underdiagnosed); in gnomAD v4, homozygotes for all ClinVar P/LP ALDOB variants occur at 19 observed versus 18.28 expected (own calculation), which bounds the genotype-level loss before adulthood at 37% (95%) and says nothing tighter'),
    'p_sev': _P(0.05, 'assumption', 'probability that a presenting child has a severe crisis (intensive care or acute liver failure) before diagnosis. NOT measurable from the open statistics (see notes.md): 15 of 20 hospitalized symptomatic infants had a severe or lethal course in Switzerland 1978 (PMID 738900, hospital-selected, a historic upper anchor); 0 of 48 Italian children had liver failure at any evaluation including diagnosis and none was hospitalized for severe symptoms during follow-up (PMID 31591370; survivors with at least 4 years of data, exact 95% upper limit 7.4%, so it cannot count deaths or severe cases that never reached follow-up); one of nine Turkish children had hypoglycemic syncope (PMID 42164825)'),
    'q_sev': _P(0.1, 'assumption', 'QALYs lost by a survivor of a severe infant crisis (intensive care, acute liver failure, recovery with diet); no HFI utility found; dietary treatment normalized liver function in the case reports (PMID 37207065, PMID 35398868) so lasting loss is treated as small'),
    'cfr_sev': _P(4.0 / 15.0, 'proxy_published', 'case fatality among severe crises: 4 deaths of the 15 children with a severe or lethal course (11 severe, 4 lethal, 5 mild of 20 hospitalized symptomatic infants), Switzerland 1978 (PMID 738900, abstract); exact binomial 95% interval 0.078 to 0.551. ERA-TRANSFER: a 1970s hospital series before current intensive care and before HFI was routinely suspected in infant liver failure, so a modern rate is probably lower (modern case reports of severe crises all survived, 3 of 3, which is reporting-biased: PMID 37207065, PMID 35398868, PMID 36028839). The only open series with deaths in its denominator; the p_die of earlier drafts is now p_sev x cfr_sev'),
    'a_death': _P(0.5, 'assumption', 'age in years at a pre-diagnosis death (weaning-onset crisis); the one lethal course described in a neonate died on day 28 (family history, PMID 36052111, secondary text)'),
    'u_life': _P(0.9, 'assumption', 'average utility of a surviving year, used only to value a death avoided; no HFI-specific value; adults with HFI on diet reported no restriction in health-related quality of life except vitality and general mental health (PMID 37757598, abstract, SF-36, n=19)'),
    'u_symp': _P(0.05, 'assumption', 'utility loss per year of undiagnosed symptomatic HFI (vomiting, abdominal pain, aversion to food, poor growth); 19 of 41 Italian children had sweet aversion as the only recorded symptom (PMID 31591370 table); no preference-based value found'),
    'u_diet': _P(0.01, 'assumption', 'utility loss per year on the fructose, sucrose and sorbitol free diet; adults with HFI reported less diet difficulty than adults with PKU and a good quality of life with lower vitality and mental-health scores (PMID 37757598, abstract); 55% of Spanish patients reported no problem in any quality-of-life dimension (PMID 31399332, abstract)'),
    'w_np': _P(0.5, 'assumption', 'share of the diet burden borne by a child who would have been undiagnosed but self-avoids anyway: a labeled diagnosis adds formal restriction, label reading and anxiety, but the food aversion exists without it'),
    'b_np': _P(0.0, 'assumption', 'QALYs per never-presenting child from avoiding adult iatrogenic or hidden exposure (intravenous fructose or sorbitol, sorbitol medicines); organ failure or death after sorbitol or fructose infusion in undiagnosed HFI is reported only as cases (PMID 3116878, PMID 3378502, PMID 8259868) with no rate; zero at base, range above zero'),
    'follow_years_np': _P(18.0, 'assumption', 'years of metabolic or dietitian follow-up a never-presenting screen-detected child receives (pediatric follow-up only)'),
    'p_true': _P(0.95, 'assumption', 'share of reported biallelic P/LP results that are true HFI after parental phasing: HFI alleles are well characterized, but a missense allele with residual activity (A338V) or two variants in cis would not be disease; no published false-positive rate for genomic calls of ALDOB'),
    'anx_qaly': _P(0.005, 'assumption', 'one-off QALY loss from a positive result (parental anxiety, extra visits); the value used in the other researched models (no HFI-specific measurement)'),
    'c_confirm': _P(555.6, 'assumption', 'price NOT read by me: 3 x CPT 81403 known familial variant analysis at $185.20 (child sample plus two parents), the CY2026 Medicare CLFS rate as recorded in the repo dossiers ped092 and ped086 (repo-recorded, not re-read; the brief forbids downloading CMS files). ALDOB full-gene sequencing is billed as unlisted CPT 81479 (Cincinnati Children\'s and Boston University laboratory pages), which has no national CLFS rate, so it is not priced', price_year=2026),
    'c_counsel': _P(300.0, 'assumption', 'genetic counseling and metabolic or dietitian visit after a positive result; same assumed value as the OTC deficiency model, no published unit cost'),
    'c_follow_year': _P(400.0, 'assumption', 'one metabolic or dietitian review per year with basic laboratory tests; same assumed value as the OTC deficiency model'),
    'c_crisis': _P(55000.0, 'assumption', 'cost of a severe infant admission, anchored on HCUP statistical brief 163 newborn stay of 31 days $55,000 (2011) as recorded in the repo OTC model (repo-recorded, not re-opened by me); upper anchor median pediatric liver transplant hospital cost $150,836 (PMID 38535617, abstract read; price year not stated)', price_year=2011),
    'c_odyssey': _P(5000.0, 'assumption', 'diagnostic work-up avoided by an early genotype-led diagnosis (liver imaging, metabolic and infectious work-up, specialist visits); no published cost for HFI; Baerlocher 1978 lists the differential diagnoses considered (PMID 738900)'),
    'hh_diet_year': _P(300.0, 'assumption', 'household cost per year of the diet beyond ordinary food: vitamin C and folic acid (69% and 50% of Spanish patients supplemented, PMID 35854131) and special products; no US price found; goes in household(), not in the payer cost'),
    'assay_sensitivity': _P(0.865, 'derived', 'probability that short-variant genome reading returns a biallelic ClinVar P/LP ALDOB genotype in a true HFI child = 0.93 squared; allele-level 0.93 = 1 minus about 3.8% copy-number alleles (4 of 36 alleles with a 6.4 kb deletion in Italy, PMID 23430936; 1 of about 96 alleles with a c.1_624del, PMID 31591370) minus about 3% not resolved by sequencing (PMID 18541450). Informational: scales program yield, not per-result value'),
    'uptake': _P(0.72, 'proxy_published', '72.0% (4000 of 5555) consented to genomic newborn screening in GUARDIAN (PMID 39446378). Informational: not inside the per-result function'),
}


HFI_RANGES = [
    ('a_screen', 3.0 / 365.25, 45.0 / 365.25), ('a_win', 0.08, 0.2), ('e_first6w', 0.05, 0.7), ('credit_early', 0.0, 0.5), ('p_rv_crisis', 0.0, 0.1),
    ('a_wean', 0.33, 0.6), ('a_dx', 0.7, 6.0), ('p_present', 0.1, 0.9), ('p_sev', 0.0, 0.75), ('q_sev', 0.01, 1.0),
    ('cfr_sev', 0.0, 0.551), ('a_death', 0.1, 3.0), ('u_life', 0.8, 0.95), ('u_symp', 0.0, 0.25), ('u_diet', 0.0, 0.05),
    ('w_np', 0.0, 1.0), ('b_np', 0.0, 0.05), ('follow_years_np', 5.0, 60.0), ('p_true', 0.8, 1.0), ('anx_qaly', 0.0, 0.03),
    ('c_confirm', 400.0, 1500.0), ('c_counsel', 0.0, 1000.0), ('c_follow_year', 100.0, 1500.0), ('c_crisis', 13400.0, 150836.0),
    ('c_odyssey', 0.0, 30000.0), ('hh_diet_year', 0.0, 1500.0), ('life_exp', 70.0, 85.0),
    ('assay_sensitivity', 0.72, 0.94), ('uptake', 0.5, 0.9),
]


HFI_PSA_RANGES = [
    ('a_screen', 13.0 / 365.25, 45.0 / 365.25), ('a_win', 0.1, 0.15), ('e_first6w', 0.2, 0.6), ('credit_early', 0.0, 0.25),
    ('a_wean', 0.4, 0.55), ('a_dx', 1.0, 4.0), ('p_present', 0.25, 0.75), ('p_sev', 0.0, 0.074), ('q_sev', 0.03, 0.5),
    ('cfr_sev', 0.078, 0.4), ('a_death', 0.3, 1.5), ('u_life', 0.85, 0.93), ('u_symp', 0.01, 0.15), ('u_diet', 0.0, 0.03),
    ('w_np', 0.2, 0.8), ('b_np', 0.0, 0.02), ('follow_years_np', 10.0, 30.0), ('p_true', 0.9, 1.0), ('anx_qaly', 0.0, 0.015),
    ('c_confirm', 450.0, 1000.0), ('c_counsel', 100.0, 600.0), ('c_follow_year', 200.0, 800.0), ('c_crisis', 25000.0, 100000.0),
    ('c_odyssey', 1000.0, 15000.0), ('hh_diet_year', 100.0, 800.0), ('life_exp', 75.0, 82.0),
    ('assay_sensitivity', 0.78, 0.92), ('uptake', 0.6, 0.85),
]


HFI_YIELD = (
    2.22e-05, 7.2e-06, 4.5e-05,
    "BIRTH genotype frequency of biallelic ClinVar P/LP ALDOB genotypes (affected, autosomal recessive): numerator = infants with two P/LP alleles "
    "(137 ClinVar records classified Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic; 54 occur in gnomAD v4 with empty filters), "
    "denominator = all US live births, geography = US, weighted by 2023 US births by maternal race and Hispanic origin (CDC NCHS VSRR No. 35 Table 2: "
    "non-Hispanic White 1,783,962 to gnomAD non-Finnish European; Hispanic 943,957 plus American Indian 24,479 to Admixed American; Black 490,677 to African/African American; "
    "Asian 215,599 split half East Asian half South Asian; Pacific Islander 10,096 to East Asian; 122,558 multiple-race or unstated births left out and weights renormalized). "
    "Method: own gnomAD v4 GraphQL API calculation run 2026-10-12; per-ancestry q = sum over the 54 variants of (exome + genome allele count)/(exome + genome allele number), "
    "q^2 Hardy-Weinberg within ancestry, weighted over ancestries = 2.22e-5 = 1 in 45,000 (Asian split 25/75 or 75/25 changes it in the fourth digit). "
    "Per-ancestry biallelic frequency: Finnish 1 in 25,400; non-Finnish European 1 in 25,700; Ashkenazi 1 in 81,000; Middle Eastern 1 in 69,500; Admixed American 1 in 158,600; "
    "African 1 in 387,000; South Asian 1 in 713,000; East Asian 1 in 3.5 million by this ClinVar list (Tang 2022 estimate 1 in 504,678 for China, PMID 36028839, "
    "because the East Asian alleles are not in ClinVar P/LP). Low = 7.2e-6 = 1 in 139,000: the US/non-Finnish-European ratio 0.57 times the lower 95% limit of Santer's Central European "
    "estimate (1 in 79,000, PMID 15880727). High = 4.5e-5 = the upper limit of that estimate (1 in 12,600) times 0.57. Published European point estimates, listed apart: 1 in 26,100 Central Europe "
    "(PMID 15880727), 1 in 23,000 UK (A149P carriers 1.32%, PMID 8933337), 1 in 31,000 Poland (PMID 16406649), 1 in 23,147 non-Finnish European Bayesian (PMID 36028839), "
    "~1 in 10,000 worldwide when predicted-pathogenic rare alleles are added (PMID 34524712, abstract). The ClinVar 'Pathogenic'-only q^2 (1 in 2.2 million) is NOT used: the dominant allele p.Ala150Pro "
    "is labeled Pathogenic/Likely pathogenic, so that figure is a label artifact. Not a measured birth count; HFI genotype is not depleted in adult cohorts (19 observed versus 18.28 expected homozygotes for all ClinVar P/LP ALDOB variants in gnomAD v4; genotype-level loss bounded at 37%)."
)


HFI_SLOT_META = dict(
    population='child with a reported biallelic pathogenic/likely pathogenic ALDOB result at birth (affected, not a carrier)',
    intervention='Newborn genomic screen reporting biallelic ALDOB P/LP variants, confirmed by targeted known-variant testing of the child and both parents, followed by a fructose, sucrose and sorbitol free diet before weaning, an emergency plan (no intravenous fructose or sorbitol, sorbitol-free medicines) and metabolic or dietitian follow-up',
    comparator='Usual care: diet started after symptoms at weaning or after a neonatal reaction to sucrose-containing formula (median age at diagnosis about 1 year, mean 2.5 years in Italy); a share of affected children self-restrict and are never or only late diagnosed; the same diet is given once diagnosed',
    genes=['ALDOB'],
    require_tokens=[],
    conditional_context='',
    inheritance='AR',
    status='modelled_not_wired',
    not_wired_reason='the sign of the result turns on the unmeasured share of presenters with a severe crisis (p_sev: QALY negative below 3.0%) and on the share who ever present (p_present, break-even 0.40); the death rate before diagnosis cannot be measured at the 1-10% scale from open statistics (gnomAD depletion bound 0.374; one 1978 series); no result on published numbers',
)


HFI_PRICE_YEARS = {'c_confirm': 2026, 'c_crisis': 2011}


HFI_PRICE_YEAR_UNSTATED = ('c_counsel', 'c_follow_year', 'c_odyssey', 'hh_diet_year')


# ── ped023 primary ciliary dyskinesia (35 AR genes) ───────────────────────────────────────────────────────────────────
def pcd(p):
    v = lambda k: p[k]["value"]
    r = v("disc")
    life = v("life")
    a_s = v("a_screen")
    pv = lambda end, start=0.0: annuity(end, start, r)

    ppv, pen = v("ppv"), v("pen")
    f_e, p_l = v("f_early"), v("p_late")
    p_t = max(0.0, 1.0 - f_e - p_l)                      # typical group (diagnosed 1-7 y)
    true_manifest = ppv * pen                            # reported results that are true biallelic AND become clinical PCD
    true_nonman = ppv * (1.0 - pen)                      # true biallelic, no clinical PCD (genotype-first non-penetrance)

    # discounted years of earlier care (age screen result .. usual-care diagnosis) and discount factor at the usual diagnosis age
    L_t = pv(v("a_typ"), a_s)
    L_l = pv(v("a_late"), a_s)
    d_e, d_t, d_l = _disc(v("a_early"), r), _disc(v("a_typ"), r), _disc(v("a_late"), r)

    # ---- QALYs ---------------------------------------------------------------------------------------------------------------
    w = v("w_causal")                                    # weight on the observational contrast; range starts at 0
    fev_gain = w * (p_l * v("d_fev_late") + p_t * v("d_fev_typ"))        # expected % predicted FEV1 kept at ~10 y
    fev_end = min(life, v("fev_start") + v("fev_years"))
    q_fev = true_manifest * fev_gain * v("util_per_fev1pt") * pv(fev_end, v("fev_start"))
    q_exac = true_manifest * w * p_l * v("exac_diff") * v("q_exac") * L_l   # exacerbations avoided in the late group's undiagnosed years
    q_burden = true_manifest * (p_t * L_t + p_l * L_l) * v("treat_disutil")  # daily airway clearance started earlier
    q_nonman = true_nonman * v("p_treat_nonpen") * v("treat_disutil") * pv(v("treat_years_nonpen"))   # needless treatment of non-penetrant carriers
    q_anx = v("anx_qaly")                                # every reported result: anxiety, extra visits, false-positive resolution
    qaly = q_fev + q_exac - q_burden - q_nonman - q_anx

    # ---- costs (payer) -------------------------------------------------------------------------------------------------------
    c_confirm = v("c_new_visit") + v("c_phase_parents") + v("c_adjunct_tests")     # charged to every reported result
    # usual care also pays a specialist new visit, the adjunct tests and (p_panel_usual) a gene panel at diagnosis, for EVERY manifest child
    # including the early group, discounted to the usual diagnosis age; the screened arm pays only the phasing on top of c_confirm
    c_usual_dx = true_manifest * (f_e * d_e + p_t * d_t + p_l * d_l) * (v("c_new_visit") + v("c_adjunct_tests") + v("p_panel_usual") * v("c_panel"))
    c_year_dx = v("visits_per_year") * v("c_visit") + v("c_care_other_year")       # a year of PCD-center care
    c_care = true_manifest * (p_t * L_t + p_l * L_l) * (c_year_dx - v("c_undx_year"))   # earlier care net of what the undiagnosed child costs
    c_exac_saved = true_manifest * w * p_l * v("exac_diff") * v("c_exac") * L_l
    c_nonman = true_nonman * v("p_treat_nonpen") * c_year_dx * pv(v("treat_years_nonpen"))
    cost = c_confirm - c_usual_dx + c_care - c_exac_saved + c_nonman
    return qaly, cost


PCD_BASE = {
    'disc': _P(0.03, 'assumption', 'brief: 3% discounting to birth for QALYs and costs; the repo convention'),
    'life': _P(78.4, 'published', 'US life expectancy at birth 78.4 years in 2023 (PMID 41661677); horizon; PCD life expectancy is not established (mortality NOT_FOUND)'),
    'a_screen': _P(34.0 / 365.25, 'proxy_published', 'age in years at which a newborn genome result returns and PCD-center care can start: 34 days = consent-to-report mean 32.5 days plus about 1.5 days (GUARDIAN, New York City, PMID 39446378; the 32.5 is not in the abstract), the engine convention RESULT_DAY_US; the 13-day rapid result (PMID 41068466 via the repo) is a scenario'),
    'ppv': _P(0.95, 'assumption', 'share of reported biallelic results that are truly biallelic in trans and PCD-causal; no newborn-genome false-positive rate exists for PCD genes (NOT_FOUND); cis variants, unphased compound calls and mis-curated alleles are the loss (example in this work: DNAH9 c.308del/c.308dup and CCDC103 p.His154Pro, ClinVar P/LP at allele frequencies that the clinical gene mix (PMID 38871375) does not support, so they are held out of the yield)'),
    'pen': _P(0.9, 'assumption', 'share of true biallelic reported children who develop clinical PCD needing treatment; no genotype-first or biobank penetrance study found (NOT_FOUND); neonatal respiratory distress occurs in about 80% of early-diagnosed term infants (PMID 39269367) but that is symptom-ascertained; gnomAD v4 holds 23 individuals homozygous for ClinVar >=1-star P/LP alleles in these genes against 5.3 expected from single-variant Hardy-Weinberg, so non-penetrance or mis-classification cannot be excluded (own calculation 2026-10-12)'),
    'f_early': _P(0.10, 'derived', 'share of manifest children whose usual-care diagnosis already comes in the first year, i.e. at about the time the newborn result would arrive: registry-wide 0.42 with a laterality defect x about 0.25 diagnosed by 1.08 y (laterality-defect median 8 y, IQR 1.08-16.3, 947 genotyped individuals, PMID 38871375) = 0.10; the Gatt clinic cohort has 41 of 110 = 0.37 diagnosed under 1 y (PMID 39269367), the range top; a 35-infant series diagnosed near birth at two Canadian centers had a median diagnostic age of 34 days (PMID 42112810)'),
    'p_late': _P(0.31, 'derived', '34 of 110 patients diagnosed at age 8-14 years = 0.309 (PMID 39269367, abstract; one clinic cohort 2000-2022, diagnosis window capped at 14 y); registry-wide median age at diagnosis is 10 y, IQR 4.4-17 (PMID 38871375), which implies a larger late share, while the European under-20 median is 5.3 y (PMID 20530032), which implies a smaller one; no US-wide figure was opened'),
    'a_early': _P(0.5, 'derived', 'mean age of the early group = midpoint of the first year (diagnosis under 1 year, PMID 39269367); an infant series diagnosed near birth had a median of 34 days (PMID 42112810)'),
    'a_typ': _P(4.0, 'derived', 'mean age of the typical group = midpoint of the 1-7 year band used for that group (PMID 39269367); European median 5.3 y (PMID 20530032), mean 4.4 y in a UK clinic with neonatal distress in 37 of 55 (PMID 12162599)'),
    'a_late': _P(11.0, 'derived', 'mean age of the late group = midpoint of the 8-14 year band (PMID 39269367); registry median 10 y and mean 8.6 y (PMID 38871375, PMID 35301251)'),
    'd_fev_late': _P(13.3, 'derived', 'FEV1 % predicted at the end of the first decade: early-diagnosis group 93.5, late-diagnosis group 80.2; 93.5 - 80.2 = 13.3 points (PMID 39269367, abstract; retrospective, genotype mix differs between groups: laterality defect 64% early versus 18% late). OBSERVATIONAL; a 486-patient multinational cohort found no association of age at diagnosis with FEV1 (PMID 35301251)'),
    'd_fev_typ': _P(0.4, 'derived', 'FEV1 % predicted at the end of the first decade: early-diagnosis 93.5 versus typical-age-diagnosis 93.1; 93.5 - 93.1 = 0.4 points, no measured difference (PMID 39269367, abstract)'),
    'fev_start': _P(10.0, 'derived', 'age at which the Gatt FEV1 contrast is measured, "end of the first decade of life" (PMID 39269367); the gap is counted from this age'),
    'fev_years': _P(40.0, 'assumption', 'years the FEV1 gap is assumed to persist from age 10 (the authors report the annual rate of decline did not differ between groups once diagnosed, PMID 39269367; the mean decline is -0.07 z-scores a year, PMID 35301251); no adult data on the gap'),
    'w_causal': _P(0.5, 'assumption', 'weight on the observational age-at-diagnosis contrast as a causal effect of earlier care started at a newborn result; one observational comparison of outcomes by age at diagnosis exists (Gatt 2025) but no comparative study of screening or of earlier airway care exists (a controlled trial of care versus no care does not exist; azithromycin RCT PMID 32380069 enrolled already-diagnosed patients aged 7-50; the two airway-clearance trials compared techniques, PMID 39269762); a larger cohort finds no association (PMID 35301251), so the range starts at 0; 0.5 follows the repo precedent for observational effects (ped092 w_causal)'),
    'util_per_fev1pt': _P(0.00094, 'proxy_published', 'CF adults (not PCD): EQ-5D index 0.931 at FEV1 >=90% to 0.870 at <40%, 0.923 for 70-<90 and 0.904 for 40-<70 (PMID 27097977, full text); slope = (0.931 - 0.870) / (95 - 30) = 0.00094 per % predicted using category midpoints 95 and 30 (midpoints are mine); the gradient is nominal (P = 0.070); high 0.0044 from the CF mild-to-severe EQ-5D-3L fall of 0.74 to 0.54 over about 45-50 points (PMID 31054048 review, categories not printed there); no PCD preference-based utility exists'),
    'exac_diff': _P(1.20, 'derived', 'exacerbations per year, late-diagnosis group 1.95 versus typical-age group 0.75: difference 1.20 (PMID 39269367, abstract; definition not in the abstract). Self-reported symptom-defined exacerbations in PCD run at 3.1 per person-year with only 13% seen by a health professional (PMID 41561100), a different unit'),
    'q_exac': _P(0.003, 'assumption', 'QALY loss per exacerbation: CF EQ-5D 0.760 within a week of a hospitalized exacerbation against 0.904 beforehand and 0.84-0.86 afterwards (PMID 27097977) gives about 0.011 QALY for a hospitalized event; outpatient events about 0.0015; blended with an assumed 15% hospitalized = 0.003; not measured in PCD'),
    'treat_disutil': _P(0.029, 'proxy_published', 'utility decrement per year for an additional daily physiotherapy (airway clearance) session: -0.029 (SE 0.014), time-trade-off vignettes in 51 CF adults (PMID 42548570, full text); inhaled medicine -0.019; adult CF proxy applied to a child on parent-delivered airway clearance, and it does not net the symptom relief that airway clearance gives (no PCD value exists), so 0 is the low end and 0.058 (two daily sessions) the high end'),
    'p_treat_nonpen': _P(0.5, 'assumption', 'share of true biallelic reported children WITHOUT clinical PCD who are nonetheless put on airway clearance and PCD-center follow-up; no guideline for asymptomatic genotype-positive infants (ERS/ATS 2025 diagnostic guideline, PMID 41005984, encourages a genetic diagnosis for management but is written for symptomatic patients)'),
    'treat_years_nonpen': _P(5.0, 'assumption', 'years such a child stays on follow-up before the lack of symptoms is accepted; no source'),
    'anx_qaly': _P(0.005, 'assumption', 'one-off QALY loss per reported result from parental anxiety, extra visits and the work-up that resolves a false positive; repo precedent (ped092 anx_qaly); no PCD value exists (NOT_FOUND)'),
    'visits_per_year': _P(4.0, 'published', 'children with PCD reviewed every 3 months at a specialist service plus an annual multidisciplinary review with ENT and audiology (UK expert consensus, modified Delphi, standard 2 and 3, PMID 41561099, full text); UK practice, not US'),
    'c_visit': _P(135.61, 'published', 'CY2026 Medicare Physician Fee Schedule national non-facility allowed amount, CPT 99214 established patient, moderate (30 min) = $135.61, as recorded in the repo file docs/evidence/CMS-RATES.md section B (read there, not re-read from CMS); range 99213 $95.19 to 99215 $192.39', 2026),
    'c_new_visit': _P(236.81, 'published', 'CY2026 Medicare Physician Fee Schedule national non-facility allowed amount, CPT 99205 new patient, high (60 min) = $236.81, as recorded in docs/evidence/CMS-RATES.md section B (read there, not re-read from CMS); specialist consultation codes 99242-99245 are not payable by Medicare', 2026),
    'c_phase_parents': _P(370.40, 'published', '2 x CLFS CY2026 CPT 81403 known familial variant $185.20 = $370.40 (parental phasing), as recorded in the repo dossier docs/research/pediatric/inputs/ped092.json (CMS CLFS PUF read there; this session may not download CMS files)', 2026),
    'c_adjunct_tests': _P(500.0, 'assumption', 'US charge for the PCD-center adjunct tests after a genotype result (nasal nitric oxide at >=2 months using the tidal-breathing method, PMID 41611251, with or without high-speed video microscopy): no US price and no confirmed CPT code was found or read for nNO or HSVM, and TEM is reported under a physician-fee-schedule pathology code that is not in the repo and was not read; EU micro-costing of the three tests is EUR 15 + 0.5 h at EUR 25/h (nNO), EUR 30 + 2 h (HSVM), EUR 120 + 10 h (TEM) with capital extra, algorithm cost EUR 136-209 per referral (PMID 31196140, full text, Cyprus/EU labor rates, not USD)'),
    'c_panel': _P(2448.56, 'proxy_published', 'CY2026 CLFS payment for a multi-gene sequencing panel, CPT 81443 (expanded carrier panel) $2,448.56, as recorded in docs/evidence/CMS-RATES.md section A; a PCD gene panel is billed under unlisted CPT 81479, which is contractor-priced and not on the CLFS (same file), so this is an analogue, range 81406 single gene $282.88 (ped092) to 81425 genome $5,031.20', 2026),
    'p_panel_usual': _P(0.7, 'assumption', 'share of children diagnosed late under usual care who receive a PCD gene panel (rather than TEM or HSVM only) as part of diagnosis; genetics is a reference test in the ERS/ATS 2025 diagnostic guideline (PMID 41005984) and was found in 47-86% of referred patients (PMID 40758541, PMID 42061474)'),
    'c_care_other_year': _P(1500.0, 'assumption', 'annual PCD care other than visits: airway-clearance equipment and physiotherapy, hypertonic saline or mucolytic, sputum cultures, audiology and ENT, antibiotics for exacerbations treated at home; no US PCD cost study was found (a 2019 decision model states it found no evidence on the cost of treating diagnosed or undiagnosed PCD, PMID 31196140); 49% of infants diagnosed near birth needed tympanostomy tubes by 2 y (PMID 42112810)'),
    'c_undx_year': _P(1000.0, 'assumption', 'annual health-care cost of the same child while undiagnosed under usual care (acute visits, antibiotics, chest imaging, treatment for presumed asthma or recurrent pneumonia); no source (the same 2019 model found none); it offsets part of c_care_other_year'),
    'c_exac': _P(2000.0, 'assumption', 'US cost of one PCD exacerbation, blended outpatient and inpatient; no US PCD figure exists; references that are NOT USD and not used: AUD 30,182 mean direct cost per pediatric bronchiectasis hospitalization, 2016 AUD (PMID 32358912), USD 23,687 a year for children with bronchiectasis in the one study the review found (PMID 37423293, abstract)'),
}


PCD_RANGES = [
    ('ppv', 0.8, 1.0),
    ('pen', 0.5, 1.0),
    ('f_early', 0.05, 0.37),
    ('p_late', 0.15, 0.6),
    ('a_early', 0.1, 1.0),
    ('a_typ', 2.0, 6.0),
    ('a_late', 8.0, 16.0),
    ('d_fev_late', 0.0, 25.0),
    ('d_fev_typ', 0.0, 5.0),
    ('fev_start', 6.0, 12.0),
    ('fev_years', 10.0, 68.0),
    ('w_causal', 0.0, 1.0),
    ('util_per_fev1pt', 0.0, 0.0044),
    ('exac_diff', 0.0, 2.0),
    ('q_exac', 0.0, 0.011),
    ('treat_disutil', 0.0, 0.058),
    ('p_treat_nonpen', 0.0, 1.0),
    ('treat_years_nonpen', 1.0, 10.0),
    ('anx_qaly', 0.0, 0.02),
    ('visits_per_year', 2.0, 6.0),
    ('c_visit', 95.19, 192.39),
    ('c_new_visit', 117.57, 236.81),
    ('c_phase_parents', 185.20, 741.0),
    ('c_adjunct_tests', 100.0, 3000.0),
    ('c_panel', 282.88, 5031.20),
    ('p_panel_usual', 0.3, 1.0),
    ('c_care_other_year', 200.0, 6000.0),
    ('c_undx_year', 0.0, 5000.0),
    ('c_exac', 200.0, 8000.0),
    ('a_screen', 3.0 / 365.25, 45.0 / 365.25),
]


PCD_PSA_RANGES = [
    ('ppv', 0.9, 1.0),
    ('pen', 0.7, 1.0),
    ('f_early', 0.05, 0.25),
    ('p_late', 0.2, 0.5),
    ('a_early', 0.2, 1.0),
    ('a_typ', 3.0, 5.0),
    ('a_late', 9.0, 13.0),
    ('d_fev_late', 5.0, 20.0),
    ('d_fev_typ', 0.0, 2.0),
    ('fev_years', 20.0, 60.0),
    ('w_causal', 0.0, 0.75),
    ('util_per_fev1pt', 0.0005, 0.003),
    ('exac_diff', 0.5, 1.5),
    ('q_exac', 0.001, 0.008),
    ('treat_disutil', 0.01, 0.04),
    ('p_treat_nonpen', 0.2, 0.8),
    ('treat_years_nonpen', 2.0, 8.0),
    ('anx_qaly', 0.0, 0.01),
    ('visits_per_year', 3.0, 5.0),
    ('c_adjunct_tests', 200.0, 1500.0),
    ('p_panel_usual', 0.5, 0.9),
    ('c_care_other_year', 500.0, 3000.0),
    ('c_undx_year', 200.0, 2500.0),
    ('c_exac', 500.0, 5000.0),
    ('a_screen', 13.0 / 365.25, 45.0 / 365.25),
]


PCD_YIELD = (
    1.8237e-05, 6.257e-06, 1.324e-04,
    "BIRTH genotype frequency of biallelic ClinVar-P/LP short-variant genotypes in 35 autosomal-recessive PCD genes: numerator = infants with two "
    "ClinVar Pathogenic / Likely pathogenic / Pathogenic-Likely pathogenic alleles (>= 1 review star, in gnomAD v4 with empty exome/genome filters) in one gene, "
    "q_g^2 summed over genes, q_g = sum of (exome+genome AC)/(exome+genome AN) over that gene's variants; denominator = US births, geography = US weighted by 2023 "
    "births by mother's race/Hispanic origin (CDC NCHS VSRR No. 35 Table 2: 3,591,328 births; White non-Hispanic 1,783,962 -> nfe, Black 490,677 -> afr, Hispanic "
    "943,957 + AIAN 24,479 -> amr, Asian 215,599 split half eas/half sas, NHPI 10,096 -> eas; 'other/multiple' 122,558 dropped and weights renormalized), per-ancestry "
    "q^2 from the gnomAD v4 GraphQL API (variant(...) populations; clinvar_variants lists), own calculation 2026-10-12, 99.7% of the pooled sumAF had ancestry data, "
    "no cross-ancestry mating: = 1.824e-5 = 1 in 54,833 (pooled global 2.016e-5 = 1 in 49,593; non-Finnish European 1 in 47,905, African 1 in 79,451, Latino 1 in "
    "56,223, East Asian 1 in 97,898, South Asian 1 in 76,111). Gene set = ClinGen Motile Ciliopathy GCEP genes with an autosomal-recessive Definitive or Strong "
    "primary-ciliary-dyskinesia assertion (ClinGen gene-validity CSV, file dated 2026-10-12: 39 genes) minus four held out: HYDIN (HYDIN2 pseudogene, 98% homology, "
    "short-read calls unreliable, PMID 38605126), TP73 (PCD plus lissencephaly, no P/LP alleles in gnomAD), and DNAH9 and DNAAF19 (=CCDC103; ClinVar P/LP alleles "
    "put them at 18% and 12% of the 39-gene q^2, while in 1,236 genotyped patients neither is among the six commonest PCD genes, DNAH5 22%, DNAH11 11%, CCDC40 9%, DNAI1 6%, "
    "CCDC39 5%, SPAG1 4%, PMID 38871375: the ClinVar-keyed frequency is inflated for them). Low 6.257e-6 = 1 in 159,821, Pathogenic-only (same genes, US-weighted). "
    "High 1.324e-4 = 1 in 7,554 (Hannah 2022, minimum global genetic prevalence of PCD from disease-causing variants in 29 recessive genes, includes Invitae-only "
    "variants and copy-number variants that a ClinVar-keyed short-variant screen would not report, PMID 35051411); intermediate: all 39 genes US-weighted 2.573e-5 "
    "(1 in 38,873), Dai 2026 gnomAD v4.1 pLoF+P/LP in 31 genes 1 in 20,103 (PMID 42477790). Clinically diagnosed prevalence, not used: 1 to 44.1 per 100,000 in regional "
    "studies (PMID 39104959). Excluded by design: X-linked DNAAF6 (PIH1D3), OFD1, RPGR; dominant FOXJ1, TUBB4B; Moderate/Limited-evidence genes; CNV/SV and "
    "deep-intronic alleles are not in ClinVar-keyed short-variant data."
)


PCD_SLOT_META = dict(
    population='child with a reported biallelic pathogenic/likely pathogenic result in one of 35 autosomal-recessive primary-ciliary-dyskinesia genes at birth (affected, not a carrier)',
    intervention='Newborn genomic screen reporting biallelic P/LP variants in an autosomal-recessive PCD gene, parental phasing, referral to a PCD center for nasal nitric oxide (tidal breathing from 2 months) and ciliary studies as needed, then early airway-clearance program, three-monthly reviews, sputum cultures, audiology and ENT follow-up, and treatment of exacerbations',
    comparator='Usual care: symptom-led diagnosis (neonatal respiratory distress, situs inversus, early wet cough and rhinitis) at a median 5-10 years, in about 10% already in the first year, then the same care; PCD gene panel and ciliary tests at diagnosis',
    genes=['DNAH5', 'DNAH11', 'CCDC40', 'DNAI1', 'CCDC39', 'SPAG1', 'RSPH1', 'DRC1', 'ODAD2', 'ODAD1', 'ZMYND10', 'DNAAF11', 'DNAAF3', 'DNAAF4',
           'RSPH4A', 'CFAP300', 'DNAAF1', 'DNAI2', 'CCNO', 'DNAAF5', 'DRC2', 'RSPH9', 'DNAAF2', 'ODAD3', 'ODAD4', 'TTC12', 'DRC4', 'CFAP54',
           'RSPH3', 'NEK10', 'DNAL1', 'MCIDAS', 'SPEF2', 'CFAP221', 'CLXN'],
    require_tokens=['CILIARY DYSKINESIA', 'KARTAGENER', 'IMMOTILE CILIA'],
    exclude_tokens=['SPERMATOGENIC', 'SPERM FLAGELLA', 'LISSENCEPHALY'],
    conditional_context=('priced only as a research model: the whole QALY term rests on a causal weight applied to one observational contrast that '
                         'a larger cohort contradicts; held genes: DNAH9, CCDC103 (DNAAF19), HYDIN; excluded: X-linked DNAAF6/OFD1/RPGR, dominant FOXJ1/TUBB4B'),
    inheritance='AR',
)


PCD_PRICE_YEARS = {
    'c_visit': 2026, 'c_new_visit': 2026, 'c_phase_parents': 2026, 'c_panel': 2026,
}


PCD_PRICE_YEAR_UNSTATED = ('c_adjunct_tests', 'c_care_other_year', 'c_undx_year', 'c_exac')


# ── ped068 NF2-related schwannomatosis (NF2, AD) ──────────────────────────────────────────────────────────────────────
def _nf2_surv_pv(a, h, life_exp):
    """PV at birth of one year of life per year from age a to life_exp for a person alive at a, with constant hazard h.
    Discounting and survival are combined in one effective rate (end-year convention, same as `annuity`)."""
    if a >= life_exp:
        return 0.0
    r_eff = (1 + R) / (1 - h) - 1
    return annuity(life_exp - a, 0.0, r_eff) * _disc(a)


def _nf2_burden(a, v):
    """QALYs (PV at birth) lost to NF2 after symptomatic diagnosis at age a, versus a person without NF2:
    excess death (hazard h) plus the utility decrement for the years lived."""
    ref = v("u_base") * annuity(v("life_exp"), a)
    nf2 = v("u_nf2") * _nf2_surv_pv(a, v("hazard_nf2"), v("life_exp"))
    return ref - nf2


def _nf2_effect(lead_years, v):
    """Share of that burden removed by detection `lead_years` earlier: linear in lead (ASSUMPTION), capped."""
    return min(v("effect_cap"), v("effect_per_year") * max(0.0, lead_years))


def _nf2_detail(p):
    v = lambda k: p[k]["value"]
    c = v("share_child_dx")
    # --- who is already known in usual care --------------------------------------------------------------------
    unknown = 1.0 - v("share_inherited") * v("p_known_given_inherited")
    # --- lead time by branch ------------------------------------------------------------------------------------
    a_c, a_a = v("age_dx_child"), v("age_dx_adult")
    lead_c = v("delay_child")                              # exam/audiology/eye from birth shorten a symptom-led delay
    lead_a = max(0.0, a_a - v("mri_start_age"))            # MRI surveillance from mri_start_age vs symptom-led diagnosis
    e_c, e_a = _nf2_effect(lead_c, v), _nf2_effect(lead_a, v)
    gain_c = e_c * _nf2_burden(a_c, v)
    gain_a = e_a * _nf2_burden(a_a, v)
    gain = unknown * v("p_true") * v("penetrance") * (c * gain_c + (1 - c) * gain_a)
    # --- extra MRI years versus usual care, by branch -------------------------------------------------------------
    # usual care starts MRI at diagnosis (adults) or at the guideline age (children diagnosed before it); screening starts at mri_start_age
    g, st, cut = v("mri_guideline_age"), v("mri_start_age"), v("sedation_age_cut")
    end_c, end_a = max(a_c, g), a_a
    n_c, n_a = max(0.0, end_c - st), max(0.0, end_a - st)                    # extra annual brain MRIs per branch
    def sedated(n, end):
        below = max(0.0, min(cut, end) - st)
        return v("p_sed_below") * below + v("p_sed_above") * max(0.0, n - below)
    n_sed = c * sedated(n_c, end_c) + (1 - c) * sedated(n_a, end_a)
    share_mri = c * (1.0 if n_c > 0 else 0.0) + (1 - c) * (1.0 if n_a > 0 else 0.0)   # share of unknown carriers with extra MRIs
    # --- harms --------------------------------------------------------------------------------------------------
    qaly_harm = (v("anxiety_qaly")
                 + unknown * v("p_true") * v("overtreat_qaly") * share_mri
                 + unknown * n_sed * v("p_anes_ae") * v("qaly_loss_ae")
                 + unknown * share_mri * v("p_incidental") * v("incidental_qaly"))
    # --- costs (payer) ------------------------------------------------------------------------------------------
    clinic_years_pv = c * annuity(a_c, 1.0) + (1 - c) * annuity(a_a, 1.0)       # annual exam + audiology + eye from age 1
    mri_pv = (c * (annuity(end_c, st) if n_c > 0 else 0.0) + (1 - c) * (annuity(end_a, st) if n_a > 0 else 0.0))
    spine_pv = mri_pv / v("spine_interval")
    surv_cost = (clinic_years_pv * (v("cost_visit") + v("cost_audiology") + v("cost_eye_exam"))
                 + mri_pv * v("cost_brain_mri") + spine_pv * v("cost_spine_mri"))
    sed_cost = n_sed * _disc(st + 2.0) * (v("cost_sedated_mri") - v("cost_nonsedated_mri"))
    incidental_cost = share_mri * v("p_incidental") * v("cost_incidental") * _disc(st + 1.0)
    # benefit-linked cash flows are scaled like the QALY gain (truly-NF2 share x penetrance), per branch, over years ALIVE after diagnosis
    link = v("p_true") * v("penetrance")
    bev_cost = link * v("extra_bev_years") * v("cost_bev_year") * (c * _disc(a_c) + (1 - c) * _disc(a_a))
    alive_c, alive_a = _nf2_surv_pv(a_c, v("hazard_nf2"), v("life_exp")), _nf2_surv_pv(a_a, v("hazard_nf2"), v("life_exp"))
    effect_w = c * e_c + (1 - c) * e_a
    offset = (link * v("share_effect_avoids_treatment") * v("treat_rate_year") * v("cost_vs_treatment")
              * (c * e_c * alive_c + (1 - c) * e_a * alive_a))
    cost_unknown = surv_cost + sed_cost + incidental_cost + bev_cost - offset
    cost = v("cost_confirm") + v("cost_counsel") + unknown * cost_unknown
    return dict(qaly=gain - qaly_harm, cost=cost, gain=gain, harm=qaly_harm, unknown=unknown, lead_c=lead_c, lead_a=lead_a,
                e_c=e_c, e_a=e_a, surv_cost=surv_cost, sed_cost=sed_cost, bev_cost=bev_cost, offset=offset,
                incidental_cost=incidental_cost, n_sed=n_sed, cost_unknown=cost_unknown, effect_w=effect_w,
                burden_c=_nf2_burden(a_c, v), burden_a=_nf2_burden(a_a, v), n_c=n_c, n_a=n_a)


def nf2(p):
    """(QALY, payer cost) per child with a REPORTED constitutional short-variant NF2 P/LP result at birth, versus usual care.
    Horizon lifetime (life_exp, base 78.4 y); QALYs and costs discounted 3% to birth, end-year `annuity` convention."""
    d = _nf2_detail(p)
    return d["qaly"], d["cost"]


NF2_BASE = {
    # ---- yield chain (informational for model(); YIELD below is the engine's number) ---------------------------------
    'incidence_birth': _P(3.0303e-05, 'published', 'NF2 birth incidence 1 in 33,000 (Manchester region genetic register, birth dates mapped onto regional births), best estimate (PMID 20082463, abstract); later Manchester update 1 in 27,956 and a UK-wide "1 in 25-30,000" (PMID 41160189 / PMC12572065, full text read); 1 in 25,000 (PMID 15699726). Counts clinical NF2 (bilateral VS or NF2 criteria) including mosaics; UK, not US (Olmsted County MN: 6 incident cases in 50 years, prevalence 3.1 per 100,000 = 1 in 32,000, PMID 32176143).'),
    'share_constitutional': _P(0.55, 'derived', 'constitutional (non-mosaic) share of NF2 births = inherited + de novo x (1 - mosaic share of de novo) = 0.25 + 0.75 x (1 - 0.597) = 0.552. Inherited about 25% / de novo 75% (PMC12572065: 25% inherited, 30% de novo heterozygote, 45% mosaic among living patients; England 23% inherited, PMID 38925914); probable mosaicism 59.7% of de novo cases in 1,055 cases (PMID 31273341). Prevalent-case split over-represents mosaics, who live longer; Evans 2010 (de novo 56%, PMID 20082463) gives 0.67 with mosaic 33% (PMID 17307835) up to about 0.8.'),
    'share_short_variant': _P(0.85, 'derived', 'share of constitutional NF2 pathogenic variants that are small (SNV/indel/splice) = 1 - 0.15: MLPA detects 15% of all NF2 mutations (PMID 17307835, abstract); deletions/duplications/insertions 11% of 188 unrelated patients and 16% of 132 identified mutations (PMID 15645494, abstract). Whole-gene deletions are a small part of the 15% (PMID 26615784).'),
    'p_reportable_given_short': _P(0.85, 'assumption', 'share of small NF2 variants that a newborn pipeline would REPORT as P/LP (nonsense, frameshift, canonical splice = PVS1-type); missense and non-canonical splice variants would be VUS. ClinVar NF2 P/LP records: 116 frameshift, 85 stop-gained, 72 splice donor/acceptor/region, 9 missense of 291 (own gnomAD API listing 2026-10-12), but ClinVar is patient-ascertained. No newborn NF2 validation exists. Informational: scales program yield, not per-result value.'),
    'uptake': _P(0.72, 'proxy_published', '72.0% (4000 of 5555) of approached families consented to genome newborn screening in GUARDIAN, New York City (PMID 39446378, abstract); generic, not NF2-specific. Informational.'),
    'result_day': _P(34.0, 'assumption', 'days from birth to a genomic newborn result (repo convention RESULT_DAY_US 34, rapid 13). The benefit window does not close: the earliest surveillance step is an exam/audiology/eye visit from about age 1, and the symptom-led diagnosis it competes with comes at a mean 6.4 y (children) or about 28 y (adults). Informational.'),
    # ---- who is already known in usual care ------------------------------------------------------------------------
    'share_inherited': _P(0.45, 'derived', 'share of constitutional carriers who inherited the variant from an affected parent = 0.25 / (0.25 + 0.75 x 0.403) = 0.45 (same inputs as share_constitutional; PMC12572065, PMID 31273341); England 0.23/(0.23 + 0.77 x 0.403) = 0.43; Evans 2010 gives 0.66 (PMID 20082463).'),
    'p_known_given_inherited': _P(0.8, 'assumption', 'share of inherited carriers whose parent is already diagnosed so that the child is screened in usual care (at-risk children get yearly eye, neurological and audiology examinations from infancy and MRI at 10-12 y, PMID 19476995 full text; England protocol, PMID 36762955, PMID 22098617, abstracts); remainder = mildly affected or undiagnosed or mosaic parents. No measured figure.'),
    'p_true': _P(0.95, 'assumption', 'probability that a reported constitutional P/LP NF2 result is a true NF2-causing variant (classification error, benign variant labeled P/LP, clonal-hematopoiesis-type artifact). No NF2 newborn PPV exists; PVS1-type NF2 variants are highly specific in patients.'),
    'penetrance': _P(0.97, 'assumption', 'lifetime probability that a true constitutional P/LP NF2 carrier develops clinical NF2. Anchors: "nearly 100% penetrance by 60 years" (Lancet review, PMID 19476995, full text read); no presentation after 55 y in 150 patients, mean onset 21.57 y, vestibular schwannomas "not fully penetrant but the condition is usually expressed in another way" (PMID 1484939, PMID 1479599, abstracts). 0.97 allows for missense/splice alleles of reduced expression and is a judgment, not arithmetic. Genotype-first (population or newborn) penetrance for NF2: NOT_FOUND.'),
    # ---- usual-care diagnosis ages and the lead time a result gives -------------------------------------------------
    'share_child_dx': _P(0.5, 'assumption', 'share of UNKNOWN (de novo or undiagnosed-parent) constitutional carriers who would be diagnosed at 16 y or younger in usual care. Anchors, none measured on this group: (i) childhood-onset NF2 1 in 110,611 births (UK, PMID 29535107, abstract) x non-mosaic share at <20 y of 1 - 0.217 (PMID 31273341) / constitutional births 1 in 60,000 = 0.43 over ALL constitutional carriers, but that numerator includes family-screened children, so the unknown group could be lower or, if the childhood diagnoses are mostly de novo constitutional children, much higher (up to about 0.9); (ii) 30% of all NF2 births are diagnosed by 16 y (1 in 33,000 vs 1 in 110,611) and 18% of the UK database presented at 0-15 y (PMID 10569966, abstract). 0.5 is the midpoint of the two anchors and the range is 0.2-0.9: the model has an adult branch (long lead, most of the gain) and a childhood branch (3-year delay), so this parameter moves the answer.'),
    'age_dx_child': _P(6.4, 'published', 'mean age at NF2 diagnosis 77.2 months in 22 children presenting in the first decade; mean initial presentation 48.1 months (PMID 31363058, abstract).'),
    'delay_child': _P(3.16, 'published', 'mean delay from first presentation to diagnosis 3.16 y in 32 sporadic pediatric cases (25% over 6 y; mono-neuropathy 3 y, ophthalmological 4.5 y, seizure presentations 6 y), UK (PMID 29535107, abstract). Gaudioso: 37.2 months without vs 1.6 months with a family history (PMID 31363058).'),
    'age_dx_adult': _P(28.0, 'assumption', 'age at symptom-led diagnosis for carriers not diagnosed in childhood. Anchor: average age at symptom onset 20 y and diagnosis delayed on average 7 y, i.e. about 27 y for ALL NF2 patients including childhood presenters and mosaics (Lancet review, full text read, PMID 19476995); mean onset 21.57 y, nobody after 55 (PMID 1484939, abstract). Constitutional adult presenters are earlier than mosaics (mosaic share 21.7% under 20 y vs 80.7% at 60+, PMID 31273341) but this branch excludes the childhood group that pulls the all-patient mean down, so 28 y is a judgment. The 2020s age at diagnosis for de novo constitutional cases is NOT_FOUND (Forde 2021, PMID 33336705, text not opened).'),
    'mri_guideline_age': _P(10.0, 'published', 'guideline age at which annual brain MRI starts for an asymptomatic child with an NF2 pathogenic variant and, in usual care, the age at which a child diagnosed earlier by symptoms has the baseline MRI (baseline at diagnosis or age 10 y, whichever is later; PMID 39937237 Table 2, full text read via PMC12002630).'),
    'mri_start_age': _P(10.0, 'published', 'UK practice for children of an affected parent: eye, neurological and audiology (with ABR) examinations yearly from infancy, presymptomatic genetic test and cranial/spinal MRI at 10-12 y, earlier in severely affected families (Lancet review, full text read, PMID 19476995). US/international consensus for an asymptomatic child with an NF2 pathogenic variant: baseline brain/IAC/spine/whole-body MRI at diagnosis or age 10 y (whichever is later), then annual brain MRI and spine MRI every 3 years from age 10; exam, audiology and ophthalmology annually from diagnosis; earlier MRI only "considered" for high-risk genotypes (PMID 39937237 Table 2, full text read via PMC12002630; PMID 28620005, abstract: annual MRI from diagnosis or about 10-12 y if asymptomatic). Consensus, not a measured benefit.'),
    # ---- the effect of earlier detection: NOBODY MEASURED IT -----------------------------------------------------
    'effect_per_year': _P(0.01, 'assumption', 'share of the NF2 burden (excess death + utility decrement after symptomatic diagnosis) removed per year of earlier detection by surveillance; range includes 0. No comparative or registry study of presymptomatic/family-screened vs symptomatic NF2 measures hearing, tumor-surgery or survival outcomes. Associations that exist are NOT effects: Baser 2002 RR 1.13 per year younger at diagnosis (PMID 12235555, abstract) is a severity marker; Forde 2021 (asymptomatic at diagnosis: longer to intervention, better survival, PMID 33336705, abstract) carries lead-time, length and inheritance confounding; specialist-center care RR 0.34 (PMID 12235555) is organization of care, not early detection.'),
    'effect_cap': _P(0.3, 'assumption', 'ceiling on the share of burden detection can remove however early; no source.'),
    # ---- burden of NF2 after symptomatic diagnosis ----------------------------------------------------------------
    'life_exp': _P(78.4, 'published', 'US life expectancy at birth 78.4 y in 2023 (PMID 41661677); horizon and age to which life-years are counted.'),
    'hazard_nf2': _P(0.0219, 'derived', 'all-cause death rate after NF2 diagnosis = 241 deaths / 10,995 patient-years = 0.0219 per year (UK national registry, 1,192 patients, PMID 26275417, abstract); recent single-center cohort 60 deaths / 4,643.1 patient-years = 0.0129 (PMID 33336705, abstract). Mixed mosaic and constitutional; constitutional de novo cases had worse survival than mosaic or inherited (P = .004, PMID 33336705). Includes background mortality (small at these ages): slightly overstates NF2 excess death.'),
    'u_nf2': _P(0.65, 'proxy_published', 'mean EQ-5D-5L utility 0.65 (SD 0.25) in adults with NF2, mean age 40 y, Toronto tertiary clinic, Canadian value set (PMC7317053 full text, PMID 32642740); applied to all years lived with NF2 after diagnosis; NF2 SF-36 deficits PMID 27050651 (abstract). No pediatric or genotype-specific utility.'),
    'u_base': _P(0.85, 'assumption', 'utility of the same years without NF2; a general-population EQ-5D-5L level, no source retrieved.'),
    # ---- harms -----------------------------------------------------------------------------------------------------
    'anxiety_qaly': _P(0.005, 'assumption', 'one-off QALY loss from carrier label and parental anxiety; NF2-specific quantitative data NOT_FOUND (PMID 18492547 is a qualitative interview study of 10 parents: all who tested or intended to test saw it as helpful). Range 0-0.02.'),
    'overtreat_qaly': _P(0.005, 'assumption', 'QALY loss per unknown carrier undergoing MRI surveillance from treatment of tumors that would not have mattered (overdiagnosis, early radiosurgery or bevacizumab); no source.'),
    'p_anes_ae': _P(0.0005, 'published', 'adverse-event incidence 0.05% (83 of 175,486 anesthetics for MRI/CT, 24 US children\'s hospitals, Wake-Up Safe registry; 23 caused harm) (PMID 29521816, abstract).'),
    'qaly_loss_ae': _P(0.5, 'assumption', 'QALY loss per anesthesia adverse event (most were minor); no source.'),
    'p_incidental': _P(0.026, 'proxy_published', '2.6% of healthy children have a brain MRI incidental finding needing follow-up (16.4% any incidental finding), 7 studies, 5,938 children (PMID 31624116, abstract). Applied once per child entering the MRI program.'),
    'incidental_qaly': _P(0.002, 'assumption', 'QALY loss per incidental finding worked up (worry, repeat imaging); no source.'),
    'p_sed_below': _P(0.8, 'assumption', 'share of MRIs needing sedation or anesthesia below age 6 y; 21-28% of all pediatric MRI encounters used anesthesia (0-18 y, PMID 28325486, abstract), higher in the youngest.'),
    'p_sed_above': _P(0.1, 'assumption', 'share of MRIs needing sedation at 6 y or older (anxious or developmentally delayed children); PMID 28325486 gives 21-28% across ages 0-18.'),
    'sedation_age_cut': _P(6.0, 'assumption', 'age below which sedation is usually needed.'),
    # ---- costs (USD, payer) ----------------------------------------------------------------------------------------
    'cost_confirm': _P(555.6, 'proxy_published', 'confirmatory known-variant testing in the child plus both parents (3 x $185.20): CLFS CY2026 CPT 81403 known familial variant as recorded in the ped092 PDE record (c_confirm_parents 370.4 = 2 x 185.20, repo database record); NF2\'s own CPT tier was NOT read, deletion/duplication analysis not priced; Medicare, not pediatric commercial price.', 2026),
    'cost_counsel': _P(239.41, 'derived', '2 genetics/counseling visits x CPT 99214 Medicare allowed amount, office (non-facility) $119.71 (data.cms.gov Medicare Physician & Other Practitioners by Geography and Service, national, CY2024, queried 2026-10-12); number of visits is an assumption.', 2024),
    'cost_visit': _P(119.71, 'derived', 'annual neurology/genetics visit = CPT 99214 office $119.71, national Medicare allowed amount CY2024 (data.cms.gov, queried 2026-10-12).', 2024),
    'cost_audiology': _P(52.18, 'derived', 'annual audiology = CPT 92557 comprehensive hearing test $36.09 + CPT 92567 tympanometry $16.09, office, national Medicare allowed amounts CY2024 (data.cms.gov, queried 2026-10-12); infant ABR/OAE would cost more.', 2024),
    'cost_eye_exam': _P(124.79, 'derived', 'annual ophthalmology = CPT 92014 office $124.79, national Medicare allowed amount CY2024 (data.cms.gov, queried 2026-10-12).', 2024),
    'cost_brain_mri': _P(461.64, 'derived', 'brain MRI with and without contrast incl. IAC protocol: CY2026 OPPS technical CPT 70553 $356.43 plus physician 3.15 RVU x 33.4009 = $105.21, as recorded in the repo HHT_BASE (cost_brain_mri); physician component cross-checked: data.cms.gov CY2024 national allowed amount (facility) $105.66. OPPS value not re-read by me. Medicare, not commercial.', 2026),
    'cost_spine_mri': _P(1383.0, 'assumption', 'whole-spine MRI with contrast = 3 codes (72156, 72157, 72158); physician components read at about $104-106 each (data.cms.gov CY2024 facility), technical components NOT read: assumed equal to the 70553 technical $356.43 each, i.e. 3 x $461 = $1,383. Range wide.', 2026),
    'spine_interval': _P(3.0, 'published', 'spine MRI every 3 years from age 10 y (PMID 39937237 Table 2, full text read).'),
    'cost_sedated_mri': _P(842.0, 'published', 'mean base-case health-system cost of a sedated outpatient non-contrast brain MRI $842 (range 775-924), three US children\'s hospitals, time-driven activity-based costing (PMID 36541593, abstract); price year not in the abstract.'),
    'cost_nonsedated_mri': _P(262.0, 'published', 'non-sedated non-contrast brain MRI $262 (range 240-285) (PMID 36541593, abstract); the increment 842 - 262 = $580 is the sedation cost (the contrast and IAC protocol are priced in cost_brain_mri).'),
    'cost_incidental': _P(500.0, 'assumption', 'work-up of an incidental MRI finding (repeat imaging, specialist visit); no source retrieved. About 2024 USD.'),
    'extra_bev_years': _P(0.5, 'assumption', 'extra years of bevacizumab (about half a year per unknown carrier) because surveillance detects progressive vestibular schwannoma earlier; usual care starts it at symptomatic progression. Bevacizumab 2024 is used in 2.51 per 100 NF2 patient-years (PMID 33336705, abstract). Range 0-3.'),
    'cost_bev_year': _P(13482.0, 'derived', 'drug cost of bevacizumab 5 mg/kg every 3 weeks (PMID 37010875, abstract; 17.4 infusions per year) at an assumed 60 kg = 30 units of 10 mg x 17.4 x $25.83 (biosimilar Mvasi, Q5107, Medicare Part B average spending per 10 mg, 2024; Avastin J9035 $71.33, Zirabev Q5118 $20.96, Alymsys Q5126 $57.06) (data.cms.gov Part B Spending by Drug, queried 2026-10-12). Excludes infusion administration and monitoring.', 2024),
    'treat_rate_year': _P(0.0312, 'derived', 'VS surgery 2.11 plus VS radiotherapy 1.01 per 100 NF2 patients per year, 2010-2020 (PMID 33336705, abstract).'),
    'cost_vs_treatment': _P(49141.0, 'proxy_published', 'mean inpatient cost of a vestibular schwannoma resection in NF2 admissions $49,141 (95% CI 42,527-55,754), US National Inpatient Sample 1998-2021 (PMID 39965235, abstract); price year not in the abstract; radiotherapy assumed to cost the same.'),
    'share_effect_avoids_treatment': _P(0.5, 'assumption', 'share of the modeled burden reduction that shows up as avoided tumor surgery/radiotherapy cost; no source (0 = earlier detection only changes timing).'),
}


NF2_RANGES = [
    ('p_known_given_inherited', 0.5, 1.0), ('p_true', 0.8, 1.0), ('penetrance', 0.8, 1.0),
    ('share_inherited', 0.35, 0.66), ('share_child_dx', 0.2, 0.9),
    ('age_dx_child', 3.0, 10.0), ('delay_child', 1.6, 6.0), ('age_dx_adult', 18.0, 40.0), ('mri_start_age', 2.0, 12.0), ('mri_guideline_age', 8.0, 12.0),
    ('effect_per_year', 0.0, 0.03), ('effect_cap', 0.1, 0.5),
    ('life_exp', 75.0, 82.0), ('hazard_nf2', 0.0129, 0.035), ('u_nf2', 0.4, 0.8), ('u_base', 0.75, 0.95),
    ('anxiety_qaly', 0.0, 0.02), ('overtreat_qaly', 0.0, 0.05), ('p_anes_ae', 0.0002, 0.002), ('qaly_loss_ae', 0.0, 3.0),
    ('p_incidental', 0.005, 0.12), ('incidental_qaly', 0.0, 0.01), ('p_sed_below', 0.4, 1.0), ('p_sed_above', 0.0, 0.3),
    ('sedation_age_cut', 4.0, 8.0),
    ('cost_confirm', 300.0, 3000.0), ('cost_counsel', 120.0, 800.0), ('cost_visit', 90.0, 400.0), ('cost_audiology', 40.0, 300.0),
    ('cost_eye_exam', 75.0, 300.0), ('cost_brain_mri', 300.0, 2500.0), ('cost_spine_mri', 500.0, 3500.0), ('spine_interval', 1.0, 3.0),
    ('cost_sedated_mri', 775.0, 3000.0), ('cost_nonsedated_mri', 240.0, 1500.0), ('cost_incidental', 100.0, 2000.0),
    ('extra_bev_years', 0.0, 3.0), ('cost_bev_year', 6000.0, 60000.0), ('treat_rate_year', 0.02, 0.06),
    ('cost_vs_treatment', 30000.0, 120000.0), ('share_effect_avoids_treatment', 0.0, 1.0),
]


NF2_PSA_RANGES = [
    ('p_known_given_inherited', 0.6, 0.95), ('p_true', 0.9, 1.0), ('penetrance', 0.9, 1.0),
    ('share_inherited', 0.4, 0.55), ('share_child_dx', 0.35, 0.75),
    ('age_dx_child', 4.0, 9.0), ('delay_child', 2.0, 4.5), ('age_dx_adult', 22.0, 33.0), ('mri_start_age', 8.0, 11.0), ('mri_guideline_age', 9.0, 11.0),
    ('effect_per_year', 0.0, 0.02), ('effect_cap', 0.2, 0.4),
    ('life_exp', 77.0, 80.0), ('hazard_nf2', 0.015, 0.03), ('u_nf2', 0.55, 0.75), ('u_base', 0.8, 0.9),
    ('anxiety_qaly', 0.0, 0.01), ('overtreat_qaly', 0.0, 0.02), ('p_anes_ae', 0.0003, 0.001), ('qaly_loss_ae', 0.1, 1.5),
    ('p_incidental', 0.01, 0.06), ('incidental_qaly', 0.0, 0.005), ('p_sed_below', 0.6, 0.95), ('p_sed_above', 0.03, 0.2),
    ('sedation_age_cut', 5.0, 7.0),
    ('cost_confirm', 400.0, 1500.0), ('cost_counsel', 150.0, 500.0), ('cost_visit', 110.0, 250.0), ('cost_audiology', 45.0, 150.0),
    ('cost_eye_exam', 100.0, 200.0), ('cost_brain_mri', 350.0, 1500.0), ('cost_spine_mri', 800.0, 2200.0), ('spine_interval', 2.0, 3.0),
    ('cost_sedated_mri', 775.0, 1800.0), ('cost_nonsedated_mri', 240.0, 800.0), ('cost_incidental', 200.0, 1000.0),
    ('extra_bev_years', 0.0, 1.5), ('cost_bev_year', 10000.0, 40000.0), ('treat_rate_year', 0.025, 0.045),
    ('cost_vs_treatment', 40000.0, 80000.0), ('share_effect_avoids_treatment', 0.0, 0.8),
]


NF2_YIELD = (1.6667e-05, 1.18e-05, 3.2e-05,
         "BIRTH genotype frequency of constitutional (non-mosaic) NF2 pathogenic variants of any class, per live birth, DERIVED: "
         "numerator = constitutional NF2 births = clinical NF2 birth incidence 1 in 33,000 (PMID 20082463, Manchester region, UK: births "
         "mapped from a genetic register; denominator = regional live births) x constitutional share 0.55 (inherited 0.25 + de novo 0.75 x "
         "(1 - 0.597 mosaic), PMC12572065 / PMID 31273341; the 45% mosaic share is NOT read by a germline short-variant genome) = 1.667e-5 "
         "= 1 in 60,000. Geography UK (a US count does not exist; Olmsted County MN 6 incident cases in 50 y, prevalence 1 in 32,000, "
         "PMID 32176143). Low 1.18e-5 = Finnish whole-population birth prevalence 1 in 39,000 (PMC12572065) x 0.46 (de novo 0.77, mosaic 0.70). "
         "High 3.2e-5 = 1 in 25,000 (PMID 15699726) x 0.80 (Evans 2010 de novo 56%, mosaic 33%). Not a confirmation: childhood-onset NF2 1 in 110,611 "
         "births (PMID 29535107) is close to the de novo constitutional births this yield implies (1 in 109,000) but includes family-screened and mosaic "
         "children, so it is used only to bound share_child_dx. gnomAD v4 ClinVar P/LP NF2 (API 2026-10-12) finds only 3 of 291 P/LP "
         "variants present (AC 1-2), carriers 1 in 182,000: NOT used (severe, de novo, reduced-fitness alleles are absent from adult gnomAD); "
         "listed as a floor. Engine multiplier NOT included here: assay sensitivity 0.72 (short-variant share 0.85 x reportable 0.85) and "
         "uptake 0.72.")


NF2_SLOT_META = dict(
    population='child with a reported constitutional (non-mosaic) short-variant pathogenic/likely pathogenic NF2 result at birth (affected, not a carrier)',
    intervention=('Genomic newborn screen reporting an NF2 P/LP short variant, confirmed with parental testing, then guideline surveillance: annual '
                  'exam, audiology and ophthalmology from age 1, annual brain/IAC MRI and spine MRI every 3 years from age 10 (consensus), '
                  'multidisciplinary NF2 service referral, bevacizumab for progressive vestibular schwannoma'),
    comparator=('Usual care: family cascade testing and screening for children of known affected parents; otherwise symptom- or sign-led '
                'diagnosis (ocular, skin, cranial-nerve or CNS-tumor presentation in children at a mean 6.4 y with a 3-year delay; hearing '
                'loss or tumor presentation at about 28 y), then the same surveillance and treatment'),
    genes=['NF2'], require_tokens=[], conditional_context=('germline short variants only: mosaic NF2 (about 45% of cases) and exon/whole-gene deletions '
                                                          '(about 15% of constitutional variants) are not read; benefit of detection is an '
                                                          'unmeasured assumption'),
    inheritance='AD')


NF2_PRICE_YEARS = {"cost_confirm": 2026, "cost_counsel": 2024, "cost_visit": 2024, "cost_audiology": 2024, "cost_eye_exam": 2024,
               "cost_brain_mri": 2026, "cost_spine_mri": 2026, "cost_bev_year": 2024}


NF2_PRICE_YEAR_UNSTATED = ("cost_sedated_mri", "cost_nonsedated_mri", "cost_incidental", "cost_vs_treatment")


NF2_SCENARIOS = {
    "MRI from age 2 y (sedated), benefit scales linearly with lead time (assumption kept)": dict(mri_start_age=2.0),
    "MRI from age 2 y (sedated), benefit held at the base-case size (cost-only effect of earlier MRI)": dict(mri_start_age=2.0, effect_per_year=0.01 * 18 / 26),
    "MRI from age 5 y, benefit held at the base-case size": dict(mri_start_age=5.0, effect_per_year=0.01 * 18 / 23),
    "no benefit (effect_per_year = 0)": dict(effect_per_year=0.0),
    "every reported carrier already known to usual care (nothing to find)": dict(share_inherited=1.0, p_known_given_inherited=1.0),
}


# ── ped081 Gaucher disease (GBA1, AR) ─────────────────────────────────────────────────────────────────────────────────
def _gaucher_annuity(years: float, start: float = 0.0, r: float = R) -> float:
    """Present value at birth of 1 per year paid from `start` to `years` (end-year)."""
    f = lambda n: (1 - (1 + r) ** -n) / r
    if years <= start:
        return 0.0
    return f(years) - (f(start) if start else 0.0)


def gaucher(p):
    v = lambda k: p[k]["value"]
    r = v("disc")
    df = lambda age: (1.0 + r) ** -age
    ann = lambda end, start=0.0: _gaucher_annuity(end, start, r)
    unit = v("c_unit_per10") / 10.0
    inf = v("infusions_year")
    ert_child = v("dose_child") * v("wt_child") * inf * unit + inf * v("c_admin_inf")      # USD per child-year on ERT
    ert_adult = v("dose_adult") * v("wt_adult") * inf * unit + inf * v("c_admin_inf")      # USD per adult-year on ERT
    # 2026-10-18: a type 3 infant and an over-treated child are priced at their own ages' weights, not the type 1 lead window's
    ert_t3 = v("dose_t3") * v("wt_t3") * inf * unit + inf * v("c_admin_inf")
    ert_over_child = v("dose_child") * v("wt_over_child") * inf * unit + inf * v("c_admin_inf")
    H = v("horizon")

    # genotype mix of REPORTED biallelic births
    f_oo = v("f_oo")
    f_nn = v("f_nn")
    f_no = max(0.0, 1.0 - f_nn - f_oo)
    f_neuro = f_oo * v("q_neuro_oo")
    f_t2 = f_neuro * v("share_t2_of_neuro")
    f_t3 = f_neuro - f_t2
    f_oo1 = f_oo - f_neuro                 # other/other, non-neuronopathic (valued like a compound heterozygote)
    groups = ((f_nn, v("pen_child_nn")), (f_no, v("pen_child_no")), (f_oo1, v("pen_child_no")))

    qaly = 0.0
    cost = 0.0
    a_us, a_ss = v("a_u_child"), v("a_s_child")
    a_ua = v("a_u_ad")
    a_sa = max(0.0, a_ua - v("lead_ad"))
    for f, pc in groups:
        pa = v("pen_adult")
        p_child = pc
        p_adult = (1.0 - pc) * pa
        p_none = (1.0 - pc) * (1.0 - pa)
        # (1) children whose treatment-requiring disease starts in childhood: ERT at first signs (screen) vs at the usual diagnosis
        y_child = ann(a_us, a_ss)
        sc = min(1.0, max(0.0, a_us - a_ss) / v("lead_ref_child"))           # lesion avoidance scales with how much earlier ERT starts
        q_child = (v("d_sym") - v("d_iv")) * y_child + v("p_irrev_child") * v("s_avoid") * sc * v("loss_irrev_qaly") * df(a_us)
        c_child = ert_child * y_child
        # (2) adult-onset disease: surveillance triggers ERT `lead_ad` years before the clinical diagnosis
        y_ad = ann(a_ua, a_sa)
        sa = min(1.0, v("lead_ad") / v("lead_ref_ad"))
        q_ad = (v("d_sym") - v("d_iv")) * y_ad + v("p_irrev_ad") * v("s_avoid_ad") * sa * v("loss_irrev_qaly") * df(a_ua)
        c_ad = ert_adult * y_ad
        # (3) never-needing-treatment children: lifelong surveillance (usual care has none) and ERT started anyway in a share
        # WAS adult years only (from 18): biomarker-triggered starts come at 9 months to 5 years (PMID 41050550, PMID 40407517), so the
        # over-treated child is on ERT from a_over_start, at child weight, and stays on it (2026-10-18)
        y_over = ann(18.0 + v("years_over"), 18.0)
        y_over_child = ann(18.0, v("a_over_start"))
        q_none = -v("p_overtreat") * v("d_iv") * (y_over_child + y_over)
        c_none = v("p_overtreat") * (ert_over_child * y_over_child + ert_adult * y_over)
        # surveillance: from birth to the usual-care diagnosis (screened only) for manifesting children, for life for the rest
        s_child_part = v("c_surv_child") * ann(18.0)
        s_adult_life = v("c_surv_adult") * ann(H, 18.0)
        surv_child_case = v("c_surv_child") * ann(a_us) if a_us < 18.0 else s_child_part
        surv_adult_case = s_child_part + v("c_surv_adult") * ann(a_ua, 18.0)
        surv_none = s_child_part + s_adult_life
        c_surv = p_child * surv_child_case + p_adult * surv_adult_case + p_none * surv_none
        qaly += f * (p_child * q_child + p_adult * q_ad + p_none * q_none)
        cost += f * (p_child * c_child + p_adult * c_ad + p_none * c_none + c_surv)

    # type 2: no neurological benefit; ERT started earlier by the diagnostic lead (visceral only)
    c_t2 = v("p_ert_t2") * v("dose_t2") * v("wt_t2") * inf * unit * v("lead_t2")
    qaly += f_t2 * v("qaly_t2")
    cost += f_t2 * (c_t2 + v("c_surv_child") * v("lead_t2"))
    # type 3: ERT at first visceral signs (screen) vs the usual-care start; no neurological benefit in the base
    y3 = ann(v("a_u_t3"), v("a_s_t3"))
    qaly += f_t3 * ((v("d_sym") - v("d_iv")) * y3 + v("qaly_neuro_t3"))
    cost += f_t3 * (ert_t3 * y3 + v("c_surv_child") * ann(v("a_u_t3")))

    # only children NOT already found early by family history, carrier screening or newborn screening gain anything
    unk = 1.0 - v("p_known_usual")
    qaly = unk * qaly - v("anx_qaly") * unk
    cost = unk * cost + unk * v("c_confirm")
    return qaly, cost


GAUCHER_BASE = {
    'disc': _P(0.03, 'assumption', '3% annual discount rate to birth (HTA convention; brief)'),
    'horizon': _P(80.0, 'assumption', 'lifetime horizon in years; GD1 life expectancy at birth 68 y vs 77 y in the US reference population (PMID 18980271), so an 80-year horizon slightly overstates adult-year counts'),
    'f_nn': _P(0.7807, 'assumption', 'CONDITIONAL ON THE ASSUMED 2% ASHKENAZI BIRTH SHARE (nobody printed it); arithmetic on the gnomAD/ClinVar call: share of reported biallelic births that are N370S/N370S (c.1226A>G): gnomAD v4 GBA1 API call 2026-10-12, 117 ClinVar P/LP variants (first token Pathogenic, Likely pathogenic or Pathogenic/Likely pathogenic; N370S is Pathogenic/Likely pathogenic; risk factor) with empty exome and genome filters, per-ancestry sum of allele frequencies q, genotype frequencies q_N370S^2 / 2 q_N370S q_other / q_other^2, weighted by US 2023 births (CDC NCHS VSRR No. 35 Table 2) with a 2% Ashkenazi birth share carved out of non-Hispanic White (assumption); 0.7807 = 0.0000178/0.0000228; with no Ashkenazi share 0.303; with 3% 0.826'),
    'f_oo': _P(0.0655, 'assumption', 'CONDITIONAL ON THE ASSUMED 2% ASHKENAZI BIRTH SHARE; arithmetic on the gnomAD/ClinVar call: share of reported biallelic births with NO N370S allele (other/other), same gnomAD calculation as f_nn at a 2% Ashkenazi share (no Ashkenazi share: 0.252); f_no (N370S/other) = 1 - f_nn - f_oo = 0.1538'),
    'q_neuro_oo': _P(0.5, 'assumption', 'share of other/other reported genotypes that are neuronopathic (type 2 or 3); nobody printed it for ClinVar-readable non-N370S genotypes; clinical type shares are GD1 1.5, GD2 0.2, GD3 0.1 per 100,000 births (PMID 35867706), neuronopathic 17% of clinically recognized births, but L444P and recombinants (the neuronopathic allele mass) are mostly not reported, see notes'),
    'share_t2_of_neuro': _P(0.667, 'derived', 'type 2 share of neuronopathic Gaucher disease = 0.2/(0.2+0.1) per 100,000 live births, global meta-analysis (PMID 35867706, PMC10115488)'),
    'p_known_usual': _P(0.15, 'assumption', 'share of reported children already identified before symptoms in usual care (affected sibling, Ashkenazi/other carrier-couple testing, enzyme newborn screening in a few US states); nobody printed a US figure; 1 in 15 Ashkenazi adults carry (PMID 20837833), Israeli carrier-couple counseling reached 34 children over 16 years (PMID 20721872)'),
    'pen_child_nn': _P(0.28, 'proxy_published', 'probability of treatment-requiring disease in childhood, N370S/N370S: Italian newborn-screening cohort 4 of 12 followed type 1 children (about 0.33) developed signs needing ERT at mean age 3 y (range 2-4), mean follow-up 3.8 y (PMID 38248631); split by genotype using the registry ratio of diagnosis before age 20, N370S homozygotes 32% vs compound heterozygotes 65% (PMID 18979180): 0.836 x nn + 0.164 x (2.03 x nn) = 0.33 gives nn 0.28, N370S/other 0.57; the Italian genotype mix is unknown and follow-up is short'),
    'pen_child_no': _P(0.57, 'proxy_published', 'same derivation: N370S/other and other/other non-neuronopathic = 0.57 = 2.03 x 0.28 (registry diagnosed-before-20 ratio 65%/32%, PMID 18979180; Italian pooled 0.33, PMID 38248631)'),
    'pen_adult': _P(0.15, 'assumption', 'probability of treatment-requiring disease first arising in adulthood among those not needing treatment in childhood; no genotype-first lifetime figure exists; anchors: about two-thirds of N370S-genotype people never reach the patient population (PMID 8434610, gene-frequency argument), 65% of unrecognized Ashkenazi homozygotes reported no complaints but 49% had anemia or thrombocytopenia and 97% had splenomegaly (PMID 20837833)'),
    'a_u_child': _P(7.8, 'proxy_published', 'age at ERT start in usual care for children with type 1 disease severe enough to need early ERT: median 7.8 y (IQR 4.3-12.0), 961 children, ICGG registry (PMID 41821052); Spanish registry type 1 children mean diagnosis age 8.2 y (PMID 28468677)'),
    'a_s_child': _P(3.0, 'proxy_published', 'age at ERT start when a newborn result triggers surveillance: first signs at mean 3 y (range 2-4) in the four Italian screen-detected type 1 children who needed ERT (PMID 38248631); selected on early signs, so later-signing children (who would also have a later usual-care diagnosis) are not represented'),
    'a_u_ad': _P(27.2, 'published', 'mean age at diagnosis (SD 19.7) of N370S/N370S patients, ICGG registry of 1698 patients (PMID 11025794); treatment is assumed to start at diagnosis'),
    'lead_ad': _P(5.0, 'assumption', 'years by which biomarker and imaging surveillance start ERT before clinical diagnosis in adult-onset disease; nobody measured it; range includes 0'),
    'd_sym': _P(0.10, 'assumption', 'utility loss per year of untreated symptomatic disease (cytopenia, organomegaly, bone pain, growth delay) that earlier ERT removes; nobody measured it for Gaucher; PMID 30201003 values only a CONTROLLED-disease state (0.89) and IV/oral states; range includes 0'),
    'd_iv': _P(0.16, 'proxy_published', 'utility loss per year on intravenous ERT: controlled disease 0.89 vs controlled disease with fortnightly intravenous treatment 0.73, UK time-trade-off vignettes valued by 100 general-population members (PMID 30201003); a vignette, not patients; oral state 0.85'),
    'p_irrev_child': _P(0.17, 'proxy_published', 'probability of irreversible skeletal lesions (osteonecrosis, infarcts, fractures) at diagnosis: 17% of N370S homozygotes (34/198), 26% of compound heterozygotes, all ages, ICGG registry (PMID 18979180); applied to children diagnosed at the usual-care age'),
    'p_irrev_ad': _P(0.17, 'proxy_published', 'same registry figure for adult-onset disease at clinical diagnosis (PMID 18979180)'),
    's_avoid': _P(0.5, 'assumption', 'share of irreversible skeletal lesions in children that ERT started at first signs (about 4.8 y earlier) avoids; observational only: timely start predicted freedom from bone disease (PMID 27420181), earlier-era Spanish children had worse initial complications (PMID 28468677), no crises after 2 y of ERT (PMID 19047232), but one newborn-screened child developed femoral osteonecrosis despite surveillance (PMID 36101816); range includes 0'),
    's_avoid_ad': _P(0.25, 'assumption', 'same share for adult-onset disease; nobody measured it; range includes 0'),
    'loss_irrev_qaly': _P(1.5, 'assumption', 'discounted QALY loss at the time of the event per irreversible skeletal lesion (osteonecrosis, pathological fracture, joint replacement); 26% of 212 ERT-era US adults had a joint replacement and 49% a splenectomy (PMID 9691718, SF-36 below US norms); no utility decrement is printed; range includes 0'),
    'lead_ref_child': _P(4.8, 'derived', 'structural reference: the lead time at which s_avoid applies = a_u_child - a_s_child = 7.8 - 3.0 = 4.8 y; avoidance scales proportionally for shorter leads and is capped at s_avoid'),
    'lead_ref_ad': _P(5.0, 'assumption', 'structural reference: the adult lead time at which s_avoid_ad applies (equal to the base lead_ad)'),
    'dose_child': _P(45.0, 'assumption', 'imiglucerase U/kg per fortnightly infusion for children on ERT; printed anchors 47.4 U/kg (US budget model, PMID 30247105), initial dose of at least 45 U/kg predicted freedom from bone disease (PMID 27420181), improvers 55 +/- 10 vs worseners 29 +/- 2 U/kg (PMID 17414023); label maximum 60 U/kg'),
    'dose_adult': _P(47.4, 'published', '47.4 U/kg every 2 weeks, 72 kg adult, US budget impact model of imiglucerase/velaglucerase (PMID 30247105, abstract); sponsor-funded'),
    'wt_child': _P(35.0, 'assumption', 'mean body weight in kg across the childhood ERT years (3-17 y), approximate CDC 50th percentile; growth charts not opened'),
    'wt_adult': _P(72.0, 'published', '72 kg adult weight in the US budget impact model (PMID 30247105)'),
    'infusions_year': _P(26.0, 'derived', '52 weeks / 2 = 26 fortnightly infusions per year (the budget model counts 24, PMID 30247105)'),
    'c_unit_per10': _P(44.67, 'published', 'typical negotiated commercial rate for HCPCS J1786 (imiglucerase, 10 units) nationwide July 2026 = $44.67 per 10 units (physician office $43.65, hospital facility $56.23), tynbil.com rate aggregator page opened 2026-10-12; a typical NEGOTIATED rate from insurer price-transparency files, not WAC or Medicare ASP; velaglucerase saved $115,909 per year against imiglucerase in a US budget model (PMID 35611840), so a lower-cost ERT could cut this by about 30%', 2026),
    'c_admin_inf': _P(250.0, 'assumption', 'infusion administration (nursing, chair or home-infusion fee) per infusion; site-of-care mix not found (PMID 30247105 models site-of-care markups)'),
    'c_surv_child': _P(1500.0, 'assumption', 'surveillance per child-year: review every 6 months with growth, spleen/liver, hemoglobin and platelets, biomarker (glucosylsphingosine) and yearly-to-2-yearly skeletal imaging and bone density (PMID 22772880 frequencies); no US unit costs read'),
    'c_surv_adult': _P(600.0, 'assumption', 'surveillance per adult-year for never-treated people (annual review, blood count, biomarker, imaging every 2-4 y; PMID 41146229 French protocol frequencies); no unit costs read'),
    'c_confirm': _P(600.0, 'assumption', 'confirmation of a reported result: leucocyte or dried-blood-spot glucocerebrosidase activity, glucosylsphingosine, Sanger/long-range check of the reported alleles (pseudogene region), parental testing; CLFS price for CPT 81251 not read (Medicare treats GBA testing as non-covered per a search summary, unverified)'),
    'a_over_start': _P(18.0, 'assumption', 'age at which an over-treated child starts ERT; 18 = the original structure (adult years only); set from the screening series in the 2026-10-18 research batch'),
    'wt_over_child': _P(35.0, 'assumption', 'body weight of an over-treated child; enters only when a_over_start < 18; set in the 2026-10-18 research batch'),
    'wt_t3': _P(35.0, 'assumption', 'body weight of a type 3 infant on ERT; 35 kg = the original structure (wt_child); set from the WHO standards in the 2026-10-18 research batch'),
    'dose_t3': _P(45.0, 'assumption', 'imiglucerase U/kg for a type 3 infant; 45 = the original structure (dose_child); set in the 2026-10-18 research batch'),
    'p_overtreat': _P(0.10, 'assumption', 'share of children who never need treatment (by the usual criteria) but are started on ERT because a biomarker rises or an expert chooses to treat; newborn-screening series started ERT in mild genotypes (PMID 41050550, 5 of 5 case-series children needed ERT between 9 months and 5 y) but case series are selected; guidelines treat only on signs (PMID 22772880); range includes 0'),
    'years_over': _P(20.0, 'assumption', 'years on ERT of an over-treated person (from age 18)'),
    'anx_qaly': _P(0.005, 'assumption', 'one-off QALY loss from parental stress after a positive result; parenting stress was higher than controls at diagnosis and fell by 12 months in 7 Italian families with a screen-detected type 1 child (PMID 39982348); no utility value printed'),
    'lead_t2': _P(0.3, 'assumption', 'years by which a newborn result precedes the usual-care diagnosis of type 2 disease; the result arrives at about day 34 (RESULT_DAY_US in econ/pediatric_models.py) and the two Italian type 2 infants were already symptomatic at recall, so the low end of the range (0) is the case where usual care diagnoses first and the result arrives too late (presents prenatally or in the first months, PMID 25435509; the two Italian type 2 infants were already symptomatic at recall, PMID 38248631)'),
    'p_ert_t2': _P(0.5, 'assumption', 'share of type 2 families who choose ERT (visceral only, no neurological effect, PMID 25435509); Italian type 2 infants were treated from days 4 and 13 after an ethics discussion (PMID 38248631)'),
    'dose_t2': _P(60.0, 'assumption', 'ERT U/kg per infusion for an infant (label maximum 60 U/kg)'),
    'wt_t2': _P(5.0, 'assumption', 'infant weight in kg'),
    'qaly_t2': _P(0.0, 'assumption', 'QALY effect of earlier diagnosis in type 2: ERT does not alter neurological course (PMID 25435509, PMID 38248631), death by age 2-4 y (PMID 20301446 abstract); palliative planning could help, prolonged intervention could harm; range spans both'),
    'a_u_t3': _P(1.9, 'proxy_published', 'median age at imiglucerase start in 236 type 3 children, ICGG registry (PMID 41821052)'),
    'a_s_t3': _P(1.0, 'assumption', 'age at ERT start in a screen-detected type 3 child: treat at first visceral or hematological signs (Italian protocol treats on signs, PMID 38248631; post-screening Taiwanese type 3 children were symptom-free at diagnosis, PMID 37715271)'),
    'qaly_neuro_t3': _P(0.0, 'assumption', 'neurological QALY gain from ERT started earlier in type 3: none observed; seven L444P homozygotes treated from a median 2.1 y still developed gaze palsy, seizures and cognitive impairment (PMID 24984925); a sibling treated by stem-cell transplant did better (PMID 38909587, n=3)'),
}


GAUCHER_RANGES = [
    ("horizon", 60.0, 80.0),
    ("f_nn", 0.30, 0.83), ("f_oo", 0.04, 0.26), ("q_neuro_oo", 0.1, 0.9), ("share_t2_of_neuro", 0.4, 0.9),
    ("p_known_usual", 0.0, 0.5),
    ("pen_child_nn", 0.05, 0.50), ("pen_child_no", 0.20, 0.85), ("pen_adult", 0.0, 0.40),
    ("a_u_child", 4.0, 10.0), ("a_s_child", 2.0, 8.0), ("a_u_ad", 20.0, 40.0), ("lead_ad", 0.0, 15.0),
    ("d_sym", 0.0, 0.25), ("d_iv", 0.0, 0.16),
    ("p_irrev_child", 0.05, 0.30), ("p_irrev_ad", 0.05, 0.30), ("s_avoid", 0.0, 1.0), ("s_avoid_ad", 0.0, 0.5), ("loss_irrev_qaly", 0.0, 4.0),
    ("dose_child", 30.0, 60.0), ("dose_adult", 30.0, 60.0), ("wt_child", 20.0, 45.0), ("wt_adult", 60.0, 85.0),
    ("c_unit_per10", 25.0, 56.23), ("c_admin_inf", 0.0, 1000.0),
    ("c_surv_child", 300.0, 4000.0), ("c_surv_adult", 0.0, 2500.0), ("c_confirm", 200.0, 1500.0),
    ("p_overtreat", 0.0, 0.5), ("years_over", 0.0, 60.0), ("anx_qaly", 0.0, 0.02),
    ("lead_t2", 0.0, 0.5), ("p_ert_t2", 0.0, 1.0), ("dose_t2", 30.0, 60.0), ("wt_t2", 3.0, 8.0), ("qaly_t2", -0.05, 0.05),
    ("a_u_t3", 1.0, 3.0), ("a_s_t3", 0.3, 1.9), ("qaly_neuro_t3", 0.0, 0.3),
    ("a_over_start", 0.75, 5.0), ("wt_over_child", 33.2, 39.6), ("wt_t3", 9.0, 10.45), ("dose_t3", 40.0, 120.0),
]


GAUCHER_PSA_RANGES = [
    ("f_nn", 0.50, 0.83), ("f_oo", 0.05, 0.15), ("q_neuro_oo", 0.25, 0.75), ("share_t2_of_neuro", 0.5, 0.8),
    ("p_known_usual", 0.05, 0.35),
    ("pen_child_nn", 0.10, 0.40), ("pen_child_no", 0.30, 0.75), ("pen_adult", 0.05, 0.30),
    ("a_u_child", 5.0, 9.0), ("a_s_child", 2.0, 6.0), ("a_u_ad", 22.0, 35.0), ("lead_ad", 0.0, 10.0),
    ("d_sym", 0.0, 0.2), ("d_iv", 0.02, 0.16),
    ("p_irrev_child", 0.10, 0.26), ("p_irrev_ad", 0.10, 0.26), ("s_avoid", 0.0, 0.8), ("s_avoid_ad", 0.0, 0.4), ("loss_irrev_qaly", 0.5, 3.0),
    ("dose_child", 35.0, 55.0), ("dose_adult", 35.0, 55.0), ("wt_child", 28.0, 42.0), ("wt_adult", 65.0, 80.0),
    ("c_unit_per10", 30.0, 50.0), ("c_admin_inf", 0.0, 500.0),
    ("c_surv_child", 500.0, 3000.0), ("c_surv_adult", 100.0, 1500.0), ("c_confirm", 300.0, 1000.0),
    ("p_overtreat", 0.0, 0.3), ("years_over", 5.0, 40.0), ("anx_qaly", 0.0, 0.01),
    ("lead_t2", 0.1, 0.4), ("p_ert_t2", 0.2, 0.8), ("qaly_t2", -0.02, 0.02),
    ("a_u_t3", 1.4, 2.6), ("a_s_t3", 0.5, 1.5), ("qaly_neuro_t3", 0.0, 0.1),
    ("a_over_start", 1.0, 4.0), ("wt_over_child", 34.0, 38.0), ("wt_t3", 9.3, 10.2), ("dose_t3", 45.0, 90.0),
]


GAUCHER_YIELD = (2.28e-05, 5.96e-06, 4.2e-05,
         "BIRTH genotype frequency of biallelic ClinVar-P/LP GBA1 genotypes that a short-variant screen can see: numerator = infants with two such "
         "alleles (q^2, q = per-ancestry sum of allele frequencies over 117 ClinVar variants whose first significance token is Pathogenic, Likely "
         "pathogenic or Pathogenic/Likely pathogenic, present in gnomAD v4 with empty exome and genome filters; N370S counts), denominator = all "
         "US births, geography = US, weighted by 2023 births (CDC NCHS VSRR No. 35 Table 2: non-Hispanic White 1,783,962 -> nfe; Hispanic 943,957 -> "
         "amr; non-Hispanic Black 490,677 -> afr; non-Hispanic Asian 215,599 split half eas, half sas by assumption; others dropped) with an "
         "ASSUMED 2% Ashkenazi share of births carved out of the non-Hispanic White births (Pew 2020 counts 2.4% of Americans as Jewish of any "
         "age, search summary only; the Ashkenazi birth share is not printed); own gnomAD GraphQL API call 2026-10-12. Base 2.28e-5 = 1 in 43,800; "
         "low 5.96e-6 = no Ashkenazi share (1 in 168,000); high 4.2e-5 = ClinVar P/LP variants whose gnomAD filter failed in one dataset included "
         "(1 in 23,700), which is an upper reading because most of that extra allele mass is one VQSR-failed variant (c.586A>C, AF 0.22%). "
         "Ashkenazi share 1% gives 1.44e-5, 3% gives 3.12e-5. Excludes L444P (ClinVar 'Conflicting classifications; risk factor') and recombinant "
         "alleles. Enzyme newborn-screening incidences, listed apart and NOT pooled: Illinois 5 in 219,973 (1 in 43,959, PMID 28728811), Missouri 1 "
         "in 43,701 (PMID 25444528), Austria 2 in 34,736 (1 in 17,368, PMID 22133539), North-East Italy 16 in about 250,000 (1 in 15,539, PMID "
         "38248631); clinical birth prevalence meta-analysis 1.5 per 100,000 (1 in 66,700, PMID 35867706), Australia 1 in 57,000 (PMID 9918480).")


GAUCHER_SLOT_META = dict(
    status='modelled_not_wired',
    not_wired_reason=('the benefit rests on four labeled assumptions with zero in range (d_sym, s_avoid, s_avoid_ad, loss_irrev_qaly); with them at '
                      'zero the QALY is negative and the payer cost positive; kept as research, not priced'),
    population='child with a reported biallelic GBA1 pathogenic/likely pathogenic result at birth (affected, not a carrier); in practice mostly N370S/N370S or N370S/other (type 1)',
    intervention='Newborn genomic screen reporting two GBA1 ClinVar P/LP alleles, biochemical confirmation (glucocerebrosidase activity, glucosylsphingosine), genetic counseling, surveillance from birth (6-monthly review, biomarker, imaging) and ERT started at first signs rather than at diagnosis; presymptomatic ERT is not recommended by guidelines',
    comparator='Usual care: recognition by symptoms (splenomegaly, cytopenia, bone pain, growth delay; median diagnosis 7.8 y for children needing ERT, 27 y for N370S homozygotes), affected-sibling or carrier-couple testing, or enzyme newborn screening in a few states; Gaucher disease is not on the RUSP',
    genes=['GBA1'], require_tokens=['GAUCHER'], conditional_context='', inheritance='AR')


GAUCHER_PRICE_YEARS = {"c_unit_per10": 2026}


GAUCHER_PRICE_YEAR_UNSTATED = ("c_admin_inf", "c_surv_child", "c_surv_adult", "c_confirm")


# ── ped095 Alagille syndrome (JAG1 / NOTCH2, AD) ──────────────────────────────────────────────────────────────────────
def _alagille_share_after(day, p):
    """Share of Kasai operations (in Alagille infants who get one) done AFTER `day` of life. Piecewise-linear cumulative distribution
    through the printed GALA quartiles (day 40 / 61 / 75), with an assumed first day (kasai_day_min) and last day (kasai_day_max)."""
    v = lambda k: p[k]["value"]
    pts = [(v("kasai_day_min"), 0.0), (v("kasai_q1_day"), 0.25), (v("kasai_median_day"), 0.5), (v("kasai_q3_day"), 0.75),
           (v("kasai_day_max"), 1.0)]
    if day <= pts[0][0]:
        return 1.0
    if day >= pts[-1][0]:
        return 0.0
    for (d0, c0), (d1, c1) in zip(pts, pts[1:]):
        if d0 <= day <= d1:
            cum = c0 + (c1 - c0) * (day - d0) / (d1 - d0) if d1 > d0 else c1
            return 1.0 - cum
    return 0.0


def alagille(p):
    v = lambda k: p[k]["value"]
    LE = v("life_expectancy")
    age_ev = v("age_event")
    rem = max(LE - age_ev, 0.0)
    d_ev = _disc(age_ev)
    q_death = v("u_baseline") * annuity(rem) * d_ev            # discounted-to-birth QALYs lost by a death at age_event
    q_lt = v("lt_decrement") * annuity(rem) * d_ev             # discounted-to-birth QALYs lost by living with a transplant from age_event
    pA = v("p_nc")                                             # reported carriers who develop neonatal-cholestatic Alagille syndrome

    # --- credited pathway: a Kasai avoided because the genotype result is back before the operation ---
    base_ev = 1.0 - v("nls18_nonkasai")                        # cumulative LT/death by 18 y without a Kasai
    excess = max(1.0 - (1.0 - base_ev) ** v("hr_kasai") - base_ev, 0.0)   # extra LT/death by 18 y after a Kasai (hazard ratio applied to the cumulative incidence)
    ds = v("death_share_events")
    n_avoid = pA * v("kasai_rate_usual") * _alagille_share_after(v("result_day"), p) * v("p_avoid_kasai")   # Kasai operations avoided per reported carrier
    w = v("w_kasai")
    qaly = n_avoid * w * excess * (ds * q_death + (1.0 - ds) * q_lt)
    cost = -n_avoid * (v("c_kasai") + w * excess * (1.0 - ds) * v("c_lt") * d_ev)
    # shortened biliary-atresia work-up (HIDA, biopsy, cholangiogram) in cholestatic infants whose result is back before it is finished
    cost -= pA * v("share_workup_saved") * v("c_workup")

    # --- not credited in base (share = 0), kept so the ends of the range can be run ---
    # vascular / intracranial surveillance and precautions
    p_v = pA * v("vasc_surveillance_share")
    qaly += p_v * v("p_vasc_death") * v("vasc_death_reduction") * v("u_baseline") * annuity(max(LE - v("age_vasc_death"), 0.0)) * _disc(v("age_vasc_death"))
    cost += p_v * v("c_mra")
    # IBAT inhibitor started before pruritus (off label) in a share of cholestatic carriers
    s_i = pA * v("ibat_pre_share")
    qaly += s_i * v("lt_lifetime") * v("ibat_pre_lt_reduction") * q_lt
    cost += s_i * (v("c_ibat_year") * annuity(v("pruritus_onset_age"), v("ibat_label_age")) - v("lt_lifetime") * v("ibat_pre_lt_reduction") * v("c_lt") * d_ev)

    # --- costs of the result itself ---
    unknown = 1.0 - v("share_known_family")                    # a child of a known affected parent is evaluated in both arms
    cost += v("c_confirm_child") + v("c_parents") + v("c_counselling")
    cost -= pA * v("p_genetic_usual") * v("c_confirm_child")  # usual care also sequences a clinically diagnosed infant
    # carriers usual care would not find (non-cholestatic or mild): baseline evaluation plus light follow-up, all incremental
    cost += (1.0 - pA) * unknown * (v("c_baseline_eval") + v("c_baseline_labs") + (v("c_surv_visit") + v("c_surv_labs")) * annuity(v("years_surv")))

    qaly -= v("label_qaly_harm")
    return qaly, cost


ALAGILLE_BASE = {
    # ---- outcome and horizon ----
    'life_expectancy': _P(78.4, 'published', 'US life expectancy at birth 78.4 years in 2023 (PMID 41661677); used as the horizon for the QALYs of a death or a transplant. Alagille life expectancy is shorter, but a death avoided is valued as a general-population death (not credited extra).'),
    'age_event': _P(2.7, 'derived', 'age at the liver transplant or death that a Kasai would hasten: median age of transplant 2.8 y (IQR 1.6-5.4) and median age of death 2.6 y (IQR 1.2-4.7) in 1,433 children with Alagille syndrome (PMID 36036223, full text); mean of the two medians'),
    'u_baseline': _P(0.87, 'assumption', 'utility of a year of life without Alagille burden, general-population EQ-5D level; no Alagille preference-based utility exists in the sources read; the only HRQoL data are PedsQL scores, 73 in 70 children with Alagille syndrome against 83 in healthy children (PMID 26059338, abstract only), which is not a utility'),
    'lt_decrement': _P(0.10, 'assumption', 'annual utility decrement for life with a liver transplant (immunosuppression, rejection, renal toxicity); mapped crudely from the 10-point PedsQL gap (73 vs 83) in Alagille children (PMID 26059338, abstract only); PedsQL is not a preference measure; no pediatric-transplant utility was found'),
    # ---- who is affected (pairing with the yield) ----
    'p_nc': _P(0.28, 'assumption', 'share of REPORTED P/LP carriers who develop neonatal-cholestatic Alagille syndrome. No genotype-first penetrance study exists (UK Biobank phenome-wide study PMID 33226994 reports blood-pressure associations, not penetrance). Ratios listed, not pooled, each paired with this model yield 4.51e-5 and scaled by the 0.89 short-variant share so the numerator counts only what gnomAD short variants can see: clinical neonatal-liver incidence 11 per 790,385 Victorian births = 1 in 71,853 (Danks 1977, as quoted in PMID 29543694) x 0.89 / 4.51e-5 = 0.28; the unsourced 1 in 30,000-50,000 revision x GALA neonatal-cholestasis share 0.85 (PMID 36036223) x 0.89 / 4.51e-5 = 0.37-0.56; against the 7.05e-5 upper yield 0.18; family-ascertained: only 21% of 53 mutation-positive relatives were clinically diagnosable and 47% did not meet criteria (PMID 14684686, abstract only). The ratio cannot separate low penetrance from under-diagnosis from non-pathogenic ClinVar P/LP alleles. Carriers outside this group are mild or subclinical and are not diagnosed in usual care.'),
    'share_known_family': _P(0.10, 'assumption', 'share of reported carriers born to a known affected parent, evaluated in both arms; about 40% of Alagille cases are inherited (GeneReviews abstract, PMID 20301450; 55% de novo of 762 with data in GALA, PMID 36036223) but many carrier parents are mild and undiagnosed (PMID 14684686)'),
    # ---- the live pathway: Kasai avoided ----
    'result_day': _P(34.0, 'proxy_published', 'day of life at which a US genomic newborn screening result returns: repo-wide RESULT_DAY_US 34 days, from GUARDIAN New York City (PMID 39446378); the 13-day rapid-sequencing scenario is RESULT_DAY_RAPID (see notes); econ/pediatric_models.py comment: a US genomic newborn screen cannot be quick for one condition and slow for another'),
    'kasai_rate_usual': _P(0.09, 'published', '102 of 1,184 children with Alagille syndrome and neonatal cholestasis underwent a Kasai portoenterostomy, GALA 29 countries, births 1997-2019 (PMID 36036223, full text); 19 of 430 (4.4%) in the Philadelphia database (PMID 20601899, abstract only); 9.4% had diagnostic laparotomy and 2 of 117 (1.7%) went to Kasai before referral at King\'s College 1980-2005 (PMID 21119543, abstract only). Conditional on neonatal cholestasis; a share of these were done before genetic testing was routine, so the current usual-care rate may be lower'),
    'kasai_q1_day': _P(40.0, 'published', 'first quartile of age at Kasai in Alagille syndrome: median 61 days, IQR 40-75 days, n = 99 (PMID 36036223, full text)'),
    'kasai_median_day': _P(61.0, 'published', 'median age at Kasai in Alagille syndrome 61 days (PMID 36036223, full text)'),
    'kasai_q3_day': _P(75.0, 'published', 'third quartile of age at Kasai in Alagille syndrome 75 days (PMID 36036223, full text)'),
    'kasai_day_min': _P(14.0, 'assumption', 'earliest day of life at which a Kasai is done in an Alagille infant; GALA prints only the quartiles (PMID 36036223); the distribution below day 40 is interpolated linearly from this day to day 40'),
    'kasai_day_max': _P(120.0, 'assumption', 'latest day of life for a Kasai in the distribution; GALA prints only the quartiles (PMID 36036223); above day 75 interpolated linearly to this day'),
    'p_avoid_kasai': _P(0.8, 'assumption', 'share of infants who would have had a Kasai in whom a result showing a P/LP JAG1 variant leads clinicians to forgo it (cholangiography or biopsy is still done in some); no study measures this; true biliary atresia coexisting with Alagille syndrome is reported only in case reports (PMID 41455948)'),
    'nls18_nonkasai': _P(0.43, 'derived', 'native-liver survival at 18 years 43.0% (5-y 70.7%, 10-y 58.3%) when children who had a Kasai are censored at the operation, GALA sensitivity analysis (PMID 36036223, full text); used as the no-Kasai baseline, so cumulative LT/death by 18 y without a Kasai is 0.57. Cohort restricted to neonatal cholestasis'),
    'hr_kasai': _P(3.2, 'published', 'infants who underwent Kasai had a 3.2-fold increased risk of liver transplant or death (95% CI 2.5-4.3), time-dependent Cox model, 99 Kasai patients (PMID 36036223, full text). Observational; severity confounding not excluded. Other estimates for the range: transplant 47.3% vs 13.9% and death 31.6% vs 2.8% against matched Alagille controls with equal bilirubin, 19 Kasai patients (PMID 20601899, abstract only); odds ratio for transplant 6.46 (3.23-12.89) in a meta-analysis of 6 studies, 394 patients, authors state it is unclear whether Kasai directly worsens outcome (PMID 30073479, abstract only)'),
    'death_share_events': _P(0.156, 'derived', 'share of transplant-or-death events that are deaths without transplant: 9.3% death without transplant over 50.4% transplant plus 9.3% by 18 years, GALA competing-risk analysis (0.093 / (0.504 + 0.093); PMID 36036223, full text); the matched Philadelphia comparison implies a higher death share (6 deaths, 9 transplants among 19 Kasai patients, PMID 20601899)'),
    'w_kasai': _P(0.5, 'assumption', 'weight on the observational Kasai-harm association to approximate a causal effect: GALA states infants who had a Kasai may be more severely affected, and its own sensitivity analysis moves 18-year native-liver survival from 40.3% to 43.0% when Kasai patients are censored (PMID 36036223); the Philadelphia matched analysis argues the procedure itself is detrimental (PMID 20601899); the meta-analysis authors say causality is unclear (PMID 30073479). 0 = Kasai only marks severity, 1 = the whole association is causal'),
    'c_kasai': _P(60000.0, 'assumption', 'hospital cost of a Kasai portoenterostomy admission including intra-operative cholangiogram; no US unit price for the operation alone was found; the upper end of the range is the 3-year cumulative cost of early-Kasai biliary atresia without transplant, USD 283,035 (MarketScan, PMID 40023994, abstract only, price year not stated, not an operation price)'),
    'c_lt': _P(211863.0, 'proxy_published', 'mean first-year medical cost of pediatric liver transplantation in cholestatic liver disease, Medicaid claims USD 211,863 (commercial USD 512,124), MarketScan Oct 2015 - Dec 2019, children under 18 with cholestasis (Alagille, PFIC, biliary atresia mix) (PMID 36747344, abstract only)', price_year=2019),
    'share_workup_saved': _P(0.25, 'assumption', 'share of cholestatic carriers whose biliary-atresia work-up (HIDA scan, liver biopsy, cholangiography) is shortened because the result is back before it is finished; hepatobiliary scans falsely suggested atresia in 60% and ultrasound in 28% of Alagille infants at King\'s College (PMID 21119543, abstract only), but no study measures work-up avoided by an early genotype'),
    'c_workup': _P(4000.0, 'assumption', 'cost of the duplicated part of a biliary-atresia work-up (nuclear scan, percutaneous liver biopsy with pathology, short admission); no unit price found'),
    # ---- not credited in base (labeled; ends of range can be run) ----
    'vasc_surveillance_share': _P(0.0, 'assumption', 'share of cholestatic carriers given brain MRA or other vascular surveillance after the result: base 0 because no cerebrovascular screening guideline exists for Alagille syndrome (PMID 27418850) and screening MRA missed two asymptomatic patients who later had fatal ischemic events (5 of 22 screened asymptomatic patients had lesions; PMID 15990638, abstract only); proposed screening is described as debatable (PMID 39446153)'),
    'vasc_death_reduction': _P(0.2, 'assumption', 'relative reduction in non-cardiac vascular death (intracranial hemorrhage or stroke) in screened carriers; NOT measured by any study found; applied only to the share under surveillance, which is 0 in base'),
    'p_vasc_death': _P(0.0113, 'derived', 'lifetime probability of death from a non-cardiac vascular cause in a clinically ascertained Alagille patient: 108 deaths in 1,433 children (7.5%) times 15% of deaths non-cardiac vascular at median age 2.2 years = 0.0113 (PMID 36036223, full text; median follow-up 6.0 years, so a lower bound); 34% of deaths were vascular in 268 patients (PMID 14993126, abstract only); intracranial bleeding or stroke in 14% and 25% of deaths in 92 patients (PMID 10051485, abstract only)'),
    'age_vasc_death': _P(2.2, 'derived', 'median age at death from non-cardiac vascular causes 2.2 years (IQR 1.5-3.2) (PMID 36036223, full text)'),
    'c_mra': _P(3500.0, 'assumption', 'brain MRI with MR angiography under sedation in an infant or young child, one examination; no unit price retrieved'),
    'ibat_pre_share': _P(0.0, 'assumption', 'share of cholestatic carriers started on an ileal bile acid transporter inhibitor BEFORE pruritus (off label). Base 0: both drugs are labeled only for cholestatic pruritus (maralixibat from 3 months of age, label revised 3/2024 and 4/2025; odevixibat from 12 months, FDA June 2023; DailyMed labels read 2026-10-12), and ICONIC and ASSERT enrolled children who already had pruritus (PMID 34755627, PMID 38670135). Pruritus begins at a median of 12 months (IQR 6.2-25.9) (PMID 36036223)'),
    'ibat_pre_lt_reduction': _P(0.1, 'assumption', 'relative reduction in lifetime liver transplant if the drug is started before pruritus; NOT measured: maralixibat event-free survival hazard ratio 0.305 (95% CI 0.189-0.491) against an external GALA comparator applies to children treated after pruritus and raised bile acids (PMID 38146932, abstract only); applied only to the share started early, which is 0 in base'),
    'lt_lifetime': _P(0.504, 'published', 'cumulative incidence of liver transplantation by 18 years 50.4% (95% CI 45.4-55.2) in Alagille syndrome with neonatal cholestasis (PMID 36036223, full text); a ChiLDReN cohort estimated transplant-free survival of 24% at 18.5 years (PMID 33313463, abstract only)'),
    'c_ibat_year': _P(455000.0, 'derived', 'annual maralixibat cost for a 17 kg child (the average weight of Livmarli trial patients was the weight used in launch reporting; not independently read): 380 mcg/kg/day = 6.46 mg/day = 0.68 mL of the 9.5 mg/mL solution (DailyMed label dosing, read 2026-10-12) x 365 = 248 mL x USD 1,836.25 per dosage unit, Medicaid state-plan spending before rebates in 2024 (CMS Medicaid Spending by Drug, data.cms.gov API, queried 2026-10-12; 1,672 claims, USD 50,345 per claim); an infant of 7 kg would cost about USD 190,000; Medicaid statutory rebates not netted; Part D 2024 USD 1,829 per unit', price_year=2024),
    'pruritus_onset_age': _P(1.0, 'derived', 'median age at first pruritus 12 months (PMID 36036223, full text)'),
    'ibat_label_age': _P(0.25, 'published', 'earliest labeled age for an Alagille indication: maralixibat 3 months of age and older (DailyMed Livmarli label, revised April 2025, read 2026-10-12); odevixibat 12 months (DailyMed Bylvay label, Dec 2025, read 2026-10-12)'),
    # ---- costs of the result itself ----
    'c_confirm_child': _P(1000.0, 'assumption', 'confirmatory JAG1 sequencing plus deletion/duplication analysis and NOTCH2 when indicated; no JAG1 CPT descriptor price was read: the repo\'s analogues are CLFS single-gene sequencing 81406 USD 282.88 (PDE model) and 81407 USD 846.27 (CHI model), carried from earlier agents and not re-read here'),
    'c_parents': _P(370.4, 'assumption', 'two parental known-variant tests; carried from the repo (2 x CLFS CY2026 CPT 81403 USD 185.20 in the PDE and CHI models), not re-read by me because the CMS CLFS file is not downloaded under the brief'),
    'c_counselling': _P(300.0, 'assumption', 'genetic counseling visit for the family after a positive result'),
    'p_genetic_usual': _P(0.61, 'derived', 'share of clinically diagnosed children in whom the diagnosis is genetically confirmed in usual care: 878 of 1,433 (61%) genetically confirmed diagnoses in GALA (PMID 36036223, full text); the usual-care test is then saved for those infants'),
    'c_baseline_eval': _P(646.38, 'derived', 'baseline multi-system evaluation of a carrier usual care would not have found: new-patient visit CPT 99205 USD 213.67 + echocardiography for congenital defect CPT 93303 USD 200.74 + complete renal ultrasound CPT 76770 USD 85.56 + new-patient eye examination CPT 92004 USD 146.41 = USD 646.38; Medicare Physician and Other Practitioners by Geography and Service, national, non-facility setting, average Medicare allowed amount, data.cms.gov API queried 2026-10-12; Medicare rates, not commercial or pediatric prices; dataset year taken as 2024 as labeled in the repo\'s Marfan model, not confirmed independently', price_year=2024),
    'c_baseline_labs': _P(200.0, 'assumption', 'liver panel, GGT, bile acids, fat-soluble vitamin levels, INR, basic metabolic panel at baseline; no unit prices retrieved'),
    'c_surv_visit': _P(119.71, 'assumption', 'established-patient visit CPT 99214, Medicare average allowed amount, national, non-facility, USD 119.71 (same CMS dataset, queried 2026-10-12); Medicare rate', price_year=2024),
    'c_surv_labs': _P(100.0, 'assumption', 'annual liver panel and vitamin levels for a non-cholestatic carrier under follow-up; no unit price retrieved'),
    'years_surv': _P(18.0, 'assumption', 'years of annual follow-up for a carrier usual care would not have found; GeneReviews lists lifelong surveillance for diagnosed patients (liver function, AFP and liver ultrasound every 6 months, blood pressure, renal function, development; PMID 20301450, abstract only) but no source says what an incidentally found mild carrier needs'),
    'label_qaly_harm': _P(0.005, 'assumption', 'one-off QALY loss from a positive result in a family: anxiety, labeling and extra visits, including carriers who never become ill; no study of the harm of a presymptomatic Alagille result; same size as the repo\'s Marfan assumption'),
    # ---- informational: scale the yield, not read by model() ----
    'assay_sensitivity': _P(0.89, 'derived', 'share of Alagille P/LP alleles a short-variant genome reads: Sanger/NGS sequencing finds about 85% of JAG1 pathogenic variants, copy-number analysis (MLPA, array) adds about 9%, NOTCH2 sequencing adds 2-3% (PMID 31343788, full text, 401 probands); 82 of 904 JAG1 variants (9.1%) were structural in GALA (PMID 40742203, full text); so readable = (0.85 + 0.025) / (0.85 + 0.09 + 0.025) = 0.91, 0.89 allowing for exon-level calls missed. Scales the program yield only, not the value per reported result'),
    'uptake': _P(0.72, 'proxy_published', '72.0% (4000 of 5555) consented to genomic newborn screening in GUARDIAN (PMID 39446378); generic, not Alagille-specific. Informational: not inside model()'),
}


ALAGILLE_RANGES = [
    ("life_expectancy", 70.0, 85.0),
    ("age_event", 1.5, 5.0),
    ("u_baseline", 0.7, 0.95),
    ("lt_decrement", 0.0, 0.25),
    ("p_nc", 0.10, 0.70),
    ("share_known_family", 0.0, 0.40),
    ("result_day", 13.0, 75.0),
    ("kasai_rate_usual", 0.017, 0.12),
    ("kasai_day_min", 7.0, 28.0),
    ("kasai_day_max", 90.0, 180.0),
    ("p_avoid_kasai", 0.3, 1.0),
    ("nls18_nonkasai", 0.24, 0.60),
    ("hr_kasai", 1.0, 4.3),
    ("death_share_events", 0.05, 0.50),
    ("w_kasai", 0.0, 1.0),
    ("c_kasai", 20000.0, 283035.0),
    ("c_lt", 100000.0, 540000.0),
    ("share_workup_saved", 0.0, 1.0),
    ("c_workup", 1000.0, 10000.0),
    ("vasc_surveillance_share", 0.0, 1.0),
    ("vasc_death_reduction", 0.0, 0.5),
    ("p_vasc_death", 0.005, 0.05),
    ("age_vasc_death", 1.0, 5.0),
    ("c_mra", 0.0, 8000.0),
    ("ibat_pre_share", 0.0, 1.0),
    ("ibat_pre_lt_reduction", 0.0, 0.3),
    ("lt_lifetime", 0.24, 0.80),
    ("c_ibat_year", 150000.0, 600000.0),
    ("pruritus_onset_age", 0.5, 2.2),
    ("ibat_label_age", 0.25, 1.0),
    ("c_confirm_child", 300.0, 2500.0),
    ("c_parents", 0.0, 800.0),
    ("c_counselling", 0.0, 800.0),
    ("p_genetic_usual", 0.3, 0.9),
    ("c_baseline_eval", 300.0, 1500.0),
    ("c_baseline_labs", 50.0, 600.0),
    ("c_surv_visit", 60.0, 300.0),
    ("c_surv_labs", 0.0, 400.0),
    ("years_surv", 0.0, 60.0),
    ("label_qaly_harm", 0.0, 0.03),
]


ALAGILLE_PSA_RANGES = [
    ("p_nc", 0.2, 0.55),
    ("share_known_family", 0.0, 0.3),
    ("result_day", 13.0, 60.0),
    ("kasai_rate_usual", 0.04, 0.10),
    ("kasai_day_min", 10.0, 21.0),
    ("kasai_day_max", 100.0, 150.0),
    ("p_avoid_kasai", 0.5, 0.95),
    ("nls18_nonkasai", 0.35, 0.50),
    ("hr_kasai", 1.8, 4.3),
    ("death_share_events", 0.1, 0.4),
    ("w_kasai", 0.0, 1.0),
    ("c_kasai", 30000.0, 120000.0),
    ("c_lt", 150000.0, 400000.0),
    ("share_workup_saved", 0.0, 0.5),
    ("c_workup", 2000.0, 8000.0),
    ("c_confirm_child", 400.0, 2000.0),
    ("c_baseline_eval", 400.0, 1200.0),
    ("c_baseline_labs", 100.0, 400.0),
    ("years_surv", 5.0, 30.0),
    ("label_qaly_harm", 0.0, 0.015),
    ("u_baseline", 0.78, 0.92),
    ("lt_decrement", 0.03, 0.2),
]


ALAGILLE_YIELD = (4.5058e-05, 1.4286e-05, 7.0510e-05,
         "BIRTH genotype frequency of the genotypes the engine row will actually report, ClinVar P/LP with at least one review star: JAG1 any "
         "trait (carriers 4.369e-5, 1 in 22,889; 15 alleles of 11 variants) plus NOTCH2 excluding Hajdu-Cheney-labeled records (carriers 1.368e-6, "
         "1 in 730,942: p.Pro863Ser only), total 4.506e-5 (1 in 22,194). Numerator = heterozygous carriers, 2 x sum(AC/AN) over gnomAD v4 "
         "(exome + genome, filters empty, ACs and ANs of both summed; 16 alleles in all, exact 95% Poisson interval 9.2-26.0 alleles, i.e. "
         "-43%/+62%); denominator = gnomAD v4 persons (about 730,000 exomes + 76,000 genomes: mostly adults, pooled unweighted ancestries, global, "
         "not a US birth cohort). ClinVar via NCBI E-utilities (564 JAG1 and 118 NOTCH2 P/LP records; 43 JAG1 and 8 NOTCH2 records have no sequence-level "
         "SPDI because they are copy-number records and cannot be read by a short-variant screen); gnomAD GraphQL API and ClinVar E-utilities queried "
         "2026-10-12; variants matched on trimmed (position, ref, alt). GATE MATCH (checked in econ/modeled_total.py _allele_ok): require_tokens is applied "
         "only to genes in _SHARED_GENES, which does not contain JAG1 or NOTCH2, so every JAG1 P/LP record fires whatever its trait ('not provided', isolated "
         "tetralogy of Fallot, ductular hypoplasia, Alagille), and exclude_tokens HAJDU/CHENEY removes the NOTCH2 records labeled Hajdu-Cheney "
         "(p.Arg113Ter, p.Gln2285Ter, p.Arg2003Ter and p.Arg2400Ter, which also carries an Alagille label); the registry reads P/LP records with at least one star, "
         "so the 0-star JAG1 record c.1007-2A>G is left out here. Other cuts, not used: JAG1 all P/LP including 0-star 4.643e-5 (1 in 21,536); "
         "JAG1 at least 2 stars 2.371e-5; JAG1 Alagille-labeled only 2.508e-5; JAG1 Pathogenic-only 2.273e-5; NOTCH2 all P/LP 2.409e-5 and NOTCH2 "
         "Alagille-labeled 2.736e-6 (both include Hajdu-Cheney alleles that the gate removes). Low 1.4286e-5 = 1 in 70,000, the 1977 clinical birth "
         "incidence (11 of 790,385 Victorian live births, neonatal liver disease only, pre-genetic; PMID 29543694), a phenotype floor; High 7.051e-5 = all "
         "ClinVar P/LP carriers of both genes including 0-star and Hajdu-Cheney-labeled NOTCH2 alleles (4.643e-5 + 2.409e-5), a ceiling that is not "
         "Alagille-specific. Clinical incidences, listed apart and not pooled: 1 in 70,000 (1977); 1 in 30,000-50,000 (revision with no stated calculation, "
         "PMID 29543694; PMID 31343788). gnomAD short variants already exclude the 9-13% of Alagille alleles that are exon or whole-gene deletions, so the yield "
         "is NOT multiplied by assay sensitivity again. gnomAD adults omit severely affected children, which leans the figure toward mild alleles.")


ALAGILLE_SLOT_META = dict(
    population="child with a reported heterozygous pathogenic or likely pathogenic JAG1 (or Alagille-labeled NOTCH2) result at birth: a clinically cholestatic minority and a majority of mild or subclinical carriers",
    intervention="Genomic newborn screen reporting a P/LP JAG1 or Alagille-labeled NOTCH2 variant (result about day 34), followed by confirmation, parental testing, a baseline multi-system evaluation (hepatology, echocardiography, renal ultrasound, eye examination) and, in cholestatic infants, a diagnosis that is in hand before biliary-atresia work-up reaches laparotomy or Kasai portoenterostomy",
    comparator="Usual care: neonatal-cholestasis work-up with clinical and genetic diagnosis in the first year (82% first suspected at age 0-1 y; 9% of cholestatic infants have a Kasai at median day 61); fat-soluble vitamin supplementation and ileal bile acid transporter inhibitors (maralixibat from 3 months, odevixibat from 12 months, both for pruritus) started at symptoms in both arms; mild carriers undiagnosed",
    genes=["JAG1", "NOTCH2"],
    require_tokens=["ALAGILLE"],   # inert for JAG1/NOTCH2 in the current engine (applies to _SHARED_GENES only): see YIELD gate match
    conditional_context="NOTCH2 truncating variants labeled Hajdu-Cheney syndrome (terminal-exon, gain-of-function) are a different disease and must not fire this row (exclude_tokens works for every gene); require_tokens is NOT applied to JAG1/NOTCH2 by the engine (applies only to _SHARED_GENES), so JAG1 records whose only trait is 'not provided' or isolated tetralogy of Fallot fire, which matches the yield (same loss-of-function mechanism, no Alagille label); a NOTCH2 record labeled only 'not provided' would also fire",
    inheritance="AD",
    exclude_tokens=["HAJDU", "CHENEY"],
)


ALAGILLE_PRICE_YEARS = {"c_lt": 2019, "c_ibat_year": 2024, "c_baseline_eval": 2024, "c_surv_visit": 2024}


ALAGILLE_PRICE_YEAR_UNSTATED = ("c_kasai", "c_workup", "c_mra", "c_confirm_child", "c_parents", "c_counselling", "c_baseline_labs", "c_surv_labs")


# ── ped008 neurofibromatosis type 1 (NF1, AD) ─────────────────────────────────────────────────────────────────────────
def nf1(p):
    v = lambda k: p[k]["value"]
    a_res, a_s = v("a_result"), v("a_susp")
    # share of reported carriers whose NF1 is neither known through a diagnosed parent nor suspected before a_susp
    unknown = v("de_novo") + (1 - v("de_novo")) * (1 - v("p_parent_known"))
    lag = max(a_s - a_res, 0.0)                       # years of surveillance the result adds for the unknown share
    f_win = min(lag / v("opg_onset_span"), 1.0)       # share of OPG vision-loss onsets falling inside that gap (uniform onset over 0..span)
    # p_clinical (2026-10-18): only the share of genotype-first carriers with clinically expressed NF1 carries the clinic cohorts' OPG risk
    events = unknown * v("manifest") * v("p_clinical") * v("p_opg") * v("p_vloss_opg") * f_win   # permanent vision-loss OPG cases in the gap
    averted = events * v("avoidable") * v("ppv")                                     # of which earlier surveillance averts
    u_loss = v("p_bilateral") * v("u_loss_bilateral") + (1 - v("p_bilateral")) * v("u_loss_unilateral")
    q_case = u_loss * annuity(v("horizon"), v("a_onset"))   # discounted-to-birth QALYs lost per permanent vision-loss case
    qaly = averted * q_case + unknown * v("other_benefit") - v("label_harm")
    per_year = v("visits_per_year") * (v("exam_cost") + v("visit_cost"))
    surv = unknown * per_year * annuity(max(a_s, a_res), a_res)     # extra surveillance years only; after a_susp both arms are surveilled
    confirm = v("confirm_cost") * _disc(a_res)                       # every reported result is confirmed
    workup_saved = unknown * v("p_usual_gt") * v("gt_cost") * _disc(a_s)   # usual-care genetic test no longer needed
    cost = confirm + surv - workup_saved
    return qaly, cost


NF1_BASE = {
    # --- who is affected and when usual care finds them -------------------------------------------------------------------------------
    'manifest': _P(1.0, 'published', 'complete penetrance: everyone with a pathogenic NF1 change shows some features, essentially 100% by adolescence (2019 AAP/ACMG clinical report, PMID 31010905, full text read in an open copy). Two named variants (p.Met992del, codon 1809) give mild pigmentary-only disease (same report); they still show cafe-au-lait macules.'),
    'de_novo': _P(0.42, 'published', '42% of NF1 due to new mutation, Manchester genetic register, birth incidence 1 in 2,699 (PMID 20082463, abstract read; full text paywalled, owner-attested). AAP states about half (PMID 31010905).'),
    'p_parent_known': _P(0.6, 'assumption', 'share of INHERITED cases whose affected parent is already diagnosed/aware, so the child is surveilled from birth in both arms. Nobody printed it. Pointers: only 22 of 108 Spanish children (20%) had a known parental history although about 50% of NF1 is inherited (PMID 36717073, open full text read); 3 of 86 children without a known family history turned out to have an unrecognized affected parent (same); Finnish authors say many patients are not identified by the health-care system (PMID 29215653); 33% of affected Dutch adults were treated for NF1-related symptoms before diagnosis (PMID 9208248).'),
    'a_result': _P(0.15, 'assumption', 'years from birth to a confirmed reportable result and the first clinic visit: repo convention RESULT_DAY_US = 34 days (0.09 y) plus a confirmatory test and counseling visit; no NF1-specific turnaround found. If a_susp <= a_result the benefit window is closed and the benefit is zero.'),
    'a_susp': _P(2.0, 'assumption', 'age (years) at which usual care starts ophthalmic NF1 surveillance for a child not known through family. The AAP report recommends eye examination at least annually from the time of diagnosis of NF1 OR SUSPECTED NF1 (PMID 31010905), so this is earlier than the date criteria are met. Anchors, all measuring diagnosis or criteria, not suspicion: mean 4.7 y (median 4 y) in children without a family history (PMID 36717073); 46% of sporadic cases fail NIH criteria at 1 y and 97% meet them by 8 y (PMID 10699117); 35% undiagnosed at age 5 (PMID 9208248); 20-46% diagnosed before age 2 in the literature the Spanish authors cite, 6.5% in their series (PMID 36717073); 66-99% develop 6 or more cafe-au-lait macules in year 1 (same, secondary citation). Suspicion of a macule-bearing infant by a pediatrician is plausible by 6-12 months but not measured.'),
    'opg_onset_span': _P(6.0, 'assumption', 'OPG vision-loss onsets are assumed uniform over birth to this age; OPGs most often develop before 6 years (PMID 31010905); median age at OPG detection 3 y in 826 screened children (PMID 26233602), mean 3.4 y (PMID 26774135). Symptomatic OPG usually diagnosed by 3 y (PMID 10699117).'),
    # --- the one health pathway -------------------------------------------------------------------------------------------------------
    'p_opg': _P(0.18, 'published', '18% of 826 children with NF1 aged 1-9 y screened by MRI at one US center 1990-2010 had an OPG (PMID 26233602); 14.7% of 306 French children (PMID 26774135); 15-20% (PMID 31010905). Tertiary-center, MRI-ascertained: includes indolent tumors.'),
    'p_vloss_opg': _P(0.15, 'derived', 'share of OPG that cause permanent vision loss, read as the share needing therapy: 15% of OPG had radiologic or clinical progression requiring therapy (PMID 26233602); 13% (6 of 45) were treated with chemotherapy for worsening vision, all with residual visual impairment (PMID 26774135); fewer than half develop vision loss or other symptoms (PMID 31010905). Upper range 0.45 is the pre-screening symptomatic share of referred series (35-50%, PMID 29246098).'),
    'avoidable': _P(0.2, 'assumption', 'share of those vision-loss cases that annual eye examination from the result (instead of from usual-care suspicion) averts. NOT MEASURED. For: 0 of 11 screening-detected OPT children had visual loss versus 5 of 13 diagnosed outside screening, small single-center observational, selection bias (PMID 15150770); children with visual deficits at OPG diagnosis declined more than those treated for radiologic progression, MRI screening (PMID 26233602). Against: systematic MRI in 306 children did not change management and chemotherapy did not improve final vision (PMID 26774135); after chemotherapy vision improved in 32%, stable in 40%, declined in 28% (PMID 22474213); the NF1 OPG Task Force recommended against screening MRI and AAP calls neuroimaging optional (PMID 31010905). Guideline position is exam-based surveillance, which is what is modeled. The range includes 0 because the comparative evidence does not exclude it.'),
    'ppv': _P(0.97, 'assumption', 'probability a reported NF1 P/LP call is a true, penetrant NF1 genotype (analytic error and label misclassification). No genotype-first NF1 study found; gene-disease validity is not in doubt, but ClinVar P/LP can include low-penetrance or pigmentary-only alleles (p.Met992del, codon 1809; PMID 31010905) and variants of uncertain classification. Scales benefit only, not cost.'),
    'p_bilateral': _P(0.3, 'assumption', 'share of permanent OPG vision loss that is bilateral (so falls in the better-eye acuity bands of the utility source). Not found; unilateral loss is common with prechiasmatic nerve tumors. Heidary 2020 (PMID 33221469) notes visual-field loss independent of acuity, not a laterality split.'),
    'p_clinical': _P(1.0, 'assumption', 'share of reported carriers with clinically expressed NF1 (the population the OPG risks were measured in); 1 = every carrier, the original structure; set from genotype-first data in the 2026-10-18 research batch'),
    'u_loss_bilateral': _P(0.27, 'proxy_published', 'utility decrement for better-eye acuity 20/200 to no light perception: time-trade-off 0.61 versus 0.88 at 20/20-20/25, 500 adult ophthalmic patients (PMID 12799229); not OPG, not children; a TTO of patients, no NF1-specific preference-based utility found.'),
    'u_loss_unilateral': _P(0.0, 'assumption', 'decrement when only one eye is affected: the source bands by the BETTER-seeing eye (PMID 12799229), so unilateral loss with a normal fellow eye is credited nothing; upper range 0.07 is the 20/30-20/50 band (0.81 vs 0.88).'),
    'a_onset': _P(3.0, 'proxy_published', 'age at which the avoided vision loss would begin and the QALY loss would start accruing: median OPG detection age 3 y (PMID 26233602), mean 3.4 y (PMID 26774135).'),
    'horizon': _P(70.0, 'assumption', 'age to which a lifetime visual decrement is counted. NF1 survival is reduced (death-certificate mean age at death 54.4 vs 70.1 y, PMID 11283797, which describes decedents not life expectancy; hazard ratio 3.10 in Finland, PMID 29215653); US life expectancy 78.4 y is the upper range.'),
    'other_benefit': _P(0.0, 'assumption', 'QALY per not-yet-suspected carrier from earlier blood pressure checks (hypertension signal 20.5% above the 95th percentile at first measurement in a clinic cohort, PMID 26314566), scoliosis/tibial findings, learning-support and school plans from an earlier label (cognitive deficits in 81% of children, PMID 16217056). No source measures an outcome difference from an EARLIER label for any of these (AAP: neuropsychological testing at the first sign of academic concern; PMID 31010905), so the base credits nothing; the range gives them an upper allowance.'),
    'label_harm': _P(0.001, 'assumption', 'one-off QALY harm per reported carrier from the label (anxiety, activity changes, extra visits). Proxy: newborn genomic sequencing randomized trial found no persistent adverse effect on bonding, distress or relationship (PMID 34424265). No NF1-specific study of an early presymptomatic label; Dutch parents stated a preference for early diagnosis (PMID 9208248). Range includes 0.'),
    # --- costs (USD, payer) -----------------------------------------------------------------------------------------------------------
    'visits_per_year': _P(1.0, 'published', 'ophthalmologic examination at least annually from diagnosis or suspected NF1 (PMID 31010905); 6-monthly before age 6 proposed (PMID 25797697), which is the upper range. One pediatric/NF1 clinic visit is paired with each exam.'),
    'exam_cost': _P(124.79, 'assumption', '2024 Medicare national average allowed amount, CPT 92014 established-patient comprehensive eye exam, non-facility, Medicare Physician & Other Practitioners by Geography and Service 2024 (CMS data.cms.gov dataset 6fea9d79-0129-4e4c-b1b8-23cd86a4f435, queried 2026-10-12, no PMID); Medicare adult prices, not commercial or pediatric. Facility-setting 75.05, new-patient 92004 146.41, submitted charge 226.69.', 2024),
    'visit_cost': _P(119.71, 'assumption', '2024 Medicare national average allowed amount, CPT 99214 established-patient visit, non-facility (same CMS dataset and query date, no PMID); a pediatrician/genetics visit paired with the annual exam. 99213 is 85.37; submitted charge 276.45.', 2024),
    'confirm_cost': _P(600.0, 'assumption', 'confirmatory targeted NF1 variant test, counseling and first genetics visit after a positive result. Visit part: CPT 99204 new patient 160.28 (2024 Medicare allowed, same CMS dataset). Test part: no NF1 price was read (the CLFS zip is not downloaded under the brief; the repo CLFS convention would be WV Medicaid / 0.90); assumed 2024 USD.', 2024),
    'p_usual_gt': _P(0.176, 'derived', '19 of 108 Spanish children had the diagnosis confirmed by genetic testing when only pigmentary features were present (17.6%; PMID 36717073, open full text read). Share of unknown-status carriers who would have had a diagnostic NF1 test in usual care.'),
    'gt_cost': _P(1500.0, 'assumption', 'US price of a diagnostic NF1 sequencing plus deletion/duplication work-up that usual care would run; no price read. The generic unlisted molecular code 81479 averaged 2,457.65 allowed in 2024 Medicare data, but it is not an NF1 price and is not used. Assumed 2024 USD.', 2024),
    # --- informational: scale program yield, not per-result value; not read by model() and not ranged ---------------------------------
    'assay_sensitivity': _P(0.84, 'derived', 'short-variant readable share of reportable NF1 P/LP alleles. Comprehensive DNA plus dosage analysis detects a pathogenic variant in about 90% of classic well-characterized patients, 95-97% with RNA sequencing (PMID 34012067, open full text read; AAP quotes 95%, PMID 31010905). Whole-gene microdeletions are 5-11% of NF1 (PMID 34535841; 6 of 103 by MLPA in PMID 42616921: 5.8%) and are not read by short-variant calling: 0.90 - 0.058 = 0.84; low 0.79 = 0.90 - 0.11; high 0.92 = 0.97 - 0.05. Also missed or unreported: intragenic copy-number change, translocations, Alu/LINE insertions, deep-intronic variants, mosaic variants below calling thresholds, and pseudogene-confounded calls.'),
    'uptake': _P(0.72, 'proxy_published', 'consent to genomic newborn screening 72.0% (4,000 of 5,555), GUARDIAN study (PMID 39446378; figure as recorded in the repo MARFAN_BASE entry, not re-opened here). Whether NF1 is on any program gene list was not verified.'),
}


NF1_RANGES = [('manifest', 0.9, 1.0), ('de_novo', 0.30, 0.60), ('p_parent_known', 0.30, 0.95), ('a_result', 0.04, 0.5), ('a_susp', 0.5, 4.7),
          ('opg_onset_span', 3.0, 8.0), ('p_opg', 0.10, 0.20), ('p_vloss_opg', 0.05, 0.45), ('avoidable', 0.0, 0.6), ('ppv', 0.85, 1.0), ('p_clinical', 0.54, 1.0),
          ('p_bilateral', 0.1, 0.6), ('u_loss_bilateral', 0.07, 0.45), ('u_loss_unilateral', 0.0004, 0.07), ('a_onset', 1.0, 6.0),
          ('horizon', 55.0, 78.4), ('other_benefit', 0.0, 0.02), ('label_harm', 0.0, 0.01), ('visits_per_year', 1.0, 2.0),
          ('exam_cost', 75.05, 226.69), ('visit_cost', 61.15, 276.45), ('confirm_cost', 200.0, 2500.0), ('p_usual_gt', 0.05, 0.5),
          ('gt_cost', 500.0, 3000.0)]


NF1_PSA_RANGES = [('manifest', 0.97, 1.0), ('de_novo', 0.35, 0.50), ('p_parent_known', 0.45, 0.8), ('a_result', 0.05, 0.3), ('a_susp', 1.0, 3.5),
              ('opg_onset_span', 4.0, 7.0), ('p_opg', 0.147, 0.20), ('p_vloss_opg', 0.10, 0.25), ('avoidable', 0.0, 0.4), ('ppv', 0.93, 1.0), ('p_clinical', 0.54, 0.85),
              ('p_bilateral', 0.15, 0.5), ('u_loss_bilateral', 0.16, 0.3), ('u_loss_unilateral', 0.0004, 0.05), ('a_onset', 2.0, 4.5),
              ('horizon', 62.0, 75.0), ('other_benefit', 0.0, 0.01), ('label_harm', 0.0, 0.004), ('visits_per_year', 1.0, 1.5),
              ('exam_cost', 90.0, 180.0), ('visit_cost', 85.0, 200.0), ('confirm_cost', 300.0, 1200.0), ('p_usual_gt', 0.1, 0.3),
              ('gt_cost', 800.0, 2500.0)]


NF1_YIELD = (3.705e-04, 3.333e-04, 5.0e-04,
         "Numerator: live births with a germline heterozygous pathogenic NF1 variant (clinical NF1; about 42% de novo); denominator: all live births; "
         "geography: Manchester region, NW England, genetic register 1989-2008 (Evans 2010, PMID 20082463, abstract read, paywalled so owner-attested): "
         "birth incidence 1 in 2,699 = 3.705e-4 (prevalence 1 in 4,560). Low 1 in 3,000 = 3.333e-4 (AAP 'approximately 1 in 3000', PMID 31010905; "
         "'1 in 2,500-3,000' in PMID 42616921). High 1 in 2,000 = 5.0e-4: Finnish authors quote an incidence of about 1 in 2,000 and estimate an age 0-74 "
         "prevalence of 1 in 2,052 (PMID 29215653, abstract read; a quoted/estimated figure, not a birth count). Registry entry '1 in 3k (B)' sits at the low end. "
         "NOT computed from gnomAD/ClinVar: NF1 is fully penetrant, so adult gnomAD is depleted of pathogenic alleles and a ClinVar-keyed allele-frequency "
         "calculation would give only a lower bound; 42% de novo alleles are absent from population databases by construction. This is a clinical-phenotype "
         "incidence used as the genotype frequency; reported carriers per birth = yield x assay sensitivity (0.84) x uptake.")


NF1_SLOT_META = dict(population='child with a reported heterozygous NF1 pathogenic/likely pathogenic result at birth (affected, not a carrier)',
                 intervention='Newborn genomic screen reporting NF1 P/LP short variants, confirmation, and guideline care from the first weeks: annual (6-monthly under 6 y optional) ophthalmologic examination, growth, puberty and blood pressure monitoring, orthopedic and developmental surveillance; screening MRI not recommended; MEK-inhibitor therapy only for symptomatic inoperable plexiform neurofibromas',
                 comparator='Usual care: recognition through cafe-au-lait macules (median diagnosis about 4 y without family history, 1 y with an affected parent) or family history, with ophthalmic surveillance from diagnosis or suspicion',
                 genes=['NF1'], require_tokens=[],
                 conditional_context='whole-gene microdeletions (5-11%), intragenic copy-number change and mosaic NF1 are not read by a short-variant screen; roughly 84% of reportable alleles readable',
                 inheritance='AD')


NF1_PRICE_YEARS = {"exam_cost": 2024, "visit_cost": 2024, "confirm_cost": 2024, "gt_cost": 2024}


NF1_PRICE_YEAR_UNSTATED = ()


def hfi(p):
    """(QALY, TOTAL cost) per child with a reported biallelic ALDOB result. The author's model returns the PAYER cost and keeps the
    household's cost (special foods, vitamin C, folate) in `household()`. The repo's `split()` treats the model's cost as the total and
    subtracts HOUSEHOLD[name] to get the payer cost (the glut1 convention), so the registered function returns payer + household:
    split() then recovers the author's payer cost exactly and charges the individual the author's household cost."""
    q, c = _hfi_payer_model(p)
    return q, c + _hfi_household(p)



# ── ped022 Stickler syndrome (COL2A1 type 1, COL11A1 type 2; AD) ──────────────────────────────────────────────────────────────────
# One model, two gene rows (the hht / gorlin by-gene precedent). The authors' two parameter sets are merged: the shared parameters keep
# their names; the eight that differ by eye-risk class carry a `t2_` prefix for COL11A1 type 2. `share_unrecognised` has the same value in
# both classes and is one parameter (the type-2 reasoning is appended to its basis).
def _stickler_model(p):
    """(QALY, payer cost) per child with a reported result, versus usual care. No household cost falls on the family under full coverage."""
    v = lambda k: p[k]["value"]
    life = v("life_expectancy")
    a_rd = v("age_rd")
    A = annuity(life, start=a_rd)                                     # PV at birth of 1 QALY per year from the age of detachment to death
    d_rd = _disc(a_rd)
    # QALY loss (PV at birth) for a person whose RD ends in vision loss; better-seeing-eye convention
    pp = v("p_poor_eye")
    L_uni = pp * v("d_uni") * A                                      # one eye detached: poor final vision with probability pp, good fellow eye
    L_bil = (pp * pp * v("d_bil") + 2 * pp * (1 - pp) * v("d_uni")) * A    # both eyes detached: both poor / exactly one poor
    # --- outcome probabilities among RISK-BEARING carriers (share pen of reported carriers)
    up, pre, rrr, rrr_f = v("uptake_pro"), v("share_rd_after_pro_age"), v("rrr"), v("rrr_fellow")
    p_rd, p_bil, f_fp = v("p_rd"), v("p_bil"), v("fellow_pro_usual")
    e = up * pre * rrr                                               # share of would-be RD persons rescued by early bilateral prophylaxis
    P1_u = p_rd                                                      # usual care, unrecognized carrier: persons with any RD
    Pb_u = p_rd * p_bil * (1 - f_fp * rrr_f)                         # ... bilateral (fellow eye protected only after the first RD, at rate f_fp)
    P1_s = p_rd * (1 - e)                                            # result at birth: bilateral retinopexy by age_pro for accepting families
    # ... bilateral despite a known carrier state. REVISED 2026-10-12 (review F6): the fellow eye of an accepting child has the SAME prophylaxis
    # as the first eye, so its protection is the primary-prophylaxis effect `rrr`; `rrr_fellow` (Fincham's unilateral arm) belongs only to the
    # post-detachment fellow-eye prophylaxis of usual care (Pb_u). couple_fellow = 0 reproduces the author's draft (rrr_fellow in both places).
    Pb_s = P1_s * p_bil * (1 - up * (rrr if v("couple_fellow") else rrr_f))
    loss_u = P1_u * L_uni + Pb_u * (L_bil - L_uni)
    loss_s = P1_s * L_uni + Pb_s * (L_bil - L_uni)
    u, pen = v("share_unrecognised"), v("pen")
    dq_eye = u * pen * (loss_u - loss_s)
    qaly = dq_eye - v("q_label") - u * up * v("q_pro_harm")
    # --- payer cost (carriers recognized in usual care get the same surveillance and prophylaxis in both arms: not charged)
    c_session = 2 * v("c_pro_eye") + v("c_anesth")                    # bilateral retinopexy under general anesthesia (child)
    surv = up * v("visits_per_year") * v("c_eye_visit") * annuity(life)
    nonocular = v("charge_nonocular") * (up * v("audio_per_year") * v("c_audio_visit") * annuity(life) + v("c_ortho"))
    proph = up * c_session * _disc(v("age_pro"))
    c_rd_eye = v("c_rd_surgery") * v("surg_per_eye")
    eyes_u = P1_u + Pb_u
    eyes_s = P1_s + Pb_s
    avoided = pen * ((eyes_u - eyes_s) * c_rd_eye * d_rd + P1_u * f_fp * v("c_pro_eye") * d_rd)
    cost = v("c_visit_gen") + v("c_confirm_tests") + u * (proph + surv + nonocular - avoided)
    return qaly, cost

_STICKLER_COMMON = {
    "life_expectancy": _P(78.4, "published", "US life expectancy at birth 78.4 years in 2023 (PMID 41661677); the horizon of the model. Stickler life expectancy is not reported (mortality is NOT_FOUND)."),
    "age_pro": _P(5.0, "assumption", "age at which bilateral retinopexy is done after a birth result (PAIRED with share_rd_after_pro_age, not ranged alone); sets only the discounting of the procedure cost and the share of RDs that are still preventable (share_rd_after_pro_age is read at this age). Carpenter 2026 reads 89% of RDs at 5 y or older (PMID 40825394). Usual-care laser prophylaxis median age 9.5 y (IQR 6-13) in a US-style cohort (PMID 34774838)."),
    "p_poor_eye": _P(0.40, "derived", "share of detached eyes with final vision below 20/200 after repair: 1 - 61.1% (eyes without prior prophylaxis reaching 20/200 or better; 68.8% with prophylaxis) = 0.389, rounded to 0.40 (Alshahrani 2016 full text, Saudi tertiary referral center, PMID 26730175). Childhood Stickler RD series cited by Alexander 2022 give about 70% poor (PMID 35885933, primary paper not opened); IRIS registry mean acuity 20/62 at 1 y over all vitreoretinopathy (PMID 36950302)."),
    "d_uni": _P(0.037, "proxy_published", "annual utility decrement of unilateral vision loss with good vision in the fellow eye: 3.7% TTO loss in 35-year-olds with persistent unilateral amblyopia, quoted by van de Graaf 2016 (PMID 27184381; the original measurement paper was not opened). Better-seeing-eye regression (Sharma, PMID 10959467) implies about 0."),
    "d_bil": _P(0.238, "derived", "annual utility decrement of severe bilateral vision loss = 0.888 - 0.65: baseline 0.888 = Sharma 2000 regression U = 0.374 x VA + 0.514 at VA 1.0 (PMID 10959467); 0.65 = mean TTO utility with 20/200-20/400 in the better eye (Brown 2001, PMID 11222340; 0.47 for counting-fingers to light-perception, 0.26 for no light perception in both eyes). Adult ophthalmology-clinic TTO values applied to children and young adults."),
    "q_label": _P(0.005, "assumption", "one-off QALY loss for a carrier label, parental anxiety and activity worry; no Stickler measurement (Stickler adults report chronic pain, fatigue and anxiety, PMID 40891872, but that is disease, not label). Same size as the Marfan row."),
    "q_pro_harm": _P(0.002, "assumption", "QALY loss per prophylaxed child for procedure harm: no serious long-term adverse effects in the Cambridge type 1 and type 2 series (PMID 24793526, PMID 42785481, abstracts); asymptomatic visual-field constriction (about 50 degrees) and transient mydriasis in 5 laser-treated eyes (cited in PMID 35885933); 502 Stickler anesthetics with no major complication, 6.8% needing more than one airway attempt (PMID 31856005)."),
    "uptake_pro": _P(0.69, "proxy_published", "share of diagnosed US children who received laser prophylaxis: 9 of 13 (69%) type I, 11 of 13 (85%) type II, one academic center (Drackley 2025, PMID 39675476, abstract). Applied to families of a reported newborn carrier; also scales surveillance."),
    "fellow_pro_usual": _P(0.20, "assumption", "share of unrecognized carriers in whom the fellow eye is prophylaxed after the first-eye RD under US usual care. Anchors: only 2.5% of eyes in the IRIS Registry vitreoretinopathy cohort had prophylactic laser and fellow-eye detachment followed the first by a mean of 32 days (PMID 36950302); Cambridge national service, unilateral arms 64 prophylaxis of 168 (38%) (PMID 24793526)."),
    "share_unrecognised": _P(0.50, "assumption", "THE REGISTRY QUESTION. Share of carriers NOT recognized (family, Robin sequence/cleft, myopia work-up) before the first RD under US usual care, so that a birth result changes their care. No source measures it. Floors and anchors: sporadic (no family history) 23 of 100 COL2A1 probands (PMID 20179744), of whom about 40% have a cleft repair and so a work-up chance (PMID 37180493); 8 of 26 US children had their first RD before or at prophylaxis (derived from PMID 39675476: type I 5 RD of 13 with 1 after laser, type II 6 of 13 with 2 after laser); Stickler is 'widely under-recognized and under-diagnosed' (PMID 37180493); IRIS 2.5% prophylaxis (PMID 36950302). Derived floor 0.23 x (1 - 0.40) = 0.14 (sporadic probands without a cleft work-up chance); the 0.31 US observation is an inference from the abstract (carriers with RD not after laser may still have had fellow-eye prophylaxis). The base 0.50 is the midpoint of the 0.14-0.90 range and has no source of its own: a labeled assumption."),
    "visits_per_year": _P(1.0, "assumption", "annual dilated retinal examination for a carrier (registry text 'annual retina specialist'; Cambridge/NHS service practice, PMID 37180493); frequency is not trial-based."),
    "audio_per_year": _P(0.5, "assumption", "audiology (comprehensive audiometry plus tympanometry) every 2 years; surveillance cost charged with ZERO credited benefit (newborn hearing screening already finds congenital loss; no study shows genotype-triggered surveillance changes hearing outcome). Hearing loss 62.9% overall, COL2A1 52.2%, COL11A1 82.5% (PMID 23110709)."),
    "charge_nonocular": _P(1.0, "assumption", "switch: 1 = charge audiology surveillance and one pediatric orthopedic assessment with no benefit credited (conservative against screening); 0 = do not charge. Orthopedic assessment is suggested but no outcome change is shown (PMID 40146061); the NHS service text says no joint disease modification exists (PMID 37180493)."),
    "c_visit_gen": _P(160.28, "derived", "genetics consultation: CMS Medicare Physician and Other Practitioners by Geography and Service, national office-setting average allowed amount for CPT 99204 = $160.28 (data.cms.gov dataset 6fea9d79-0129-4e4c-b1b8-23cd86a4f435, queried 2026-10-12, latest release; same 'about 2024' vintage the Marfan row cites). Professional fee only.", 2024),
    "c_confirm_tests": _P(555.60, "proxy_published", "three single-site confirmatory tests (child + 2 parents) at CPT 81403 = $185.20 each, CLFS CY2026, the figure recorded in ped092.json (PDE row, read from a CMS public-use file by an earlier worker, NOT re-read here). 81403 descriptors cover known familial variants; no COL2A1/COL11A1-specific code was read.", 2026),
    "c_eye_visit": _P(124.79, "derived", "comprehensive established-patient eye examination CPT 92014, national office-setting average Medicare allowed amount $124.79 (same CMS dataset, queried 2026-10-12). Professional fee only; fundus photography 92250 ($36.01) and OCT 92134 ($39.77) not added.", 2024),
    "c_pro_eye": _P(994.0, "proxy_published", "Medicare allowable total for CPT 67145 (photocoagulation to prevent retinal detachment), hospital outpatient: professional $583 + facility $411 = $994 per eye (ASC $615), Chang 2014 Table 1, 2013 conversion factor (PMID 24411577). Adult single-eye laser; 360-degree bilateral pediatric work is longer, cryotherapy (CPT 67141) similar; no anesthesia in this line.", 2013),
    "c_anesth": _P(255.0, "proxy_published", "Medicare anesthesia allowable for ophthalmic surgery $255 in the same table (scleral buckle and vitrectomy lines), used as the anesthesia professional fee for one bilateral pediatric session (PMID 24411577); pediatric facility and recovery costs are not in it.", 2013),
    "c_rd_surgery": _P(8206.24, "proxy_published", "day-of-surgery cost $7,852.38 + postoperative visits $353.86 = $8,206.24 for complex pars plana vitrectomy (CPT 67113), University of Michigan time-driven activity-based costing, 2021 (PMID 37399975, PMC11186401 table read). Adult hospital cost; Stickler giant-tear detachments are at least this complex.", 2021),
    "surg_per_eye": _P(1.68, "proxy_published", "mean surgeries per eye within 1 year in children under 18 with hereditary vitreoretinopathy RD, IRIS Registry 2013-2019 (PMID 36950302); a second surgery in 31% of eyes. Stickler-only counts are not separable.", None),
    "c_audio_visit": _P(52.18, "derived", "CPT 92557 ($36.09) + CPT 92567 ($16.09) national office-setting average Medicare allowed amounts (same CMS dataset, queried 2026-10-12).", 2024),
    "c_ortho": _P(160.28, "proxy_published", "one pediatric orthopedic assessment priced as a new-patient visit (CPT 99204, $160.28 above); Rehm 2025 recommends childhood assessment but shows no outcome effect (PMID 40146061).", 2024),
}

_STICKLER_T1 = {
    "age_rd": _P(16.0, "published", "mean age at retinal detachment 16 +/- 13 years in 163 COL2A1 Stickler patients; 11% of detachments before age 5 and 50% before about 17 (individual-patient meta-analysis, PMID 40825394, PMC full text). COL2A1 girls 21.3 y vs boys 10.1 y (PMID 42082323)."),
    "p_rd": _P(0.47, "derived", "229 of 491 COL2A1 Stickler patients had RD = 0.466 (Carpenter 2026 IPD meta-analysis, prophylaxed patients excluded, mean time at risk 20 y so a floor on lifetime risk, but clinic and case-report ascertained so biased upward; authors say the true value is probably lower; PMID 40825394). Untreated Cambridge type 1: 73% (81 of 111, mean age 49, PMID 17675240); pooled all-type prevalence 41.9% (PMID 41110602); 29-65% quoted range (PMID 40825394)."),
    "p_bil": _P(0.50, "published", "50% of genetically confirmed type 1 patients with an RD suffer a second-eye RD within 4 years (Cambridge, quoted in PMID 37180493). Ang: 53 of 81 untreated RD patients bilateral = 0.65 (PMID 17675240); IRIS 36% fellow-eye over >=1 y in all vitreoretinopathies (PMID 36950302); Saudi series 35% (PMID 26730175)."),
    "rrr": _P(0.77, "proxy_published", "OBSERVATIONAL (retrospective cohort comparisons, no randomized trial, hence proxy_published): relative reduction of RD with prophylactic laser in Stickler: RR 0.23 (95% CI 0.13-0.41), 19 of 289 laser eyes (6.6%) vs 40 of 111 untreated eyes (36.0%), 6 retrospective studies, 400 eyes (Camp 2025, PMID 40370211, abstract). Same direction: Cambridge matched bilateral HR 4.97 (2.82-8.78) = 0.80 (PMID 24793526); pooled OR 0.08 (PMID 41110602); EVBL laser 3% vs 73% of eyes (PMID 34774838). ALL comparative evidence is retrospective cohort comparison, NO randomized trial; Ang 2008 and Fincham 2014 are one Cambridge cohort; HTA review: high risk of bias (PMID 21466760). One dissenting series, Alshahrani 2016 (16 of 44 laser-treated eyes detached; no un-detached control group, so uninformative on efficacy, PMID 26730175, full text read)."),
    "rrr_fellow": _P(0.88, "proxy_published", "OBSERVATIONAL (retrospective cohort comparison, no RCT, hence proxy_published): fellow-eye prophylaxis after a first-eye RD: matched unilateral HR 8.36 (3.24-21.57) = 1 - 1/8.36 = 0.88 (Fincham 2014, PMID 24793526); unmatched HR 10.29 = 0.90."),
    "share_rd_after_pro_age": _P(0.89, "derived", "89% (95% CI 83-95%) of 183 reported RDs occurred at age 5 or older; this share of would-be RDs is still preventable if bilateral prophylaxis is done by age 5 (PMID 40825394). Khanna's median RD age is 11 (IQR 7-18, PMID 34774838), Borella's COL2A1 boys 10.1 +/- 5.7 y (PMID 42082323)."),
    "pen": _P(1.0, "derived", "share of reported COL2A1 NMD carriers who carry the type 1 vitreous/RD-risk phenotype = min(1, expected clinical type 1 / reported genotype frequency) = min(1, 0.8 x 4.58e-5 / 3.09e-5) = min(1, 1.18) = 1.0; 4.58e-5 = Rehm 2025, 4 of 87,378 births = 1 in 21,844 (PMID 40146061, 4 cases); COL2A1 share 80% (PMID 35885933); 3.09e-5 = own gnomAD yield. Not a genotype-first penetrance study (none exists)."),
}

_STICKLER_T2 = {
    "age_rd": _P(18.0, "published", "mean age at retinal detachment 18 +/- 15 years in 27 COL11A1 Stickler patients (PMID 40825394, full text); COL11A1 shows no sex difference in age of RD (PMID 42082323)."),
    "p_rd": _P(0.28, "derived", "51 of 182 COL11A1 Stickler patients had RD = 0.280 (Carpenter 2026, PMID 40825394; relative risk vs COL2A1 0.56 = 1/1.78, 95% CI 0.41-0.77). Clinic/case-report ascertained, so biased upward. Pediatric US series 6 of 13 type II (46%, PMID 39675476, includes prophylaxed); Boysen systematic review 38% (13 of 34, PMID 32316871)."),
    "p_bil": _P(0.50, "proxy_published", "type 1 value carried over: no type 2 second-eye interval was found (COL11A1 RD second-eye risk is NOT_FOUND). Fleet 2026: 34 unilateral-RD controls and 12 unilateral-prophylaxis patients among 197 type 2 patients (PMID 42785481, abstract)."),
    "rrr": _P(0.70, "proxy_published", "OBSERVATIONAL (retrospective cohort comparison, no RCT, hence proxy_published): type 2 Cambridge protocol: matched bilateral HR 3.3 (95% CI 1.0-10.7) = 1 - 1/3.3 = 0.70; unmatched HR 5.7 (2.0-16.2) = 0.82; 197 patients, retrospective, UK national service (Fleet 2026, PMID 42785481, abstract; full text paywalled). The matched CI reaches HR 1.0. Laser series in type 2: 0 of 5 eyes detached (cited in PMID 35885933), 2 unilateral RDs after laser in 11 treated children (PMID 39675476)."),
    "rrr_fellow": _P(0.90, "proxy_published", "OBSERVATIONAL (retrospective cohort comparison, no RCT, hence proxy_published): type 2 unilateral arm HR 10.1 (1.3-78.1) = 1 - 1/10.1 = 0.90, 12 prophylaxis vs 34 control patients (PMID 42785481, abstract); CI lower bound 1.3."),
    "share_rd_after_pro_age": _P(0.89, "proxy_published", "pooled COL2A1 + COL11A1 age distribution (89%, 95% CI 83-95%, 183 RDs; PMID 40825394): no COL11A1-only distribution is printed."),
    "uptake_pro": _P(0.85, "proxy_published", "11 of 13 (85%) type II children received laser, one US academic center (PMID 39675476, abstract)."),
    "pen": _P(0.56, "derived", "expected clinical type 2 / reported genotype frequency = 0.15 x 4.58e-5 / 1.23e-5 = 0.56 (COL11A1 is 10-20% of Stickler, PMID 40825394; 4.58e-5 = Rehm 1 in 21,844, PMID 40146061; 1.23e-5 = own gnomAD yield of the type-2 class EXCLUDING c.1245+1G>A, see YIELD). With the unexcluded allele the ratio would be 0.09."),
    "share_unrecognised": _P(0.50, "assumption", "same labeled assumption as COL2A1; type 2 is the more easily missed class (no cleft/PRS in most: Robin sequence 1.5% vs 13%, cleft repair 25% vs 40%, PMID 37180493; myopia high but beaded vitreous needs slit-lamp; undiagnosed children seen by an ophthalmologist were more often COL11A1, 6 of 12, PMID 33951325)."),
}

_STICKLER_RC = [("life_expectancy", 70.0, 85.0), ("p_poor_eye", 0.2, 0.7), ("d_uni", 0.0, 0.10), ("d_bil", 0.08, 0.62),
       ("q_label", 0.0, 0.03), ("q_pro_harm", 0.0, 0.02), ("fellow_pro_usual", 0.025, 0.8), ("share_unrecognised", 0.14, 0.90),
       ("visits_per_year", 0.5, 2.0), ("audio_per_year", 0.0, 1.0), ("charge_nonocular", 0.0, 1.0), ("c_visit_gen", 100.0, 400.0),
       ("c_confirm_tests", 300.0, 3000.0), ("c_eye_visit", 80.0, 400.0), ("c_pro_eye", 400.0, 3000.0), ("c_anesth", 150.0, 1500.0),
       ("c_rd_surgery", 3000.0, 20000.0), ("surg_per_eye", 1.0, 3.0), ("c_audio_visit", 30.0, 150.0), ("c_ortho", 100.0, 600.0)]

_STICKLER_RANGES_BY_CLASS = {
    "COL2A1_type1": _STICKLER_RC + [("age_rd", 8.0, 25.0), ("p_rd", 0.20, 0.73), ("p_bil", 0.30, 0.70), ("rrr", 0.0, 0.92), ("rrr_fellow", 0.0, 0.96),
                            ("share_rd_after_pro_age", 0.50, 0.95), ("uptake_pro", 0.30, 1.0), ("pen", 0.50, 1.0)],
    "COL11A1_type2": _STICKLER_RC + [("age_rd", 8.0, 28.0), ("p_rd", 0.10, 0.46), ("p_bil", 0.20, 0.70), ("rrr", 0.0, 0.92), ("rrr_fellow", 0.0, 0.96),
                             ("share_rd_after_pro_age", 0.50, 0.95), ("uptake_pro", 0.30, 1.0), ("pen", 0.20, 1.0)],
}

_STICKLER_PC = [("p_poor_eye", 0.30, 0.60), ("d_uni", 0.01, 0.06), ("d_bil", 0.12, 0.40), ("q_label", 0.0, 0.015), ("q_pro_harm", 0.0, 0.008),
       ("fellow_pro_usual", 0.05, 0.50), ("share_unrecognised", 0.31, 0.75), ("visits_per_year", 0.5, 1.5), ("audio_per_year", 0.0, 0.5),
       ("c_pro_eye", 600.0, 1800.0), ("c_anesth", 200.0, 800.0), ("c_rd_surgery", 5000.0, 12000.0), ("surg_per_eye", 1.2, 2.2)]

_STICKLER_PSA_BY_CLASS = {
    "COL2A1_type1": _STICKLER_PC + [("age_rd", 11.0, 21.0), ("p_rd", 0.35, 0.65), ("p_bil", 0.35, 0.65), ("rrr", 0.59, 0.89), ("rrr_fellow", 0.69, 0.95),
                            ("share_rd_after_pro_age", 0.80, 0.95), ("uptake_pro", 0.50, 0.95), ("pen", 0.75, 1.0)],
    "COL11A1_type2": _STICKLER_PC + [("age_rd", 12.0, 24.0), ("p_rd", 0.15, 0.40), ("p_bil", 0.30, 0.65), ("rrr", 0.25, 0.85), ("rrr_fellow", 0.40, 0.95),
                             ("share_rd_after_pro_age", 0.75, 0.95), ("uptake_pro", 0.50, 0.95), ("pen", 0.30, 1.0)],
}

_STICKLER_YIELD_TEXT = ("BIRTH genotype frequency of the REPORTED eye-risk genotypes, heterozygous carriers per live birth (AD; numerator = carriers of ClinVar "
    "Pathogenic/Likely pathogenic variants with >=1 review star that carry a Stickler or Marshall trait label, present in gnomAD v4 "
    "(exome + genome, GRCh38, filters empty), carriers = 2 x sum of per-variant AC/AN; denominator = gnomAD v4 individuals, pooled ancestry, mostly "
    "adults of European ancestry, NOT a US birth cohort; own GraphQL API calls 2026-10-12 and ClinVar E-utilities trait lookup of 265 variation IDs the same day). "
    "COL2A1 type 1 class = stop-gained, frameshift and canonical splice variants (NMD-predicted; >90% of COL2A1 Stickler mutations, PMID 20179744): "
    "12 variants, 3.093e-5 (1 in 32,328). COL11A1 type 2 class = Stickler/Marshall-labeled splice, in-frame and missense variants (the dominant-negative "
    "mechanism) EXCLUDING c.1245+1G>A: 7 variants, 1.233e-5 (1 in 81,095). c.1245+1G>A (gnomAD AC 61, AN 1.61 million, 54 non-Finnish European) alone "
    "adds 7.56e-5 (1 in 13,200): that single allele is 1.65-fold more frequent than the whole all-type Stickler incidence (4.58e-5), 2.8- to 16-fold the "
    "expected clinical type 2 range (about 4.6e-6 to 2.7e-5) and 6.1-fold the class yield below (CORRECTED 2026-10-12 from the draft's '3.5-fold' and '5.8-fold', "
    "which the review found did not follow from these numbers; the conclusion is unchanged), so it cannot be a fully penetrant type 2 allele; if the engine is not given a variant-level hold it will report these carriers as 'Stickler type 2' "
    "with an unknown (NOT_FOUND) RD risk, and the COL11A1 class frequency becomes 8.80e-5 (1 in 11,370). Stop/frameshift COL11A1 alleles "
    "(4.26e-5) are not type 2 alleles (recessive fibrochondrogenesis carriers) and are excluded. Combined base = 4.33e-5 (1 in 23,100). "
    "Low = 0.8 x Rehm lower exact Poisson bound 1.25e-5 for COL2A1 plus 0.1 x Rehm point 4.58e-5 for COL11A1 = 1.46e-5. High = 0.8/7,500 + 0.2/7,500 "
    "= 1.33e-4 (the 1 in 7,500-9,000 figure quoted from GeneReviews, primary source not opened). Clinical phenotype incidences, listed apart and not pooled: "
    "1 in 21,844 (Rehm 2025, 4 of 87,378 Cambridge births 2000-2016, exact 95% CI 1 in 80,200 to 1 in 8,530, PMID 40146061); Robin sequence 1 in 5,250 "
    "UK/Ireland x Stickler 12% of RS = 1 in 43,700 (PMID 37369383). US-ancestry-weighted gnomAD cross-check (CDC 2023 births weights): COL2A1 2.29e-5, "
    "COL11A1 1.02e-5 (sparse counts: zero carriers in amr/afr).")

STICKLER_YIELD_BY_CLASS = {
    "COL2A1_type1": (3.093e-05, 1.0e-05, 1.07e-04, "COL2A1 NMD-class Stickler-labeled P/LP carriers, gnomAD v4 pooled (see YIELD); low = 0.8 x 1.25e-5 (Rehm lower exact bound); high = 0.8 / 7,500"),
    "COL11A1_type2": (1.233e-05, 4.6e-06, 2.67e-05, "COL11A1 Stickler/Marshall-labeled splice/in-frame/missense P/LP carriers excluding c.1245+1G>A (see YIELD); low = 0.1 x 4.58e-5; high = 0.2 / 7,500; including c.1245+1G>A the reported frequency is 8.80e-5"),
}

STICKLER_YIELD = (4.326e-05, 1.46e-05, 1.33e-04, _STICKLER_YIELD_TEXT)

STICKLER_SLOT_META = dict(
    population="newborns with a reported ClinVar Pathogenic/Likely pathogenic COL2A1 (NMD-predicted truncating or canonical-splice) or COL11A1 (splice/in-frame, Stickler type 2 label) variant; COL11A2 (type 3, no eye disease) not valued",
    intervention="bilateral 360-degree retinal prophylaxis (laser or cryotherapy) before age about 5, annual retinal examination, and cascade testing after a genomic result",
    comparator="US usual care: recognition through family history, Robin sequence/cleft work-up or myopia, otherwise at the first retinal detachment with prophylaxis of the fellow eye in a minority; no randomized evidence for prophylaxis",
    genes=["COL2A1", "COL11A1"],
    require_tokens=["STICKLER", "MARSHALL"],
    conditional_context="COL2A1 row only for NMD-predicted truncating or canonical-splice alleles (triple-helix glycine missense records carry SEDC/Kniest labels and are visible at birth); COL11A1 row only for non-truncating (splice, in-frame, missense) alleles and with a variant-level hold on c.1245+1G>A. ClinVar trait lists are merged across submitters, so a name-based token cannot separate these: a consequence gate (as activating_only) is needed",
    inheritance="AD",
)

STICKLER_PRICE_YEARS = {"c_visit_gen": 2024, "c_confirm_tests": 2026, "c_eye_visit": 2024, "c_pro_eye": 2013, "c_anesth": 2013, "c_rd_surgery": 2021,
               "c_audio_visit": 2024, "c_ortho": 2024}

STICKLER_PRICE_YEAR_UNSTATED = ()

_STICKLER_T2_KEYS = ("age_rd", "p_rd", "p_bil", "rrr", "rrr_fellow", "share_rd_after_pro_age", "uptake_pro", "pen")


def _stickler_build_base() -> dict:
    base = {k: dict(v) for k, v in _STICKLER_COMMON.items()}
    base.update({k: dict(v) for k, v in _STICKLER_T1.items()})
    base["share_unrecognised"]["basis"] += " COL11A1 type 2, same value: " + _STICKLER_T2["share_unrecognised"]["basis"]
    for k in _STICKLER_T2_KEYS:
        base["t2_" + k] = dict(_STICKLER_T2[k])
    for gene, key in (("COL2A1_type1", "yield_col2a1"), ("COL11A1_type2", "yield_col11a1")):
        y = STICKLER_YIELD_BY_CLASS[gene]
        base[key] = _P(y[0], "derived", y[3] + "; own gnomAD GraphQL API calculation 2026-10-12; the clinical type 1 / type 2 incidence it is paired with is Rehm 2025 (PMID 40146061). "
                       "Read only by the yield-weighted top-line mean (the per-gene rows do not read it).")
    return base


STICKLER_BASE = _stickler_build_base()


def _stickler_view(p, prefix: str) -> dict:
    """The parameter dict of one eye-risk class: the shared parameters plus that class's own (prefixed) ones."""
    v = dict(p)
    if prefix:
        for k in _STICKLER_T2_KEYS:
            v[k] = p[prefix + k]
    return v


def stickler_col2a1(p):
    return _stickler_model(_stickler_view(p, ""))


def stickler_col11a1(p):
    return _stickler_model(_stickler_view(p, "t2_"))


def stickler(p):
    """Yield-weighted per-carrier QALY and cost across the two classes: a reporting average that no engine row prices."""
    y1, y2 = p["yield_col2a1"]["value"], p["yield_col11a1"]["value"]
    q1, c1 = stickler_col2a1(p)
    q2, c2 = stickler_col11a1(p)
    w = y1 / (y1 + y2)
    return w * q1 + (1 - w) * q2, w * c1 + (1 - w) * c2


def _stickler_class_ranges(table, cls, prefix, n_common):
    return [((prefix + k) if prefix else k, lo, hi) for k, lo, hi in table[cls][n_common:]]


STICKLER_RANGES = (_STICKLER_RC + _stickler_class_ranges(_STICKLER_RANGES_BY_CLASS, "COL2A1_type1", "", len(_STICKLER_RC))
                   + _stickler_class_ranges(_STICKLER_RANGES_BY_CLASS, "COL11A1_type2", "t2_", len(_STICKLER_RC))
                   + [("yield_col2a1", 1.0e-05, 1.07e-04), ("yield_col11a1", 4.6e-06, 2.67e-05)])
STICKLER_PSA_RANGES = (_STICKLER_PC + _stickler_class_ranges(_STICKLER_PSA_BY_CLASS, "COL2A1_type1", "", len(_STICKLER_PC))
                       + _stickler_class_ranges(_STICKLER_PSA_BY_CLASS, "COL11A1_type2", "t2_", len(_STICKLER_PC))
                       + [("yield_col2a1", 2.29e-05, 3.093e-05), ("yield_col11a1", 1.02e-05, 1.233e-05)])


# ── REVISIONS OF THE COL2A1 ROW (2026-10-12), after the independent review (docs/research/pediatric/wave1/ped022/review.md) ──────────────
#: What changes, and why; everything else is the author's. The author's draft is reproduced exactly by `STICKLER_AUTHORED_OVERRIDES`
#: (tests/unit/test_pediatric_wave1_2026_10_12.py).
#: F1/F4  the engine gate admits loss-of-function alleles whatever their ClinVar trait list names (`lof_only`), so the yield and the
#:        penetrance are re-derived on exactly that population (below), not on the Stickler-labeled half of it.
#: F6     rrr_fellow is coupled to rrr in the screened arm (`couple_fellow`).
#: F5     the PSA is widened to the stated floors (share_unrecognised 0.14, pen 0.5).
#: F9     c_confirm_tests is owner-attested (above); c_rd_surgery is a hospital cost, not a payer payment; d_uni is secondhand.
STICKLER_AUTHORED_OVERRIDES = {"pen": 1.0, "yield_col2a1": 3.093e-05, "couple_fellow": 0.0}

#: THE RE-DERIVED COL2A1 YIELD (own calculation 2026-10-12; every query and the variant table are in
#: docs/research/pediatric/wave1/ped022/). Population = what `lof_only` admits: ClinVar Pathogenic / Likely pathogenic / Pathogenic-Likely
#: pathogenic, >= 1 review star, admitted by `econ.modeled_total._lof_evidence` (a non-empty ClinVar MC must name a truncating consequence; with an
#: empty MC the VCF indel's length change must not be a multiple of 3), in the engine's distilled table clinvar_plp_grch38.tsv.gz (2026-09-28 release): 605 COL2A1 rows,
#: of which 54 are present in gnomAD v4 (all 54 matched on the exact VCF key, 18 of them indels). Carriers = 2 x sum over those variants of
#: (exome + genome allele count) / (exome + genome allele number) within each gnomAD ancestry group (a dataset with no record contributes the gene's
#: median allele number for that group and zero carriers; an allele on a record with a non-empty gnomAD filter is not counted, as in every
#: other registry yield), weighted by 2023 US births by maternal race / Hispanic origin (CDC NCHS VSRR No. 35 Table 2; the weights of the other
#: researched models). 27 alleles. Poisson 95% limits on 27 alleles scale it to 1.749e-5 .. 3.862e-5.
STICKLER_COL2A1_YIELD = 2.6542e-05
STICKLER_COL2A1_YIELD_LOW = 1.7491e-05
STICKLER_COL2A1_YIELD_HIGH = 6.06e-05          # the author's any-label count: not reproduced (a per-variant AC/AN that divides a genome-only singleton by the genome allele number inflates it)
STICKLER_T1_INCIDENCE = 0.8 * 4.58e-05         # 0.8 = COL2A1 share (PMID 35885933) x Rehm 2025 all-type incidence 4 of 87,378 births (PMID 40146061)
_STICKLER_PEN = min(1.0, STICKLER_T1_INCIDENCE / STICKLER_COL2A1_YIELD)

STICKLER_BASE["yield_col2a1"] = _P(STICKLER_COL2A1_YIELD, "derived", (
    "BIRTH genotype frequency of the population the lof_only gate admits: COL2A1 ClinVar P/LP, >= 1 star, loss-of-function consequence; 54 of 605 such "
    "rows are in gnomAD v4; 27 alleles (filters empty), carriers = 2 x sum(AC/AN) joint exome + genome within each ancestry group, weighted by 2023 US "
    "births (CDC NCHS VSRR No. 35 Table 2) = 2.654e-5 (1 in 37,700); pooled unweighted 3.387e-5, all filters 3.770e-5 (US-weighted 3.923e-5); Poisson 95% "
    "on 27 alleles 1.749e-5 to 3.862e-5. Own gnomAD GraphQL API calls and the engine's distilled ClinVar table, 2026-10-12 (variant table: "
    "docs/research/pediatric/wave1/ped022/col2a1_lof_variants.csv). The draft's 3.093e-5 counted the Stickler-labeled half of the class only; the "
    "review's 5.17e-5 and the draft's 6.06e-5 any-label counts could not be reproduced from the same ClinVar and gnomAD records (a per-variant "
    "AC/AN that divides a genome-only singleton by the genome allele number would inflate it about tenfold; the draft's list was not shipped). Paired with the clinical type 1 incidence of Rehm 2025 (PMID 40146061). Read only by the "
    "yield-weighted top-line mean and by the pen derivation. [web:gnomad-v4]"))
STICKLER_BASE["pen"] = _P(_STICKLER_PEN, "derived", (
    "share of reported COL2A1 loss-of-function carriers who carry the type 1 vitreous / retinal-detachment-risk phenotype = min(1, expected clinical "
    "type 1 / reported genotype frequency) = min(1, 0.8 x 4.58e-5 / 2.654e-5) = min(1, 1.38) = 1.0. 4.58e-5 = Rehm 2025, 4 of 87,378 births = 1 in 21,844 "
    "(PMID 40146061; exact 95% interval 1.25e-5 to 1.17e-4); 0.8 = COL2A1 share of Stickler (PMID 35885933); 2.654e-5 = the yield re-derived on the "
    "gated population. The cap binds: adult gnomAD loss-of-function carriers are no more frequent than clinical type 1, which near-complete penetrance "
    "predicts. Implied pen at other yield counts: 1.00 (pooled, filters empty 3.387e-5), 0.97 (pooled, all filters 3.770e-5), 0.93 (US-weighted, all "
    "filters 3.923e-5), 0.71 (the review's 5.17e-5), 0.60 (the draft's any-label 6.06e-5); at Rehm's lower interval bound over the upper yield limit "
    "0.8 x 1.25e-5 / 3.862e-5 = 0.26. Not a genotype-first penetrance study (none exists); the numerator is a UK 4-case incidence and the denominator a "
    "US-weighted adult gnomAD frequency."))
STICKLER_BASE["couple_fellow"] = _P(1.0, "assumption", (
    "STRUCTURAL SWITCH, not ranged: 1 = in the screened arm the fellow eye of an accepting child is protected by the same prophylaxis as the first eye, "
    "so its protection is `rrr` (review F6); 0 = the author's draft, which applied rrr_fellow (Fincham's post-detachment unilateral arm) there too."))
STICKLER_BASE["rrr_fellow"]["basis"] += " After the review it applies only to post-detachment fellow-eye prophylaxis in usual care (fellow_pro_usual)."
STICKLER_BASE["c_rd_surgery"]["basis"] += (" This is a hospital COST (time-driven activity-based costing), not a payer payment: the same institution's Medicare facility "
                                           "payment for complex PPV was $4,935.14 (abstract); the one-way range 3,000-20,000 covers it, and a lower price favors the usual-care arm.")
STICKLER_BASE["d_uni"]["basis"] += " SECONDHAND: the 3.7% is quoted from an earlier measurement paper that was not opened; the cited abstract itself prints only bilateral-impairment values."
STICKLER_BASE["share_unrecognised"]["basis"] += (" PSA lower bound widened to the one-way floor 0.14 (review F5): at u = 0.14 and the base pen the payer net monetary "
                                                 "benefit is negative (see notes.md), so the sign is a labeled assumption.")

STICKLER_RANGES = [("pen", 0.25, 1.0) if r[0] == "pen" else ("yield_col2a1", STICKLER_COL2A1_YIELD_LOW, STICKLER_COL2A1_YIELD_HIGH) if r[0] == "yield_col2a1" else r
                   for r in STICKLER_RANGES]
STICKLER_PSA_RANGES = [("pen", 0.5, 1.0) if r[0] == "pen" else ("share_unrecognised", 0.14, 0.75) if r[0] == "share_unrecognised"
                       else ("yield_col2a1", STICKLER_COL2A1_YIELD_LOW, 3.862e-05) if r[0] == "yield_col2a1" else r for r in STICKLER_PSA_RANGES]
STICKLER_YIELD = (STICKLER_COL2A1_YIELD + 1.233e-05, STICKLER_COL2A1_YIELD_LOW + 4.6e-06, STICKLER_COL2A1_YIELD_HIGH + 2.67e-05,
                  "Combined top-line yield = COL2A1 loss-of-function class + COL11A1 type-2 class, each per live birth. COL2A1: " +
                  STICKLER_BASE["yield_col2a1"]["basis"] + " COL11A1 (held, not re-derived): the draft's figure below. " + _STICKLER_YIELD_TEXT)


# ── LABEL REPAIRS (2026-10-12): citations the repo's guards require; no number changes ───────────────────────────────────────────────
#: The authors cited Medicare fee data, the DailyMed labels and a repo evidence file in words. The repo's guard (every published / derived
#: / proxy parameter names a PMID or a [web:...] source that resolves in citations.json) needs a token; each token below is appended to the
#: parameter's basis, and the web sources are registered in tools/build_pediatric_citations.py. Values, tiers and price years are untouched.
def _cite_tokens(base: dict, name: str, *tokens: str, note: str = "") -> None:
    base[name]["basis"] += (" " + note if note else "") + " " + " ".join(f"[{t}]" for t in tokens)


_CMS_BY_SERVICE = "web:cms-physician-by-service-2024"
_CMS_RATES_MD = "web:repo-cms-rates-md"
_cite_tokens(STICKLER_BASE, "c_visit_gen", _CMS_BY_SERVICE)
_cite_tokens(STICKLER_BASE, "c_eye_visit", _CMS_BY_SERVICE)
_cite_tokens(STICKLER_BASE, "c_audio_visit", _CMS_BY_SERVICE)
_cite_tokens(STICKLER_BASE, "c_confirm_tests", "web:cms-clfs-2026", note="Owner-attested: the CLFS amount was not re-read for this model.")
_cite_tokens(PCD_BASE, "c_visit", _CMS_RATES_MD)
_cite_tokens(PCD_BASE, "c_new_visit", _CMS_RATES_MD)
_cite_tokens(PCD_BASE, "c_phase_parents", "web:cms-clfs-2026")
_cite_tokens(PCD_BASE, "c_panel", _CMS_RATES_MD, "web:cms-clfs-2026")
_cite_tokens(NF2_BASE, "cost_confirm", "web:cms-clfs-2026")
for _k in ("cost_counsel", "cost_visit", "cost_audiology", "cost_eye_exam"):
    _cite_tokens(NF2_BASE, _k, _CMS_BY_SERVICE)
_cite_tokens(NF2_BASE, "cost_brain_mri", "web:cms-opps-2026-addendum-b", "web:cms-pfs-2026-mirror")
_cite_tokens(GAUCHER_BASE, "lead_ref_child", note="Arithmetic on a_u_child (PMID 41821052) and a_s_child (PMID 38248631).")
_cite_tokens(ALAGILLE_BASE, "c_ibat_year", "web:dailymed-livmarli")
_cite_tokens(ALAGILLE_BASE, "ibat_label_age", "web:dailymed-livmarli")
_cite_tokens(ALAGILLE_BASE, "c_baseline_eval", _CMS_BY_SERVICE)


# ── RANGES ON PARAMETERS THE FUNCTION NEVER READS ────────────────────────────────────────────────────────────────────────────────────
#: Round 2 removed the ranges on `uptake` / `sens_short_variant` for hht, gorlin and otc for the same reason: a one-way range on a
#: parameter the function does not read is a flat tornado row that dilutes the variance shares (tests/unit/test_pediatric_models.py,
#: test_every_ranged_parameter_moves_the_output). HFI's `assay_sensitivity` and `uptake` scale the program yield, not the per-result
#: value; they stay in HFI_BASE as informational parameters, unranged.
HFI_RANGES = [r for r in HFI_RANGES if r[0] not in ("assay_sensitivity", "uptake")]
HFI_PSA_RANGES = [r for r in HFI_PSA_RANGES if r[0] not in ("assay_sensitivity", "uptake")]
#: Alagille's author kept the scenario-only parameters (brain vascular surveillance, an IBAT inhibitor before pruritus, the Kasai day
#: ceiling) ranged "so the ends of the range can be run". At the base case their shares are zero, so they cannot move the output; the
#: three scenarios below are those runs, which makes them live (the guard counts a parameter live if it moves the output in any scenario).
ALAGILLE_SCENARIOS = {
    "brain vascular surveillance for every cholestatic carrier": {"vasc_surveillance_share": 1.0},
    "IBAT inhibitor started before pruritus in every cholestatic carrier (off label)": {"ibat_pre_share": 1.0},
    "late result (day 90): Kasai day ceiling matters": {"result_day": 90.0},
}


# ── VERDICTS (independent reviews, 2026-10-12; the project's round-3 rule) ─────────────────────────────────────────────────────────────
#: A held row stays in the registry as `modelled_not_wired` with its reason and its full output (research record); no engine row is
#: built from it (pediatric_registry_values.build reads only status validated / modeled). Held rows also carry no conditional_context:
#: nothing is priced, so there is no context to state.
HFI_SLOT_META.update(status="modelled_not_wired", conditional_context="", not_wired_reason=(  # decision D-005
    "the sign of the result turns on the unmeasured yearly utility loss of the fructose-free diet (u_diet 0.01, range 0 to 0.09, "
    "break-even 0.045); the share of reported children who present (p_present 0.598, derived from Finnish registry counts) no "
    "longer turns it: the result stays positive down to the bottom of its range (0.29) in 2026 dollars; the only fatality rate is "
    "one 1978 hospital series (4 of 15); kept as research, not priced"))
NF2_SLOT_META.update(status="modelled_not_wired", conditional_context="", not_wired_reason=(
    "the whole benefit is one unmeasured parameter, effect_per_year (share of the NF2 burden removed per year of earlier detection; no "
    "comparative study; range includes 0), capped by an assumed effect_cap; at zero the QALY is -0.007 and the payer cost positive; kept as "
    "research, not priced"))
GAUCHER_SLOT_META.update(status="modelled_not_wired", conditional_context="", not_wired_reason=(
    "the benefit rests on four labeled assumptions with zero in range (d_sym, s_avoid, s_avoid_ad, loss_irrev_qaly); with them at zero "
    "the QALY is -0.22 and the payer cost positive, and the payer cost at base is $217,000 per child (enzyme replacement from first signs); "
    "kept as research, not priced"))
PCD_SLOT_META.update(status="modelled_not_wired", conditional_context="", not_wired_reason=(
    "the benefit is an assumed causal weight (w_causal 0.5, range from 0) on one observational age-at-diagnosis contrast that a larger "
    "cohort contradicts, and the base QALY is negative (-0.10) because of a treatment-burden proxy (a CF airway-clearance disutility) that "
    "the model does not net against the benefit; at w_causal 0 the QALY is -0.13; kept as research, not priced"))
ALAGILLE_SLOT_META.update(status="modelled_not_wired", conditional_context="", not_wired_reason=(
    "assumption-only: the credited QALY is the product of three assumed inputs (w_kasai, p_avoid_kasai, p_nc) on a confounded "
    "observational hazard ratio (GALA HR 3.2) and is negative at w_kasai 0 or hr_kasai 1; the payer sign turns inside seven ranges and is "
    "at break-even on the repo's own JAG1/NOTCH2 Alagille reading gate (truncating/splice JAG1, NOTCH2 c.4756del); no max_age, so an "
    "older child would receive the newborn Kasai value; kept as research, not priced"))
NF1_SLOT_META.update(status="modelled_not_wired", conditional_context="", not_wired_reason=(
    "assumption-only: the one credited pathway (permanent optic-pathway-glioma vision loss averted by eye examination from the result "
    "instead of from usual-care suspicion) is scaled by `avoidable`, which nobody measured (assumed 0.2, range from 0); at zero the QALY "
    "is -0.001; kept as research, not priced"))
STICKLER_SLOT_META.update(status="modeled", conditional_context="", not_wired_reason=None,
    population="newborns with a reported ClinVar Pathogenic/Likely pathogenic loss-of-function COL2A1 variant (stop-gained, frameshift, canonical splice, start-lost: Stickler type 1, haploinsufficiency); COL11A1 type 2 and COL11A2 type 3 are not valued",
    # the draft's require_tokens (STICKLER, MARSHALL) are a no-op for COL2A1 and COL11A1: the engine reads tokens only for _SHARED_GENES. They are dropped
    # so the row does not claim a gate it lacks; the gate is the consequence (lof_only).
    require_tokens=[], lof_only=True, max_age=1.0,
    age_refusal_reason=("for a child past infancy, none: valued for a result at birth: the value assumes bilateral retinal prophylaxis by age 5, and about "
                        "half of retinal detachments happen by age 17, so the newborn value is not shown for an older child"),
    gene_not_wired={"COL11A1": (
        "no engine gate can admit the dominant-negative type-2 class: without one the row fires on every COL11A1 P/LP carrier (about 3.1e-4 per birth in "
        "gnomAD v4, of which about 84% are stop/frameshift alleles or c.1245+1G>A, which the model's own derivation excludes and which have no measured "
        "retinal-detachment risk), and the loss-of-function gate would also refuse the canonical-splice alleles that are the core of the class; pen 0.56 "
        "rests on a 4-case incidence and the only efficacy study's matched interval reaches HR 1.0; kept as research, not priced")},
    top_line_note="yield-weighted mean of COL2A1 type 1 and COL11A1 type 2, a reporting average that no row prices; uncertainty is for that average")

# ── registration into econ.pediatric_models ───────────────────────────────────────────────────────────────────────────────────────
#: (name, function, base, registry rank = ped number, yield, one-way ranges, PSA ranges, slot meta, price years, unstated price years)
_WAVE1 = (
    ("hfi", hfi, HFI_BASE, 50, HFI_YIELD, HFI_RANGES, HFI_PSA_RANGES, HFI_SLOT_META, HFI_PRICE_YEARS, HFI_PRICE_YEAR_UNSTATED),
    ("stickler", stickler, STICKLER_BASE, 22, STICKLER_YIELD, STICKLER_RANGES, STICKLER_PSA_RANGES, STICKLER_SLOT_META,
     STICKLER_PRICE_YEARS, STICKLER_PRICE_YEAR_UNSTATED),
    ("pcd", pcd, PCD_BASE, 23, PCD_YIELD, PCD_RANGES, PCD_PSA_RANGES, PCD_SLOT_META, PCD_PRICE_YEARS, PCD_PRICE_YEAR_UNSTATED),
    ("nf2", nf2, NF2_BASE, 68, NF2_YIELD, NF2_RANGES, NF2_PSA_RANGES, NF2_SLOT_META, NF2_PRICE_YEARS, NF2_PRICE_YEAR_UNSTATED),
    ("gaucher", gaucher, GAUCHER_BASE, 81, GAUCHER_YIELD, GAUCHER_RANGES, GAUCHER_PSA_RANGES, GAUCHER_SLOT_META,
     GAUCHER_PRICE_YEARS, GAUCHER_PRICE_YEAR_UNSTATED),
    ("alagille", alagille, ALAGILLE_BASE, 95, ALAGILLE_YIELD, ALAGILLE_RANGES, ALAGILLE_PSA_RANGES, ALAGILLE_SLOT_META,
     ALAGILLE_PRICE_YEARS, ALAGILLE_PRICE_YEAR_UNSTATED),
    ("nf1", nf1, NF1_BASE, 8, NF1_YIELD, NF1_RANGES, NF1_PSA_RANGES, NF1_SLOT_META, NF1_PRICE_YEARS, NF1_PRICE_YEAR_UNSTATED),
)

#: models with a genomic-result-turnaround parameter, wired into the registry's one-turnaround ratchet AFTER round 2 ran, so no range is
#: reset: each keeps the author's own one-way and PSA ranges (HFI and PCD 3-45 days, Alagille 13-75 days). The base already equals the
#: registry's 34 days. NF1's `a_result` (0.15 y = result plus confirmation plus the first visit), NF2's `result_day` (read by no term)
#: and Gaucher (no turnaround parameter) are not turnaround parameters in the registry's sense.
_RESULT_DAY = {"hfi": ("a_screen", "years"), "pcd": ("a_screen", "years"), "alagille": ("result_day", "days")}


def register(pm) -> None:
    """Register the seven models into `pm`, the pediatric_models module, which calls this with itself where it imports this
    module; idempotent."""
    if getattr(pm, "_WAVE1_REGISTERED", False):
        return
    for name, fn, base, rank, yld, ranges, psa, meta, years, unstated in _WAVE1:
        assert name not in pm.MODELS, name
        pm.MODELS[name] = (fn, base, rank)
        pm.YIELD[name] = yld
        pm.RANGES[name] = list(ranges)
        pm.PSA_RANGES[name] = list(psa)
        pm.SLOT_META[name] = meta
        pm.PRICE_YEARS[name] = dict(years)
        pm.PRICE_YEAR_UNSTATED[name] = tuple(unstated)
    pm.HOUSEHOLD["hfi"] = _hfi_household
    pm.BY_GENE["stickler"] = lambda base: {"COL2A1": stickler_col2a1(pm.restate(base)), "COL11A1": stickler_col11a1(pm.restate(base))}
    pm.SCENARIOS["nf2"] = dict(NF2_SCENARIOS)
    pm.SCENARIOS.setdefault("alagille", {}).update(ALAGILLE_SCENARIOS)
    for model, (param, unit) in _RESULT_DAY.items():
        pm.RESULT_DAY_PARAM[model] = (param, unit)
        pm.SCENARIOS.setdefault(model, {})["rapid result (13 days)"] = {param: pm._result_day_value(unit, pm.RESULT_DAY_RAPID)}
    pm._WAVE1_REGISTERED = True
