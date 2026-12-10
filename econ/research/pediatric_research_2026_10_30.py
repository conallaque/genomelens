# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Pediatric parameter research of 2026-10-30: the unsourced drivers that keep researched models DEVELOPMENTAL, and the
assumed inputs of the analyst scenarios with the most value at stake.

Layer: research (tools only). `econ/research/pediatric_models.py` calls `apply` once, at the end of its own research
batches, so every value here overrides what those batches left.
- Researched models (batches A eyes, skin and tumors; B brain and metabolism; C heart, liver and pancreas): each model's
  drivers that `econ/audit/research_grade.py` grades unsourced (3 largest one-way swings plus every sign-crossing input),
  in 14 priced and 10 held models.
- Analyst scenarios (batches D, E and F, the 15 with the largest swing): the person's value is p_changed x p_avoid x
  qaly_per_event, so the three are researched against one countable event, and a piece is applied only when its event
  is complete; inputs that do not depend on the event (confirmation, harms, action costs) are applied on their own.
Every value cites what was read: a PMID checked through NCBI E-utilities, or a US price with its year. Tiers follow the
researcher's own grade: a figure that is only a bound narrows the range and keeps its value; a policy or modeling weight
keeps its value and records the evidence for the author to weigh; an input nobody measured keeps its value and records
what was searched. Findings and search records: `docs/research/pediatric/param_research/research_2026-10-30_{A..F}.json`.

    from econ.research import pediatric_models as pm
    pm.RESEARCHED_2026_10_30         # {model: {parameter: {was, was_tier, now, tier, ...}}}
    pm.SCEN_RESEARCHED_2026_10_30    # {registry id: {parameter: {was, now, tier, ...}}}
"""
from __future__ import annotations

import json
import pathlib
import re

RESEARCHED_2026_10_30: dict[str, dict[str, dict]] = {}
SCEN_RESEARCHED_2026_10_30: dict[str, dict[str, dict]] = {}
_SEARCH_RECORD = re.compile(r"searched 20\d\d-\d\d-\d\d[^;]*")
_REGISTRY = pathlib.Path(__file__).resolve().parents[2] / "data" / "pediatric_registry" / "registry.json"
_DATE = "2026-10-30"

# ── new values (model, parameter, value, tier, basis, one-way range) ──
_VALUES = (  # decision D-003
    ("vhl", "morbidity_qaly_loss", 0.92, "derived",
     "discounted QALYs lost to VHL morbidity before death: annual decrement 0.086 = the mode-matched US EQ-5D-5L norm at "
     "ages 35-44 (0.841 face to face less the 0.027 online adjustment, PMID 33025373) minus 0.728 in 220 VHL patients with "
     "tumors (online survey, US tariff, Sundaram 2025, PMID 40796357), from age 24.2 (median age 40 less a median 15.8 years "
     "since diagnosis, PMID 40796357) to death at 60 (PMID 27539272): 10.64 discounted years at 3%, 0.92. Low 0.12 (one "
     "surgery, 0.803, mode-matched); high 1.45 (two or more surgeries, 0.705, against the face-to-face norm). Was an "
     "assumed 1.0", (0.12, 1.45)),
    ("nf2", "u_base", 0.864, "published",
     "utility of the same years without NF2: the Canadian EQ-5D-5L population norm, 0.864, adult age bands 0.839 to 0.881 "
     "(Yan 2024, PMID 36828968), the value set u_nf2 was measured on. Was an assumed 0.85", (0.839, 0.881)),
    ("nf2", "effect_per_year", 0.00014, "assumption",
     "share of the NF2 burden removed per year of earlier detection, matched to round 3's explicit hearing chain "
     "(docs/research/pediatric/wave3/ped068/notes3.md): a hearing gain of 0.0050 QALY per reported carrier at 34.6 QALYs "
     "per unit of this share gives 0.00014; high 0.0014 is round 3's most favorable reading (HUI3 hearing value, 80-year "
     "benefit). Every reading is below the one-way break-even of 0.0027. An internal model, not a measurement. Was an "
     "assumed 0.01", (0.0, 0.0014)),
    ("hfe", "p_child_retain", 0.38, "proxy_published",
     "share of boys whose birth result is kept and recalled in adulthood; no study follows children from a homozygous "
     "birth result into adulthood. Proxy: 20 of 53 college athletes with "
     "laboratory-confirmed sickle cell trait knew their newborn-screening status at about age 18-22 (Hirschhorn 2020, "
     "PMID 32149552); a self-report cross-check gives about 0.51 at ages 14-18 (PMID 34877221); short-term parental "
     "recall, 0.725 for trait (PMID 32386871), is the upper bound. A homozygous result with an adult-monitoring "
     "instruction is more salient (pushes it up); recall at 30 is a decade later than the proxy (pushes it down). Was an "
     "assumed 0.5", (0.25, 0.73)),
    # decision D-007: the whole-cohort reading, times the epilepsy share
    ("glut1", "efficacy_share", 0.51, "derived",
     "share of an affected carrier's per-year seizure-state loss the early diet averts = [P(seizure control on the "
     "ketogenic diet) - P(seizure free on standard drugs alone)] x the share of affected carriers who have epilepsy. The "
     "first factor averages two cohorts: (27/44 - 7/78 + 41/61 - 7/78) / 2 = 0.553, from 27 of 44 responders on diet "
     "monotherapy (Klepper 2026, PMID 41830506; response did not depend on age at diet start, so a response measured "
     "after diagnosis transfers to an early start) and 41 of 61 seizure free on the diet with 7 of 78 seizure free on "
     "drugs alone (Pong 2012, PMID 22812641). The drug-only rate is read against all 78 children with epilepsy: the 14 "
     "never given the diet are likely the children whose drugs worked, so 7 of 14 measures a selected subgroup, not the "
     "comparator. The second factor is the penetrance source's own share, 12 of 13 affected carriers with epilepsy "
     "(Mullen 2010, PMID 20574033): 0.553 x 0.923 = 0.51. Low 0.13: the 7-of-14 reading (0.14 x 0.923), below the "
     "break-even of about 0.30. High 0.69: diet with or without an added drug (37/44 - 7/78) x 0.923. THE SIGN IS OPEN "
     "for genome-found carriers: Mullen 2010's familial carriers were found through absence epilepsy, with onset at 3 to "
     "34 years and drug response not reported, and if their seizures respond to drugs as common absence epilepsy often "
     "does, the comparator rises and the sign can turn. Familial carriers do respond: in the families of Suls 2008 (PMID 18577546), "
     "'for most of the patients seizure remission was easily obtained with antiepileptic drug treatment' (14 with epilepsy), and 3 of 5 "
     "adults found by cascade testing were seizure free without the diet (Olivotto 2022, PMID 36153584). With 12 of 21 such carriers "
     "seizure free on drugs (the 2026-11-01 research), a genome-found mix in which half the carriers are mild gives about 0.29, the "
     "labeled scenario (decision D-024); the sign turns at a mild share of about 0.47, which nothing measures. Was 0.55 (decision "
     "D-003); before that an assumed 0.25",
     (0.13, 0.69)),
    ("ctx", "qaly_gain", 3.0, "assumption",
     "re-anchored with mortality, which the EDSS route left out: untreated life expectancy is 50-60 years (FDA NDA 219488 "
     "multidisciplinary review, 2026) and treatment at diagnosis did not prevent 5 of 25 deaths within 1-4 years (PMID "
     "21645175). With half of usual-care patients losing survival from age 55, the EDSS morbidity route (1.19 to 2.66) "
     "plus mortality gives 2.9 to 3.1. Low 1.2 is morbidity only; high 6.0 has every usual-care patient losing survival, "
     "with room for the cognitive impairment EDSS misses. The ramp, the post-diagnosis split and the survival effect "
     "remain modeled. Was an assumed 3.4 (0.8 to 12)", (1.2, 6.0)),
    # decision D-010: one decrement for one-eye vision loss across the eye models (NF1's and Stickler's 0.037 a year)
    ("retinoblastoma", "qaly_loss_per_enucleation", 1.07, "proxy_published",
     "discounted lifetime vision-health loss of an enucleated child with a seeing fellow eye = 0.037 a year, the decrement for "
     "one-eye vision loss that NF1 and Stickler use (persistent unilateral amblyopia, time-trade-off utility 0.963 in a "
     "population-based Dutch adult cohort, van de Graaf 2010, PMID 20697731), over the discounted life after enucleation at about "
     "1.5 years to 78.4 (PMID 41661677), 29.0 years at 3% = 1.07. Range 0.012 to 2.03 and PSA range 0.012 to 1.45, NF1's 0.0004 to "
     "0.07 and 0.0004 to 0.05 a year. Cross-check: a published cost-utility model's child decrements, 0.06 a year to age 8 and 0.03 "
     "after (Schofield 2020, PMID 32577540, from PedsQL data PMID 29528176), give 1.05. An adult value applied to a child; generic "
     "instruments give about 0 for a seeing fellow eye. Was an assumed 2.0", (0.012, 2.03), (0.012, 1.45)),
    # decision D-018: a TSC-specific contrast on a nearby definition is a proxy, not an assumption
    ("tsc", "qaly_per_dre_avoided", 2.99, "proxy_published",
     "discounted QALYs gained per drug-resistant epilepsy avoided = the TSC-specific EQ-5D-3L gap between active epilepsy, 0.729, and "
     "seizure freedom for over 12 months, 0.883, in 121 German adults (Zöllner 2021, PMID 34176514), 0.154 a year over 19.42 discounted "
     "years from age 1 to 32 (the measured ages) = 2.99. A proxy: active epilepsy stands in for drug resistance (most active epilepsy "
     "in TSC is drug resistant), on an adult cohort. TSC seizure-state time trade-off utilities span -0.234 to 0.725 (Lo 2022, PMID "
     "34524653). Was an assumed 3.0", (2.1, 6.5), (2.1, 5.0)),
    # batch C
    ("marfan", "share_known_family", 0.163, "derived",
     "share of screen-detected children already known through a diagnosed parent = P(inherited) 0.75 (GeneReviews, PMID "
     "20301510) x P(carrier parent ever diagnosed) 14/41 = 0.34 (biobank FBN1 P/LP carriers, PMID 32989268, the same "
     "figure as manifest_fraction) x P(diagnosed by the parent's age at the birth, 30) 0.639 (linear between the Danish "
     "50% by 19.0 and 75% by 38.8 years, PMID 26631233) = 0.163. Low 0.095 (diagnosed only, 9/41, a parent aged 25); high "
     "0.295 (every variant inherited, 42% diagnosed per PMID 41277540, a parent aged 35). It scales only the surveillance "
     "cost. Was an assumed 0.5", (0.095, 0.295)),
    # decision D-008: case fatality with the prehospital deaths, and the event count scaled to include them (explicit PSA ranges)
    ("marfan", "case_fatality", 0.377, "derived",
     "share of a Marfan carrier's dissections that are fatal = prehospital deaths 0.301 (IRAD's Marfan split of type A and B, 63.6% "
     "and 36.4%, PMID 29270375, with type-specific prehospital deaths from a population postmortem-CT series, PMID 38938331) + 0.699 x "
     "the in-hospital mortality of Marfan patients who reach hospital, 0.109 (PMID 29270375) = 0.377 (0.296 to 0.458). It pairs with "
     "dissection_prediagnosis scaled by 1/(1 - 0.301), so that the prehospital deaths are among the events counted. Was an assumed "
     "0.30", (0.296, 0.458), (0.296, 0.458)),
    ("marfan", "dissection_prediagnosis", 0.1528, "derived",
     "dissections before diagnosis per diagnosed patient, including those that kill before hospital: 44 of 412 Ghent-diagnosed Danish "
     "patients dissected before diagnosis (70 dissections, 53 diagnosed after a first event, of which 44 dissections, PMID 27550511; "
     "mean follow-up about 16 years, 6,669 patient-years, PMID 30149886) = 0.1068. The cohort counted only people later diagnosed, so it "
     "leaves out the prehospital deaths case_fatality includes; scaled by 1/(1 - 0.301): 0.1068 x 1.431 = 0.1528, with both ranges "
     "scaled the same way. Per diagnosed patient, not per carrier. Was 0.1068, unscaled", (0.072, 0.286), (0.100, 0.215)),
    # decision D-009: the label moves the timing of earlier HHT care, not its amount, so its cost is 0 like its benefit (no PSA range,
    # as share_recoverable_early_mgmt has none)
    ("hht", "cost_early_mgmt_shift", 0.0, "assumption",
     "cost of care the label brings earlier (iron infusions, ENT hemostatic procedures) = 0, paired with share_recoverable_early_mgmt "
     "0: that care is triggered by epistaxis and by anemia on blood tests whether or not the HHT label exists (epistaxis is typically "
     "mild in childhood, PMID 29171658; anemia and first iron come in adulthood, CHORUS, PMID 41843464), so the label changes its "
     "timing, not access to it. High $3,214 (2024 USD), the only bound found and an upper bound: iron infusions at 0.523 per HHT "
     "patient-year by age band (Al-Samkari 2025, PMID 40600700) at the engine's $880.51 per infusion; no ENT hemostatic procedure is "
     "among the leading outpatient services. Was an assumed $4,000, charged while no benefit was credited", (0.0, 3214.0), None),
    ("hfi", "p_present", 0.598, "derived",
     "share of reported biallelic children who present and are diagnosed in childhood = registry-diagnosed childhood HFI / "
     "expected biallelic genotypes: 36 Finns with a first fructose-metabolism diagnosis before age 10 [web:risteys-e4-fruct] "
     "/ (2,648,025 Finnish live births 1970-2012 [web:statfin-12dj] x 0.00477^2, the summed Finnish allele frequency of 53 "
     "ClinVar P/LP ALDOB variants [web:gnomad-v4]) = 36 / 60.3 = 0.598. Range 0.29 (all 53 variants, births to 2022) to "
     "0.99 (Finnish prevalence 1/55,539, Tang 2022, PMID 36028839, fully observed cohorts). A transported ratio, not a "
     "genotype-first follow-up; the break-even, about 0.294, sits at the low end. The gnomAD depletion bound (19 observed "
     "versus 18.28 expected homozygotes) still caps the genotype-level death share at 0.374. Was an assumed 0.5",
     (0.29, 0.99)),
    ("hfi", "p_sev", 0.048, "assumption",
     "probability that a presenting child has a severe crisis before diagnosis = g_sev / p_present, where the data identify "
     "the genotype-level g_sev = pediatric acute liver failure incidence x the HFI share of it / all HFI births: 0.0188 "
     "(PALF only, 16.75 per 100,000 x 1/348; PMID 42275577 and 16737880) to 0.044 (adding Romania, PMID 33317098), "
     "geometric mean 0.0287; 0.0287 / 0.598 = 0.048 (0.031 to 0.074). Kept an assumption: the 1/348 row could not be "
     "re-read, and the PSA draws p_sev and p_present apart although the data fix their product. Was an assumed 0.05",
     (0.031, 0.074)),
    ("alagille", "p_nc", 0.275, "derived",
     "share of reported carriers who develop neonatal-cholestatic Alagille syndrome = clinical incidence 11 per 790,385 "
     "births (Danks, quoted in Kamath 2018, PMID 29543694) x 0.89 short-variant share / the engine gate's yield 4.5058e-5 = "
     "0.275; p_nc x yield, the per-newborn value, stays 1.24e-5 whatever the yield. Range 0.17 (the yield's Poisson upper "
     "bound) to 0.55 (a route independent of the yield: 0.639 classic among carriers, PMID 14684686 and 36036223, x 0.854 "
     "neonatal cholestasis, GALA). Was an assumed 0.28", (0.17, 0.55)),
    ("alagille", "years_surv", 78.4, "proxy_published",
     "years of annual follow-up for a carrier usual care would not have found: lifelong, to 78.4, because the expert "
     "recommendation for genotype-confirmed Alagille syndrome is lifelong surveillance whatever the liver involvement "
     "(ultrasound and AFP every 6 months, yearly blood pressure and renal tests; Ayoub 2023, PMID 37584849). A "
     "recommendation written for patients, applied to a screen-found carrier, so a proxy; the low end keeps the old 18. "
     "Was an assumed 18", (18.0, 78.4)),
    ("alagille", "lt_decrement", 0.09, "proxy_published",
     "annual utility decrement with a liver transplant: HUI2 0.86 in 51 children at least 2 years after transplant against a "
     "reference 0.95 (Midgley 2000, PMID 10827235), 0.09 (0.054 to 0.126 from the 95% CI of the survivor mean); mostly "
     "biliary-atresia recipients, not Alagille. Was an assumed 0.1", (0.054, 0.126)),
    ("alagille", "ibat_pre_share", 0.0, "derived",
     "share of cholestatic carriers started on an IBAT inhibitor before pruritus in US usual care = 0: both labels are for "
     "cholestatic pruritus [web:dailymed-livmarli] and the 2026 payer criteria require pruritus for approval "
     "[web:cigna-ip0341-2026] [web:fepblue-550032-2026]. The 0.05 upper end allows off-label or trial use: the infant "
     "trial enrolls on diagnosis and age, not pruritus [web:ctgov-nct04729751]", (0.0, 0.05)),
    ("chi", "dec_mild", 0.06, "proxy_published",
     "decrement for mild impairment: HUI3 0.91 in extremely preterm young adults without classified impairment against "
     "0.97 in term controls (EPICure, Ni 2021, PMID 33836186), the midpoint of the validated HUI3 mild-disability band, "
     "0.01 to 0.11 (Feng 2009, PMID 19728585). Was an assumed 0.15", (0.01, 0.11)),
    ("chi", "rd_ndi", 0.333, "assumption",
     "risk difference in neurodevelopmental impairment, prompt against delayed expert care: 32/60 - 3/15 = 0.333 (Newcombe "
     "95% CI 0.052 to 0.510; Helleskov 2017, PMID 28740482). Helleskov's delay groups are exactly the Scandinavian and "
     "non-Scandinavian children, so this is a country contrast, and w_causal carries that confounding; Roeper 2020 (PMID "
     "33424766) gives 0.348 (0.094 to 0.551) on a different delay construct. Was 0.25", (0.052, 0.551)),
    ("chi", "delay_saturation_days", 11.0, "assumption",
     "delay at which the impairment risk saturates: 11 days, between the only delay cut-offs not tied to country, 8 days to "
     "referral and 14 to diagnosis (Laimon 2021, PMID 33528087); no dose-response curve is published. Was an assumed 30",
     (8.0, 14.0)),
)

# ── evidence that bounds a range; the value stays (model, parameter, low, high, note) ──
_RANGES = (
    ("tp53", "surveillance_disutility_year", 0.0, 0.01,
     "SF-36 in 44 adult TP53 carriers did not change after whole-body MRI at 12, 26 and 52 weeks (SIGNIFY, Bancroft 2020, "
     "PMID 31719169), so the adult part is near 0; the child part is unmeasured and no preference-based value exists"),
    ("stickler", "fellow_pro_usual", 0.025, 0.381,
     "ceiling 0.381 = 64 of 168 first-eye detachments followed by fellow-eye prophylaxis at the UK national Stickler service "
     "(Fincham 2014, PMID 24793526), the highest observed share; US usual care is below it"),
    ("gorlin", "bcc_disutility_per_year", 0.0, 0.08,
     "population EQ-5D-5L is 0.88 with multiple keratinocyte cancers against 0.91 with none, unadjusted, and not different "
     "after adjustment (Gordon 2023, JEADV Clinical Practice 2:983, doi:10.1002/jvc2.227, not indexed in PubMed); high 0.08 "
     "from age-adjusted EQ-5D-5L in patients with BCC and SCC (Philipp-Dormston 2018, PMID 29150868)"),
    ("pcd", "c_care_other_year", 242.0, 6000.0,
     "floor 242 = the UK consensus monitoring counts for a child under specialist care (Robson 2026, PMID 41561099) priced "
     "at CY2026 CMS rates; no PCD cost-of-illness study exists"),
    ("dravet", "preventable_share", 0.0, 0.09,
     "bounded: an earlier diagnosis covers only the window from first seizure (4-6 months) to usual-care diagnosis; deaths "
     "from acute encephalopathy peak at age 6 and sudden deaths at 1-3 years (Sakauchi 2011, PMID 21480880; Cooper 2016, "
     "PMID 27810515)"),
    ("otc", "early_start_female", 0.0, 0.14,
     "15 of 111 asymptomatic heterozygous females restricted protein at baseline and none took chronic scavengers in the "
     "UCDC longitudinal study (Sen 2024, PMID 38634223)"),
    ("otc", "p_prevent_fc", 0.2, 0.67,
     "ceiling 0.67 = 53 of the 79 presymptomatic neonatal diagnoses without early-onset symptoms stayed asymptomatic (UCDC "
     "and E-IMD, Posset 2019, PMID 30740724); an upper bound, since those children were mostly on full treatment and the "
     "cohort mixes distal disorders with OTC deficiency"),
    ("xlh", "share_attributable", 0.5, 1.0,
     "the adult height gap between early- and late-treated children had opened before late treatment began and did not "
     "widen after it, with no genotype effect on growth (Quinlan 2012, PMID 22101457; Mäkitie 2003, PMID 12915641), so "
     "timing explains at least half of it"),
    # decision D-023: the ranges of Marfan's residual dissection share, re-anchored on first-event counts (explicit PSA range)
    ("marfan", "residual_dissection", 0.09, 0.46,
     "first aortic events that are dissections, diagnosed against undiagnosed patients: Denmark 26 of 97 against 44 of 53 (from 80 "
     "prophylactic operations and 70 dissections among 150 first events, 53 after a first event, 44 of them dissections; Groth 2017, PMID "
     "27550511), ratio 0.32; Poland about 0.09 to 0.12 (60 elective operations and 25 dissections, 19 of them in undiagnosed patients; "
     "Zebrowska 2026, PMID 42423277); pooled 0.22 to 0.24. Counting later type B dissections after root replacement (about 15% of the "
     "operated, Narula 2023, PMID 37930285) raises the pooled ratio to about 0.36; that add-on is one-sided, since survivors of emergency "
     "repair also have more later distal events. The value 0.25 stays an assumption inside this derived bracket. Was 0.06 to 0.50 (PSA "
     "0.10 to 0.40)", (0.14, 0.36)),
    ("hfi", "u_diet", 0.0, 0.09,
     "no HFI preference-based utility; the bracket runs from HFI patients' willingness to pay to be free of the diet (below "
     "EUR 900 a year, about 0.02 at EUR 50,000 per QALY; Janssen 2025, PMID 40505295) to PKU and coeliac diet vignettes "
     "(0.04 to 0.09). The sign now turns on this input (break-even about 0.03)"),
)

# ── searched, nothing measures the quantity; the value, tier and range stay (model, parameter, note) ──
_SEARCHED = (
    ("gorlin", "bcc_early_effect", "the only randomized test of sun protection found no effect on first new BCC (rate ratio "
     "1.03, 0.73-1.46; Green 1999, PMID 10475183); nothing measures BCC burden avoided by surveillance from age 10"),
    ("nf1", "label_harm", "the only randomized evidence on parents given a newborn genomic result found no meaningful "
     "difference in distress or the parent-child relationship (BabySeq, Pereira 2021, PMID 34424265); no NF1-specific or "
     "preference-based value"),
    ("nf1", "other_benefit", "no 2023-2026 study links an earlier NF1 label to an outcome (PMID 40120336; AAP 2019, PMID "
     "31010905)"),
    ("nf1", "avoidable", "a 2026 systematic review of optic-pathway-glioma screening (PMID 42150614) and a 2025 "
     "meta-analysis (PMID 41314279) report ages at diagnosis and prevalence, not visual outcome by when surveillance starts"),
    ("pcd", "c_undx_year", "a rough visit rate before diagnosis exists (271 PCD-positive respondents in 25 countries, 37% "
     "with more than 40 visits; Behan 2016, PMID 27492837), but no cost study of undiagnosed children"),
    ("dravet", "utility_gain_per_year", "no study measures a utility difference for infants given syndrome-specific "
     "therapy about 14 months earlier; fewer than 10% are seizure free on current treatment (Lagae 2018, PMID 28984349)"),
    ("pde", "pen", "no genotype-first ALDH7A1 study; birth incidence 1 in 783,000 (UK, PMID 10519720) and 1 in 396,000 "
     "(Netherlands, PMID 16159904); the 0.16 floor belongs with the high-yield scenario, so pen and yield vary together"),
    ("pde", "p_death_pre_dx", "only case-report statements that some newborns died before pyridoxine (PMID 40832147; PMID "
     "39729892)"),
    ("xlh", "qaly_per_sds", "no XLH utility per height SDS; a general-population proxy (+1 height SDS, 6.1% higher EQ-5D "
     "below -2 SDS; Christensen 2007, PMID 17573903) gives about 0.8 discounted QALYs per SDS where its slope applies, "
     "but the model's contrast lies above -2 SDS, where the gradient is flatter"),
    ("marfan", "screening_qaly_harm", "a 2026 qualitative study of genomic newborn screening found initial shock and then "
     "adaptation, with no number; the bracket stays 0 to about 0.019, from false-positive screens (Prosser 2008, PMID "
     "18762606)"),
    ("chi", "p_subtotal_avoided", "no study measures pancreatectomies avoided by a birth genotype; the guideline makes "
     "surgery for diffuse disease conditional on failed medical therapy, which a birth result does not change (PMID "
     "37454648)"),
    ("chi", "median_days_expert_care", "no US figure; non-US medians from first symptom to an expert center are 0 days "
     "(Scandinavia), 33 (referred non-Scandinavian) and 240 (Russia) (Helleskov 2017, PMID 28740482); the HI Global "
     "Registry (PMID 42399951) does not publish it"),
    ("gaucher", "lead_ad", "nothing reports how much earlier surveillance starts ERT than clinical diagnosis in adult-onset "
     "disease; diagnostic-delay proxies run from a median 1 year (PMID 42881933) to 2 years (UK), and a longer lead only "
     "lowers the NMB"),
)

# ── policy or modeling weights, with the evidence weighed (model, parameter, note, the decision that settled it) ──
_WEIGHTS = (
    ("rpe65", "w_vf", "full-field sensitivity improved by a mean -29.80 dB in 2 eyes under 18 against -12.35 dB in 8 eyes "
     "18 or older (PERCEIVE, Fischer 2024, PMID 38254722): larger in the young, but nothing measures sensitivity forfeited "
     "per year of waiting, so 0 stays the band-consistent base", "D-011"),
    ("hht", "share_recoverable_early_mgmt", "nothing measures it; epistaxis is typically mild in childhood (PMID 29171658) "
     "and anemia and first iron come in adulthood (CHORUS, PMID 41843464). Kept at 0 with cost_early_mgmt_shift also 0; the "
     "scenario pairing the $3,214 cost bound with a share of 0.05 gives a value to the person of $6,093 and a full-cost NMB of "
     "-$5,006 per carrier", "D-009"),
    ("ctx", "start_age", "the US label is adults only (Ctexli, 2025), the EU authorization starts at 1 month (EMA 2017), "
     "and a consensus panel judged a start at birth after a positive screen best (PMID 34362411)", "D-011"),
    ("aadc", "w_uk", "0 keeps the US composite time trade-off set (Monteleone 2025, PMID 39849575), the reference case for "
     "a US perspective (PMID 27623463); the UK vignette set (Smith 2021, PMID 34897562) cannot go below 0", "D-011"),
    ("pde", "w_causal", "the effect is one Class IV association in 8 early-treated children (+21.9 points, 95% CI 1.7 to "
     "42.0; Coughlin 2022, PMID 36008148); no trial", "D-011"),
    ("otc", "early_start_male", "the only expert guidance for apparently asymptomatic carriers recommends counseling and an "
     "emergency letter, not chronic scavengers (Lang 2026, PMID 41108081), which supports 0", "D-011"),
    ("otc", "causal_weight", "the neonatal effect rests on 6 antenatally diagnosed family cases (PMID 25958381); early "
     "diagnosis did not prevent symptoms in 47 of 100 presymptomatic patients (Posset 2019, PMID 30740724)", "D-011"),
    ("alagille", "w_kasai", "the only covariate-adjusted Kasai estimate is RR 1.54 (0.83 to 2.86; Lykavieris, quoted in Lee "
     "2015, PMID 26473137) against GALA's unadjusted HR 3.2; choosing w so that w x excess(3.2) = excess(1.54) in the "
     "engine's own formula gives 0.43 (0 to 0.94 over the CI)", "D-011"),
    ("chi", "w_causal", "Helleskov's delay groups coincide with country, so the crude contrast cannot separate delay from "
     "country; a Ding-VanderWeele bound with country (OR 3.8, read as RR 1.95 for a common outcome) gives about 0.22, and "
     "within-country analyses keep an association (Roeper 2020, PMID 33424766); the NMB crosses zero at about 0.185", "D-011"),
    ("gaucher", "p_overtreat", "the pediatric guideline's treat-on-signs rule (Kaplan 2013, PMID 22772880) implies 0, since "
     "a child who never needs treatment is not treated; a biomarker-trigger start is the scenario", "D-011"),
)

# ── policy weights the author set: the tier, ranges and basis so far stay, and the basis records the change (model, parameter, value) ──
_DECIDED = (  # decision D-011
    ("otc", "early_start_male", 0.0), ("chi", "w_causal", 0.22), ("alagille", "w_kasai", 0.43), ("gaucher", "p_overtreat", 0.0),
)

# ── alternatives found but not applied: they wait for the author (model, parameter, note); none waits now ──
_ALTERNATIVES: tuple = ()


# ── price years (decision D-012): the year a source states, or 2026 for a current listing or fee schedule, which needs no restatement.
# An unadjusted cost takes the midpoint of its data window (the project's convention). A model with a cost restated from an earlier year
# is registered in PRICE_YEARS with every cost tagged, so its registry label says its costs are restated (model, parameter, year, note) ──
_PRICE_YEARS = (  # decision D-012
    ("ctx", "annual_price", 2026, "the year the listing was read (2026-10-05)"),
    ("neonatal_diabetes", "counselling_cost", 2026, "the CY2026 Medicare physician fee schedule"),
    ("vhl", "counselling_cost", 2026, "the CY2026 Medicare physician fee schedule"),
    ("vhl", "surveillance_cost_year", 2026, "CY2026 Medicare RVUs"),
    ("wilson", "counselling_cost", 2026, "the CY2026 Medicare physician fee schedule"),
    ("dravet", "seizure_cost_year", 2017, "the year the source states (Reaven 2019, PMID 30831405)"),
    ("neonatal_diabetes", "dka_cost", 2016, "the year the source states (Saydah 2019, PMID 31575641)"),
    ("cpvt", "surveillance_cost_year", 2020, "the midpoint of the source's 2018-2023 reimbursement, which is nominal, with no inflation "
     "adjustment (Olson 2024, PMID 39400486)"),
    ("long_qt", "surveillance_cost_year", 2020, "the midpoint of the source's 2018-2023 reimbursement, which is nominal, with no "
     "inflation adjustment (Olson 2024, PMID 39400486)"),
)
_PRICE_YEAR_UNSTATED = (("xlh", "counselling_cost"),)   # an assumed visit cost with no source, so no year to state
#: models with a cost restated from an earlier year, registered in PRICE_YEARS (Wilson and GLUT1 stay unregistered: Wilson's years wait for
#: full texts, and GLUT1's avoided cost is Canadian; APC is registered with its US costs, decision D-020)
_RESTATED = ("dravet", "neonatal_diabetes", "cpvt", "long_qt")

# ── APC's costs at US prices with stated years (decision D-020): the cancer cost was a Japanese model's, the colonoscopy price had no
# year; both now sit on Medicare prices, the basis of the model's other costs (parameter, value, basis, one-way range, PSA range, year) ──
_APC_COSTS = (
    ("crc_treatment_cost", 77280.0,
     "payer cost of treating a colorectal cancer in the first year after diagnosis, all stages: the colorectal initial-phase net "
     "(cancer-attributable) cost in SEER-Medicare, medical $63,900 + oral drugs $500 = $64,400 in 2019 dollars (Mariotto 2020, PMID 32522832, "
     "Table 2), x 1.2, the ratio the same paper applies to initial-phase costs below age 65 (Banegas 2018, PMID 29632060, measures 1.10 to "
     "1.22 by stage) = $77,280. Low $64,400 (the Medicare 65+ figure); high $113,152, the first five years (1.464 x the first year, "
     "Banegas 2018's under-65 stage-weighted ratio). Medicare-allowed prices, the basis of the model's other costs; a commercial first-year "
     "colon cancer figure is $124,445 (2022 USD, Smith 2025, PMID 41291663). FAP cancers are about as early-stage as sporadic ones (48.4% "
     "Dukes A or B, Bertario 1999, PMID 9935197) and SEER-Medicare's mix is earlier, so this may be about 10% low. Was $17,000, from a "
     "Japanese model (PMID 37649281)", (64400.0, 113152.0), (64400.0, 113152.0), 2019),
    ("colonoscopy_cost", 1470.83,
     "one surveillance colonoscopy with biopsy (CPT 45380) in a hospital outpatient department at CY2026 Medicare rates: professional fee "
     "5.32 RVU x $33.4009 = $177.69 + facility payment (APC 5312) $1,223 + one surgical-pathology specimen (88305) $70.14 = $1,470.83 "
     "[web:cms-pfs-2026-rvu] [web:cms-opps-2026-addendum-b] (docs/evidence/CMS-RATES.md gives $1,400.69 before pathology). Low $904.83 "
     "(an ambulatory surgery center, APC payment $657); high $2,125, a commercial-claims mean (Fisher 2022, PMID 34918589; price year not "
     "stated). Anesthesia is not priced, so it is biased low. Was $2,125, the commercial mean with no price year",
     (904.83, 2125.0), (904.83, 1516.59), 2026),
)

# ── analyst scenarios. The person's value is p_changed x p_avoid x qaly_per_event, so the three are researched against one event:
# where an event was redefined to make it countable, the basis says so. Sourced values (registry id, parameter, value, low, high, tier,
# basis, price year) go through pediatric_models._scen ──
_SCEN_VALUES = (  # decision D-004
    ("ped102", "p_avoid", 0.191, 0.120, 0.229, "derived",
     "MTC deaths before age 40 avoided per changed child (the event since 2026-10-30, so that the three factors count one event; MTC "
     "death is the one outcome with counts in both arms): p_avoid = wA x pA + wB x pB, wA = 0.1344/0.2816 = 0.4773, wB = 0.1472/0.2816 = "
     "0.5227 (p_changed's mix: Machens 2015 PMID 25946031; Raue 2018 PMID 29077903; Castinetti 2019 PMID 30660595). MEN2B: late-arm MTC "
     "death by 40 = (20/57 dead by age 40) x (43/64 MTC share of late-arm deaths) = 0.2357 (PMID 30660595); early-arm risk = 0.2357 x "
     "(3/18 persistent after thyroidectomy by age 1) / (271/318 not in remission after later thyroidectomy) = 0.0461 (PMID 30660595); "
     "pB = 0.1896. MEN2A codon 634: index-patient cure 0.38 (PMID 14508694); 10-year MTC death = 0.62 x (1 - 0.703) + 0.38 x (1 - 0.977) "
     "= 0.1929 (PMID 9578814); prophylactic arm 0 (PMID 39285761); pA = 0.1929. p_avoid = 0.0921 + 0.0991 = 0.191. Low 0.120 (MEN2B "
     "crude 43/318 x 0.8044, PMID 30660595; MEN2A 5-year window, PMID 9578814); high 0.229 (MEN2B 22/75 x 0.8044, PMID 29077903; MEN2A "
     "4/18, PMID 14508694). Was an assumed 0.35 for 'MTC progression'", None),
    ("ped102", "qaly_per_event", 3.45, 3.02, 4.69, "derived",
     "discounted QALYs lost by an MTC death before 40, at birth and 3%: Q(a) = 0.922 x sum over t = a to 39 of S(t|a) x 1.03^-t (SSA "
     "2023 life table, sexes blended). MEN2B, median MTC death at 25 (PMID 30660595): Q(25) = 5.365; MEN2A, diagnosis at a mean 31 "
     "(PMID 14508694), death taken at 35.5: Q(35.5) = 1.377; weighted by p_avoid's events (MEN2B 0.5185, MEN2A 0.4815) = 3.45. Low "
     "3.02 (MEN2A at 38.3); high 4.69 (MEN2B at 22.9, PMID 29077903; MEN2A at 31). Was an assumed 7.0", None),
    ("ped103", "p_changed", 0.963, 0.90, 0.99, "derived",
     "share of MYBPC3/MYH7 P/LP carriers not under surveillance in usual care (no known family diagnosis): 1 - 18/493 = 0.963 (PMID "
     "34503678); low 10/11 = 0.909 (PMID 39387793); high 0.99. Was an assumed 0.2, which behaved like a penetrance", None),
    ("ped103", "p_avoid", 0.0020, 0.00056, 0.0051, "derived",
     "HCM sudden deaths before 40 averted per changed carrier (the event since 2026-10-30; advanced heart failure is left out because "
     "nothing shows surveillance prevents it), built from population incidence so that penetrance is inside it: p_avoid = [r x Y x s / "
     "prev] x u x f / p_changed. r = 38 HCM sudden deaths / 42.46 million person-years = 8.95e-7 a year (PMID 36103477, PMID 28873959); "
     "Y = 35 years (ages 1-35); s = 2/5 P/LP among tested HCM decedents (PMID 40249767); prev = 239 per 100,000 births (the row's yield, "
     "gnomAD v4.1); u = 29/38 undiagnosed before death (PMID 36103477); f = 31/63 averted by an ICD among arrhythmic events (PMID "
     "26518766): 0.00524 x 0.763 x 0.492 / 0.963 = 0.0020. Low 0.00056, high 0.0051 (Wilson bounds on s; u = 11/13, PMID 40249767). Was "
     "an assumed 0.06 for cardiac arrest or advanced heart failure", None),
    ("ped103", "qaly_per_event", 6.75, 3.70, 9.75, "derived",
     "discounted QALYs lost by an HCM sudden death before 40, at birth and 3% (SSA 2023 survival, utility 0.922): Q(22) = 6.75 at the "
     "mean age at death (PMID 36103477); low Q(29) = 3.70 (PMID 26518766); high Q(16.3) = 9.75 (PMID 31411652). Was an assumed 6.0",
     None),
    ("ped082", "p_avoid", 1.0, 0.158, 1.0, "derived",
     "late, infected transplants avoided per TREC-missed child the genome finds (the event since 2026-10-30, made countable): 2 of 2 "
     "TREC-missed infants presented clinically in California (PMID 30683812), against 0 with an early result = 1.0; low 0.158, the "
     "Clopper-Pearson lower bound for 2 of 2. Was an assumed 0.2", None),
    ("ped082", "qaly_per_event", 1.61, 0.84, 1.66, "proxy_published",
     "expected QALYs a late, infected transplant costs = the 5-year survival gap between clinically and screen-identified SCID, 0.925 - "
     "0.799 = 0.126 (PIDTC, Thakar 2023, PMID 37352885), x 12.74 discounted QALYs of a death at 1.5 years (SSA 2023, utility 0.922 "
     "[web:icer-sma-2019]) = 1.61; low 0.84 (the family-history comparator's gap, 0.071), high 1.66 (death at 1.0). A proxy: the gap is "
     "for all SCID and transplanted children only, and morbidity is not counted. Was an assumed 6.0", None),
    ("ped082", "cost_avoided", 231294.0, 231294.0, 336464.0, "derived",
     "late minus early transplant cost: (360,000 - 120,000) x 1.03^-1.25 = $231,294 (2005 USD; Chan 2011, PMID 21810544); high $336,464 "
     "from the late-to-early cost ratio of PMID 25439359 on the same early cost. Was an assumed $300,000", 2005),
    # batch F. POLG and nephronophthisis complete their events (POLG's p_changed and p_avoid were sourced on 2026-10-13 on the same
    # valproate-death event; nephronophthisis's p_changed, diagnosis only after established CKD, fits the dialysis-first event).
    # Elsewhere only the inputs that do not depend on the event are applied.
    ("ped055", "cost_avoided", 36718.89, 18914.53, 49743.12, "derived",
     "payer cost of one valproate-precipitated hepatic-failure death, the terminal admission = (1 - s) x MS-DRG 441 + s x MS-DRG 005, "
     "s = 6/45 deaths after a liver transplant (Ratnaike 2024, PMID 38860231); CY2024 Medicare national average payments $18,914.53 "
     "(DRG 441) and $152,447.25 (DRG 005): $36,718.89. Low $18,914.53 (no transplant); high $49,743.12 (the transplant at the pediatric "
     "upper quartile, $250,129, PMID 38535617). Was an assumed $90,000", 2024),
    ("ped055", "confirmation_cost", 926.33, 370.73, 1339.83, "derived",
     "the child's two POLG variant sites and parental phase testing (4 x CPT 81403 at $185.20, CY2026 CLFS), a new-patient visit 99204 "
     "$177.36 and a hepatic function panel 80076 $8.17 = $926.33; low $370.73 (a homozygote, no phase test), high $1,339.83 (adding the "
     "eye and hearing work-up of the care standards, PMID 28749475). Was an assumed $2,500", 2026),
    ("ped055", "harms_cost", 0.0, 0.0, 403.14, "derived",
     "harms = admitted births outside the branch x the confirmation work-up: 1.61 biallelic P/LP POLG births per 100,000 admitted "
     "(gnomAD v4.1) against a clinical birth prevalence of 2.05 per 100,000 (95% CI 1.17 to 3.58; Kristensen 2024, PMID 38845467), so "
     "none outside the branch at the point estimate: $0; high $403.14 at the lower confidence bound. Was an assumed $5,000", 2026),
    ("ped088", "cost_avoided", 124517.35, 73436.21, 139136.74, "derived",
     "payer cost of starting kidney replacement on dialysis instead of a pre-emptive transplant = (dialysis - transplant cost per "
     "patient-year) x the discounted dialysis years before transplant: (82,163.62 - 32,922) x 2.529 = $124,517 (2011 USD; Medicare "
     "per-person-per-year costs and the 2011 pediatric modality mix, USRDS 2013; 3.68 dialysis years from age 11.4, PMID 29146700 and "
     "26912550). Low $73,436 (2.12 years); high $139,137 (hemodialysis only). Was an assumed $150,000", 2011),
    ("ped088", "confirmation_cost", 1251.21, 479.70, 1382.63, "derived",
     "the child's two variant sites and parental phase testing (4 x CPT 81403, CY2026 CLFS), a new-patient visit 99205 $236.81, renal "
     "tests, a renal ultrasound 76770 $106.21 and an eye exam 92004 $149.64 (retinal involvement in 26.7%, PMID 33323469) = $1,251.21; "
     "low $479.70, high $1,382.63. Was an assumed $1,600", 2026),
    ("ped053", "confirmation_cost", 1116.46, 493.24, 1375.65, "derived",
     "the child's two PKHD1 variant sites and parental phase testing (4 x CPT 81403, CY2026 CLFS), a new-patient visit 99205 $236.81, an "
     "abdominal ultrasound 76700 $114.23 and blood, renal and hepatic panels = $1,116.46; low $493.24, high $1,375.65 (adding the portal "
     "Doppler the consensus names, PMID 25015577). Was an assumed $1,500", 2026),
    ("ped053", "harms_cost", 0.0, 0.0, 0.0, "derived",
     "harms = admitted births outside the disease x the confirmation work-up: 1.03 admitted per 100,000 (gnomAD v4.1) against a clinical "
     "incidence of 1 in 20,000 (PMID 25015577 and 12579400), and still below it at half that incidence: $0. Was an assumed $3,000",
     2026),
    # decision D-016: ARPKD's yield is the count the engine's gate admits, with sensitivity 1, so detected children are not overcounted
    ("ped053", "yield_per_100k", 1.0338, 1.0338, 1.74, "derived",
     "biallelic PKHD1 births per 100,000 that the engine's gate admits: 1.0338 (the engine's ClinVar table on gnomAD v4.1 US-weighted "
     "allele frequencies, PASS; docs/research/pediatric/param_research/harms_admitted.json). High 1.74, the count from every ClinVar P/LP "
     "allele at one star or more (batch 3), which includes alleles the gate does not admit: the analyst's 0.85 sensitivity on it detected "
     "1.48 children per 100,000, more than the 1.03 the engine can report. Was 1.74", None),
    ("ped053", "sensitivity", 1.0, 1.0, 1.0, "derived",
     "1 by the branch's definition: the yield counts the genotypes the engine's gate admits, so the screen reports every child it counts "
     "(detected 1.03 per 100,000, the same as 1.74 x 0.594, the engine-implied sensitivity on the wider count; context: 76% of mutant alleles "
     "were found by sequencing in clinically diagnosed families, PMID 16523049). Was an assumed 0.85", None),
    ("ped047", "action_cost", 21.47, 12.64, 35.30, "derived",
     "the changed action is a sodium-channel blocker started at the result, first line per Millevert 2026 (PMID 42610455): carbamazepine "
     "15 mg/kg/day for 73 days at 5.45 kg (NADAC 2026, $0.08863/mL), replacing levetiracetam ($0.02993/mL) = $21.47; low $12.64 (10 "
     "mg/kg/day), high $35.30 (20 mg/kg/day added on). Was an assumed $15,000", 2026),
    # batch E. Homocystinuria, CAH and tyrosinemia complete their events on inputs already sourced or kept (homocystinuria's p_changed
    # is the share methionine screening misses; CAH's p_avoid counts the same neonatal crises; tyrosinemia keeps the analyst's p_changed)
    ("ped108", "p_avoid", 0.36, 0.27, 0.43, "derived",
     "first thromboembolic events before 40 avoided per screen-missed child (the event since 2026-10-30; lens dislocation is not part of "
     "it) = P(event by clinical diagnosis today) x (1 - RR): 0.663 B6 responders x 36/78 + 0.337 non-responders x 29/108 = 0.397 with a "
     "thromboembolic complication at diagnosis (E-HOD, PMID 33295057; responder mix PMID 3872065), x (1 - 0.09), the treated risk ratio "
     "(17 vascular events against 112 expected in 158 patients, Yap 2001, PMID 11742888) = 0.36 (0.27 to 0.43). Was an assumed 0.1",
     None),
    ("ped108", "qaly_per_event", 0.39, 0.14, 2.23, "derived",
     "QALYs lost per first thromboembolic event, at birth and 3%, to age 40: event at 27.5 (E-HOD, PMID 33295057), 4.581 discounted years "
     "left; the E-HOD mix of strokes, DVT and PE, with stroke case fatality and disability from the cerebral venous thrombosis cohort "
     "(PMID 14976332; utility-weighted mRS, PMID 26138130) and PE fatality from the venous thromboembolism registry = 0.39 (0.14 to 2.23). "
     "Was an assumed 3.0", None),
    ("ped108", "cost_avoided", 5226.0, 4008.0, 8662.0, "derived",
     "the acute admission for the E-HOD event mix (22 arterial strokes, 14 sinus thromboses, 28 DVT, 13 PE per 65; PMID 33295057) at "
     "CY2024 Medicare DRG payments [web:cms-inpatient-by-drg-2024] (065, 092, 300, 176 with CC) = $11,770.96, discounted from age 27.5: "
     "$5,226 (2024 USD); low $4,008 (without CC), high $8,662 (with MCC). Was an assumed $100,000", 2024),
    ("ped108", "action_cost", 18151.0, 11586.0, 39289.0, "derived",
     "care brought forward from the report to the usual clinical diagnosis (lead time 19.5 years for B6 responders, 7.0 for "
     "non-responders, E-HOD medians, PMID 33295057): folic acid and two monitoring visits a year for responders, methionine-free medical "
     "food added for non-responders, at NADAC and CY2024 Medicare prices = $18,151 (11,586 to 39,289, the high end adding betaine). Was "
     "an assumed $18,000", 2024),
    ("ped043", "p_changed", 0.036, 0.017, 0.092, "derived",
     "share whose care changes = salt-wasting cases a single 17-OHP screen misses, 9/139 = 0.065 (found only by the routine second screen, "
     "Held 2015, PMID 26296712) x 0.775 of US births screened only once (the second screen reports before the genome elsewhere) x 0.717 "
     "not recognized clinically before a crisis (all boys, 13/30 girls; Donaldson 1994, PMID 8135566) = 0.036 (0.017 to 0.092). Was an "
     "assumed 0.04", None),
    ("ped043", "qaly_per_event", 0.91, 0.30, 1.89, "derived",
     "QALYs lost per neonatal salt-wasting crisis, at birth and 3%, 20-year horizon: death 0.04 (Grosse 2007, PMID 17199092; 2 of 43 in "
     "Donaldson 1994, PMID 8135566) x 14.877 years = 0.595, plus learning difficulty attributable to the crisis, 0.164 (9/30 boys against "
     "6/29 girls, PMID 8135566), x a 0.145 utility decrement (PMID 33233828) x 13.9 years = 0.318; 0.91 (0.30 to 1.89). Was an assumed "
     "4.0", None),
    ("ped043", "cost_avoided", 10303.21, 7655.95, 15592.77, "derived",
     "a crisis admission with congenital adrenal hyperplasia as principal diagnosis, MS-DRG 644 (with CC, for hyponatremia), CY2024 "
     "Medicare national average payment $10,303.21 [web:cms-inpatient-by-drg-2024]; low DRG 645 $7,655.95, high DRG 643 $15,592.77. Was "
     "an assumed $170,000", 2024),
    ("ped043", "action_cost", 7.39, 0.0, 158.93, "derived",
     "the comparator child starts the same lifelong hydrocortisone and fludrocortisone once the crisis diagnoses it, so the increment is "
     "the drug cost of the days brought forward: 14 days (two-thirds of unscreened crises present on or after day 14, PMID 22241917) x "
     "$0.528 a day (NADAC) = $7.39; low $0, high $158.93 (a boy presenting at 2-14 months, PMID 8135566). Was an assumed $18,000", 2024),
    ("ped109", "p_avoid", 0.126, 0.04, 0.269, "derived",
     "liver transplants before 40 avoided per changed child (the event since 2026-10-30) = P(transplant | nitisinone after 1 month) - "
     "P(transplant | before 1 month) = 17/111 - 1/37 = 0.126 (Mayorandan 2014, PMID 25081276, Figure 4f); low 0.040 (treated at 1-6 "
     "months), high 0.269 (Quebec, 7/26 against 0/24, PMID 22885033). Was an assumed 0.15", None),
    ("ped109", "qaly_per_event", 2.05, 1.0, 3.4, "derived",
     "QALYs lost per transplant, at birth and 3%, to age 40, deaths only: transplant at 6.71 years (PMID 25081276) and US pediatric "
     "post-transplant deaths by interval (PMID 38431359) = 2.05; low 1.00 (first-year deaths only), high 3.40 (the tyrosinemia cohort's "
     "5 of 24 post-transplant deaths). Was an assumed 5.0", None),
    # decision D-014: the net cost of an avoided transplant includes the nitisinone the child keeps taking, net of the transplanted child's
    # care, at the lowest US price; with it, the lead-time action cost the research found applies too
    ("ped109", "cost_avoided", -8445929.0, -12670434.0, -6494207.0, "derived",
     "net payer cost avoided per liver transplant avoided, present value at birth (3%), 2024 dollars = the transplant admission + the "
     "transplanted child's care afterward - the treatment that the child whose transplant is avoided keeps taking and the transplanted "
     "child stops: $111,997 + $895.81 x 17.12 - $500,774.64 x 17.12 = -$8,445,929, where 17.12 is the discounted years from the transplant "
     "at 6.71 (PMID 25081276) to age 40. Admission: CY2024 Medicare payments weighted by discharges, (1,302 x DRG 005 $152,447.25 + 326 x "
     "DRG 006 $73,105.16) / 1,628 = $136,559 [web:cms-inpatient-by-drg-2024], discounted from age 6.71. Continued treatment a year: "
     "nitisinone 1.0 mg/kg/day x 50 kg (labeled default; adults weigh more) x $27.04 per mg (Orfadin 20 mg capsules, the lowest per-mg "
     "price that makes up the dose, gross Medicaid 2024 [web:medicaid-sdud-2024]) = $493,516.96, with medical food ($6,615) and monitoring "
     "($642.68) at the infant figures, a floor. Post-transplant care a year: tacrolimus 0.1 mg/kg/day at 50 kg, $0.15983 per 1 mg capsule "
     "[web:medicaid-nadac-2026], $291.69, + 4 sets of tacrolimus level, metabolic panel and blood count (80197 $13.40, 80053 $10.33, "
     "85025 $7.59, CY2024 Medicare national averages [web:cms-physician-by-service-2024]) + 4 visits (99214 $119.71) = $895.81; follow-up "
     "is lifelong (Kelly 2013, PMID 23836431), and the schedule is a labeled default. Low -$12,670,434 (nitisinone at 1.5 mg/kg/day; the "
     "label allows up to 2); high -$6,494,207 (nitisinone net of the 23.1% statutory minimum Medicaid rebate for brand drugs). Negative: "
     "an avoided transplant costs the payer more than it saves. Was $111,997, the admission alone (decision D-004); before that an "
     "assumed $250,000", 2024),
    # decision D-013: GAMT, the four event inputs and the action cost (the event since 2026-10-30: lifelong developmental delay or
    # intellectual disability in a child treated only after symptoms)
    ("ped106", "p_changed", 0.352, 0.241, 0.392, "derived",
     "share of reported GAMT children whose care the genome changes (the event since 2026-10-30: lifelong developmental delay or intellectual "
     "disability in a child treated only after symptoms) = births in states that do not screen for GAMT x the share not caught early "
     "through an affected sibling = (1 - 0.616) x (1 - 4/48) = 0.352. States screening in October 2026: the 13 screening on 1 June 2025 "
     "(AZ, CA, CT, DE, FL, KY, MD, MA, MI, MN, NY, PA, UT) [web:ne-dhhs-nbs-2025-07], then WA, TX and NC (state pages) and KS and IL (news "
     "reports), 2,234,822 of 3,628,934 2024 births; 4 of 48 patients were treated before 9 months, mostly through an affected sibling "
     "(Stockler-Ipsiroglu 2014, PMID 24268530). Low 0.241 (four more states reported as starting); high 0.392 (state government pages only). "
     "DATED OCTOBER 2026: it falls as states add the screen (on the RUSP since January 2023, PMID 37465909); recompute it yearly. Was an "
     "assumed 0.08", None),
    ("ped106", "p_avoid", 1.0, 0.75, 1.0, "derived",
     "lifelong developmental delay or intellectual disability avoided per changed child = P(disability | treated after 9 months) - "
     "P(disability | treated early) = 44/44 - 0/4 = 1.0 (48 patients, the 4 treated early normal or almost normal; Stockler-Ipsiroglu 2014, "
     "PMID 24268530); low 0.75 counts the early-treated child with a borderline IQ as an event. Two siblings treated as neonates did not "
     "differ from healthy controls (PMID 40469081). Only 4 early-treated children are reported (the exact upper bound on 0 of 4 is 0.60). "
     "Was an assumed 0.15", None),
    ("ped106", "qaly_per_event", 8.28, 3.56, 11.43, "derived",
     "discounted QALYs lost per child with lifelong developmental delay or intellectual disability, at birth and 3%, years 1-40 (no excess "
     "mortality is reported): 22.144 discounted years x the mean utility decrement of late-treated GAMT deficiency, severe 5/22, moderate "
     "14/22 and mild 3/22 (Khaikin 2018, PMID 29506905), mapped to EQ-5D+C decrements of 0.712, 0.302 and 0.145 (Bessey 2020, PMID "
     "33233828) = 0.374 x 22.144 = 8.28. Low 3.56 (each grade mapped one category milder); high 11.43 (the Washington model's late-identified "
     "mix, 52.2% severe and 47.8% moderate [web:wa-sboh-gamt-2023]). The mapping of grades to these states is the researcher's own, on adult "
     "value sets. Was an assumed 3.0", None),
    ("ped106", "cost_avoided", 139740.0, 139740.0, 243620.0, "derived",
     "lifetime direct medical cost per person with intellectual disability, persons born in 2000, present value at 3%, 2003 dollars: the "
     "$1,014,000 average lifetime cost x the direct medical share ($7,061 million of $51,237 million) = $139,740 (CDC, MMWR 2004, PMID "
     "14749614); high $243,620 adds the direct nonmedical costs (home modifications, special education), outside the health sector, as a "
     "bound. An average over all intellectual disability, mostly mild, while late-treated GAMT deficiency is mostly moderate or severe "
     "(biased low); lifetime rather than 40 years (biased high). Was an assumed $85,000", 2003),
    ("ped106", "action_cost", 5250.0, 2464.0, 7641.0, "derived",
     "treatment brought forward from the report to the age the unscreened child would start it: $1,179.68 a year (early-identified "
     "treatment, medication and monitoring, $12,976.50 over years 1-11 in 2023 dollars, not itemized [web:wa-sboh-gamt-2023]) x 4.45 "
     "present-value years of lead time (median start ages by eventual severity, 25.5 months, 39 months and 11 years, Stockler-Ipsiroglu "
     "2014, PMID 24268530, weighted by the late-treated severity mix, Khaikin 2018, PMID 29506905) = $5,250; low $2,464 (every child "
     "treated at 25.5 months), high $7,641 (the Washington severity mix). A state health-department estimate. Was an assumed $18,000", 2023),
    # decision D-015: classic MSUD is diagnosed by newborn screening before the report, so the row is a priced zero ($0 value, $0 cost)
    ("ped107", "p_changed", 0.0, 0.0, 0.154, "derived",
     "share of classic MSUD children whose care the genome changes = (share newborn screening misses) x (share still undiagnosed and "
     "before encephalopathy at the about 18-day report) = 0/22 x about 0 = 0: screening missed 0 of 22 classic cases in the German "
     "national cohort (Mengler 2024, PMID 38957900), and untreated classic MSUD reaches encephalopathy by days 4-6 and coma by days 7-10 "
     "(GeneReviews, PMID 20301495), before the report. High 0.154, the exact 95% upper bound on the miss share before the timing factor, "
     "a ceiling only. Variant MSUD, which screening can miss (2 of 11 in the same cohort), would be a branch of its own. Was an assumed "
     "0.04", None),
    ("ped107", "confirmation_cost", 0.0, 0.0, 564.63, "derived",
     "the genome's confirmation work-up per reported child = $0: newborn screening has already diagnosed the classic MSUD child, with its "
     "own confirmatory amino acids, before the report (Mengler 2024, PMID 38957900; GeneReviews, PMID 20301495), so the genome adds no "
     "visit and no test. High $564.63, the CY2026 bundle priced on 2026-10-12, if the family were seen again on the report. Was $564.63",
     2026),
    ("ped109", "action_cost", 93103.0, 13518.0, 171030.0, "derived",
     "nitisinone, diet and monitoring brought forward from the report (about 0.6 months) to the comparator's start at clinical diagnosis "
     "(mean 15.5 months after selective screening, Mayorandan 2014, PMID 25081276): $75,409.88 a year = nitisinone 1.0 mg/kg/day x 7 kg "
     "(labeled default infant weight) x $26.67 per mg (Orfadin 2 mg capsules, the lowest per-mg price of the infant strengths, gross Medicaid "
     "2024 [web:medicaid-sdud-2024]) + tyrosine- and phenylalanine-free medical food $6,615 + 4 monitoring visits x (99214 $119.71 + "
     "succinylacetone $24.09 + amino acids $16.87) [web:cms-physician-by-service-2024], x 1.2346 present-value years = $93,103 (2024 USD). "
     "Low $13,518 (a comparator treated at 3.5 months, at 5 kg); high $171,030 (the initial 1.7 mg/kg/day at the suspension price, $30.22 "
     "per mg). Generic capsules (Par, ANDA 211041, marketed since 2019) cost more per mg in the same data ($31.65 per mg, 1,650 units), and "
     "no NADAC row exists for any nitisinone product. Gross before rebates. Was an assumed $45,000", 2024),
    ("ped025", "sensitivity", 0.74, 0.64, 0.82, "derived",
     "patients with both alleles found = 70/95 (Frigeni 2017, PMID 28841266: 95 US patients confirmed by fibroblast carnitine transport, "
     "after full sequencing and deletion/duplication analysis), 0.737 (exact 95% CI 0.636 to 0.822). Was an assumed 0.9", None),
    # decision D-026: FH's event is complete (a first cardiovascular event before 40), so its four inputs go in together
    ("ped101", "p_changed", 0.93, 0.77, 0.98, "derived",
     "share of LDLR/APOB/PCSK9 P/LP children whom usual care would not find and start on a statin in childhood (the event since "
     "2026-10-30: a first cardiovascular event before 40): universal lipid screening at 9-11 is recommended but rarely done, at most "
     "3 x 2.2% = 6.6% of children tested over ages 9-11 in a US population (Sriram 2017, PMID 29204335), so 1 - 0.066 = 0.93 even if every "
     "tested carrier were found. Low 0.77 counts testing at 17-21 (4.6% a year x 5 years) as childhood identification; high 0.98, because "
     "most tested carriers are not diagnosed either (only 24% of genotype-first carriers meet clinical criteria, Abul-Husn 2016, PMID "
     "28008010). Usual care that reaches carriers as adults belongs to p_avoid's comparator. Was an assumed 0.35", None),
    ("ped101", "p_avoid", 0.033, 0.016, 0.25, "derived",
     "first cardiovascular events (coronary or stroke, including cardiovascular death) before 40 avoided per changed child, from the US CVD "
     "Policy Model's FH screening analysis, which simulates children found at 10 and treated with modeled persistence against US usual "
     "care and does not use Luirink 2019 (Bellows 2026, PMID 41206967, supplement eTables 13, 14 and 17): FH events a lifetime of "
     "screening at 10 with LDL-C 130 mg/dL prevents = 16,182 - (9,018 + 6,478) = 686, among about 5,880 identified FH children = 0.1167 a "
     "child; the share before 40, interpolated between the printed before-35 and before-45 columns after differencing the 130 and 190 "
     "mg/dL columns to isolate FH events = 0.267; 0.1167 x 0.267 / p_changed 0.93 = 0.033. Low 0.016 (the before-35 share, 0.129); 0.065 "
     "with universal genetic testing at 10, which finds every carrier (eTable 17); high 0.25, the observed contrast between children on "
     "statins from childhood and their affected parents by 39 (1% against 26%; Luirink 2019, PMID 31618540), an upper bound against "
     "today's usual care (the parents were clinically ascertained, untreated as children and from an earlier era). A model output, not an "
     "observed contrast; the model counts all events, a small overstatement before 40. Was an assumed 0.08", None),
    ("ped101", "qaly_per_event", 0.53, 0.28, 1.02, "derived",
     "QALYs lost per first cardiovascular event before 40, at birth and 3%, to age 40 (SSA 2023 life table, sexes blended; utility 0.922 "
     "[web:icer-sma-2019]): the fatal share 7/26 = 0.269 (cardiovascular deaths among events in the affected parents, Luirink 2019, PMID "
     "31618540) x the QALYs of a death, plus the nonfatal share x a myocardial infarction's acute disutility 0.0948 and chronic decrement "
     "0.0409 a year to 40 (CVD Policy Model utilities, Bellows 2026, PMID 41206967, eTable 1), at the model's age mix of prevented FH "
     "events before 40 (48.3% before 35, the rest at 35-39; ages spread evenly within each five-year band, an assumption) = 0.53. Low "
     "0.28 (every event at 37); high 1.02 (every event at 30). Was an assumed 2.0", None),
    ("ped101", "cost_avoided", 7021.0, 5915.0, 8916.0, "derived",
     "acute payer cost of a first cardiovascular event before 40, discounted to birth at the same event-age mix as qaly_per_event: "
     "nonfatal events (73%) priced as a myocardial infarction treated with a stent, MS-DRG 322 $17,280.22 + CPT 92928 $528.03 (CY2024 "
     "Medicare national averages [web:cms-inpatient-by-drg-2024] [web:cms-physician-by-service-2024]) / the acute share of first-year cost, "
     "0.68 (61-75%, Fox 2016, PMID 26769473) = $26,189; fatal events (27%, PMID 31618540) the resuscitation bundle, $1,139.83 (A0433 + "
     "92950 + 99291); mean $19,445 (2024 USD) x a mean discount factor of 0.3611 = $7,021. Low $5,915 and high $8,916 (acute share 0.75 "
     "at 37 to 0.61 at 30). Years 2 and 3 after the event are left out, so it is a floor. Was an assumed $120,000", 2024),
    # decision D-027: ARPKD's event is complete (a first variceal hemorrhage before 20 that would come before the usual diagnosis), so its
    # four inputs go in together
    ("ped053", "p_changed", 0.45, 0.29, 0.66, "derived",
     "share of ARPKD children not identified by prenatal ultrasound or neonatal signs, who first present after the first month (the event "
     "since 2026-10-30: a first variceal hemorrhage before 20): 14 of 31 = 0.45 (Capisonda 2003, PMID 12579400); low 0.29, the lower Wilson "
     "bound; high 0.66, 43 of 65 diagnosed at 1 year or later at the Mayo Clinic (Adeva 2006, PMID 16523049), a referral cohort enriched "
     "for later liver presentations. The NIH cohort's 42 of 73 first symptomatic after the first month (0.58; Gunay-Aygun 2013, PMID "
     "23041322) lies inside. Was an assumed 0.3", None),
    ("ped053", "p_avoid", 0.017, 0.012, 0.119, "derived",
     "first variceal hemorrhages avoided per changed child = P(the hemorrhage is the presenting event) x P(portal hypertension found before "
     "it by consensus surveillance, blood counts and ultrasound) x P(prevented by primary prophylaxis once high-risk varices are found). "
     "Only a hemorrhage that would come before the usual diagnosis is avoidable: after it both arms get the same surveillance. 1 of 42 NIH "
     "patients first symptomatic after the first month presented with variceal bleeding, at 6 (Gunay-Aygun 2013, PMID 23041322) = 0.0238; "
     "hypersplenism preceded the bleeding in 6 of 8 ARPKD children who bled (Roy 1997, PMID 9203177) = 0.75; untreated high-risk varices "
     "found at screening endoscopy bled in 75% by 10 years (Ackermann 2026, PMID 40675343), against 4% after primary prophylaxis in "
     "non-cirrhotic portal hypertension (Duché 2017, PMID 27663417): 1 - 0.04 / 0.75 = 0.947. 0.0238 x 0.75 x 0.947 = 0.017. Low 0.012: "
     "efficacy 0.667 from 75% bleeding-free at 10 years after endoscopic prophylaxis in a mostly cirrhotic cohort (Ackermann 2022, PMID "
     "35706101); the one pediatric trial (1 of 12 against 3 of 10, Cifuentes 2021, PMID 33522602) gives 0.013. High 0.119: the exact upper "
     "95% bound on 1 of 42, 0.126, x 0.947 with detection 1 (the earlier bound, 0.068, counted bleeds at any age, 4 of 5 after diagnosis). "
     "One event in a referral cohort, and US practice may not follow the Paris prophylaxis protocol, so 0.947 may overstate. Was an "
     "assumed 0.08", None),
    ("ped053", "qaly_per_event", 0.355, 0.121, 0.367, "derived",
     "QALYs lost per first variceal hemorrhage = 6-week mortality x the discounted QALYs left in the 20-year horizon, at birth and 3%: "
     "0.041 (345 children at 44 sites, Shneider 2026, PMID 42842335) x 10.172 discounted years from 5.5 (the NIH childhood bleeds at 5 and "
     "6, Gunay-Aygun 2013, PMID 23041322) x utility 0.85 (HUI3 median, children with CKD stages 3-5, Francis 2019, PMID 30018070) = 0.355. "
     "Low 0.121 (mortality 0.014 in children not hospitalized); high 0.367 (utility 0.88, CKD stages 1-2). ARPKD is non-cirrhotic, so 4.1% "
     "is likely high for it, and survivors' morbidity (shunts, repeat banding) is not counted. Was an assumed 2.0", None),
    ("ped053", "cost_avoided", 9863.86, 7755.43, 16129.5, "derived",
     "payer cost of a first variceal hemorrhage admission = MS-DRG 369 (major esophageal disorders with CC; the CKD of ARPKD is the CC; "
     "I85.01 and I85.11 are its principal diagnoses, MS-DRG v41 definitions manual) at the CY2024 Medicare national average total payment, "
     "$9,863.86 [web:cms-inpatient-by-drg-2024]. Low $7,755.43 (DRG 370, without CC or MCC); high $16,129.50 (DRG 368, with MCC). The index "
     "admission only, adult-weighted: banding sessions, transfusion and shunt surgery are left out, so it is a floor. Was an assumed "
     "$100,000", 2024),
    # decision D-028: an early Usher result does not bring forward the implant of a type 1 child whose family chooses one, so the person's
    # value is zero; the care the report starts (confirmation, eye surveillance, false-positive work-ups) stays charged, so the row is
    # not a priced zero as MSUD's is
    ("ped057", "p_avoid", 0.0, 0.0, 0.0, "proxy_published",
     "late first cochlear implants (at 8 or older) avoided per changed child = 0 for families who choose an implant: in a genotyped Dutch "
     "implant cohort, all 11 type 1 children implanted in childhood had their implants at a median 13 months (IQR 11 to 19), 8 of them "
     "diagnosed with retinitis pigmentosa only in the years after and 3 not yet diagnosed, so early implantation did not wait for an "
     "Usher diagnosis; the 3 implanted late were adults who had chosen sign language in the Deaf community (2) or grew up abroad (1) "
     "(Fehrmann 2024, PMID 38987893). Newborn hearing screening already finds the deafness, and candidacy follows audiology. The cohort "
     "counts implanted children only: families who rely on sign language, whose choice an early diagnosis of the coming vision loss might "
     "move toward an implant, are unmeasured, so no high value is set (context, not a ceiling: family indecision explained 9.3% of 118 "
     "implant delays of all causes, Fitzpatrick 2015, PMID 26035143). The event is type 1's, 0.35 of the row, and 0.35 x 0 = 0. Was an "
     "assumed 0.08", None),
)

# re-anchored scenario assumptions: still assumptions, set from evidence that bounds them (registry id, parameter, new value, note)
_SCEN_ANCHORED = (
    ("ped103", "cost_avoided", 595.0,
     "the event is now a sudden death, whose payer cost is the emergency response: ambulance A0433 $753.58, CPR 92950 $178.27 and "
     "critical care 99291 $207.98 (CY2024 Medicare national averages [web:cms-physician-by-service-2024]), discounted from age 22: $595 "
     "(2024 USD), $704 from age 16.3. Was an assumed $230,000 for arrest or heart-failure care"),
    ("ped103", "action_cost", 3657.0,
     "guideline surveillance of a phenotype-negative carrier, $307 a round (echocardiogram 93306 $173.10, ECG 93000 $14.20 and visit 99214 "
     "$119.71, CY2024 Medicare [web:cms-physician-by-service-2024]) every 1.5 years to 18 and every 4 years to 38 (2024 AHA/ACC HCM "
     "guideline, PMID 38718139), discounted: $3,657 (2024 USD), a floor (1,524 to 5,122). Was an assumed $25,000"),
    ("ped055", "qaly_per_event", 0.62,
     "QALYs lost by a valproate liver-failure death = utility x the discounted life-years the child would have had in the natural "
     "history: 20 of 24 neurologic-form children died a median 18.5 months after onset at 15.5 months, and 4 survived to 4.2-13 years "
     "(Rötig 2024, PMID 38975049), 2.14 discounted years x utility 0.29 (the severe-disability proxy used for ped028) = 0.62 (0.12 to "
     "1.88; PMID 38845467). Was an assumed 2.0"),
    ("ped055", "action_cost", -50.72,
     "levetiracetam instead of valproate over the treated survival, at NADAC 2026 prices and labeled doses (valproate at a 30 mg/kg/day "
     "default inside the label): -$23.30 a year, -$50.72 discounted, about $0 (-$460 to +$89 across the valproate dose). Was an "
     "assumed $25,000"),
    ("ped088", "p_avoid", 0.27,
     "dialysis-first starts avoided per changed child: 24/27 started on dialysis after a late referral against 52/84 after referral more "
     "than 3 months before kidney replacement, 0.270 (0.075 to 0.399; Boehm 2010, PMID 20522470; direction confirmed by the UK registry, "
     "PMID 26912550). A proxy population, all children reaching kidney replacement in one center, not nephronophthisis. Was an assumed "
     "0.08 for 'late-stage renal presentation'"),
    ("ped088", "qaly_per_event", 0.405,
     "QALYs lost per dialysis-first start = the HUI3 gap between transplant and dialysis, 0.83 - 0.67 = 0.16 (Francis 2019, PMID "
     "30018070), x 2.529 discounted dialysis years before transplant (3.68 years from age 11.4; PMID 29146700 and 26912550) = 0.405 "
     "(0.194 to 0.632). Was an assumed 2.0"),
    ("ped088", "action_cost", 1980.89,
     "surveillance from the result to the usual diagnosis at 8: $277.87 a year (visit, renal tests, urinalysis, blood count, a renal "
     "ultrasound and an eye exam every 2 years; CY2026 CMS rates), 7.129 discounted years = $1,980.89 (1,148.69 to 2,813.08). Was an "
     "assumed $15,000"),
    ("ped053", "action_cost", 931.58,
     "consensus surveillance (PMID 25015577) from the result to the usual diagnosis of a later-presenting child: $152.06 a year (blood "
     "count, visit, renal panel) to age 6 and an abdominal ultrasound at 5 (CY2026 CMS rates) = $931.58 (136.65 to 2,025.03). Was an "
     "assumed $15,000"),
    ("ped057", "action_cost", 1246.88,
     "retinal surveillance from the result to the usual diagnosis at 8: an eye exam and OCT each year ($159.99) and one full-field ERG "
     "at 5 (CY2026 CMS rates) = $1,246.88 (432.90 to 2,283.47). Was an assumed $6,000"),
    ("ped025", "action_cost", 17308.0,
     "L-carnitine and a yearly visit with plasma carnitine from the report to the 20-year horizon, because today's screen-missed child is "
     "treated only after a crisis or a family diagnosis: 1.98 g/day at $1.3739/g (label adult dose, generic solution) + $136.58 a year = "
     "$1,129.50 a year x 15.324 discounted years = $17,308 (9,777 to 37,156; PMID 37927485). Was an assumed $12,000"),
)

# searched, or found but not applied because the parts belong together (registry id, parameter, note)
_SCEN_SEARCHED_NOTES = (
    ("ped102", "cost_avoided", "the event is now an MTC death before 40; no source prints the months of RET-inhibitor therapy or the "
     "total cost per death (selpercatinib lists at $20,600 a month, 2020 USD), so the $250,000 the analyst set for progression stays an "
     "assumption"),
    ("ped076", "p_avoid", "no early-versus-late comparison exists (Weitering 2025, PMID 42170582); for infections a ceiling of about 0.03 "
     "(3 of 100 patients had sepsis outside chemotherapy, Nowak-Wegrzyn 2004, PMID 15069401)"),
    ("ped076", "qaly_per_event", "no A-T utility, cost-effectiveness model or event-specific QALY loss exists"),
    ("ped076", "cost_avoided", "a sepsis admission costs $15,980 (CY2024 Medicare DRG 871/872, discounted from age 2), but it is only "
     "part of the event, so not applied while p_avoid and qaly_per_event are unmeasured"),
    ("ped076", "action_cost", "IVIG over the diagnostic delay gives $2,448 (1,223 to 10,984; PMID 15069401, 31921190, 27799156), not "
     "applied while the event is unmeasured"),
    ("ped055", "sensitivity", "the short-variant sensitivity for biallelic POLG disease is about 1 (0.975 to 1.0; PMID 21880868, "
     "23921535, 38975049); the scaled value, 1.0, stays"),
    ("ped088", "sensitivity", "1 by the branch's definition, the short-variant genotype (gates.md; PMID 29146700)"),
    ("ped057", "p_changed", "0.64 (0.61 to 0.89; Barnett 2025, PMID 40632427), the share of children with confirmed hearing loss not "
     "tested genetically in infancy, not applied: with p_avoid 0 it moves no QALY, and the event's three factors are incomplete while the "
     "sign-language pathway is unmeasured (decision D-028); at 0.64 the eye surveillance charged would rise by $299 a child"),
    ("ped057", "qaly_per_event", "1.14 (0.84 to 2.43; Semenov 2013, PMID 23558665), and at least 2.43 at the event's 8-year threshold "
     "(Cheng 2000, PMID 10938174), moot while p_avoid is 0"),
    ("ped057", "cost_avoided", "$0 (0 to 596; PMID 23558665) for a late implant, moot while p_avoid is 0"),
    ("ped047", "p_changed", "0.667 (0.17 to 0.84; Pizzuto 2026, PMID 42573089) for the event, severe-to-profound impairment, which "
     "the branch alignment makes 0.667 x 0.2537 = 0.169. Not applied: p_avoid is only bounded, and sourcing the key would skip the "
     "alignment factor and overstate it about fourfold"),
    ("ped047", "p_avoid", "bounded 0 to 0.42, with no central value (Jadhav 2026, PMID 42081271)"),
    ("ped047", "qaly_per_event", "3.85 (3.1 to 5.9; Carroll 2009 utilities, PMID 19394030), not applied without p_avoid"),
    ("ped047", "cost_avoided", "no study found (PMID 42015153, 42081271 and 14749614 give proxies only)"),
    ("ped025", "p_avoid", "no early-versus-late comparison for a first crisis in a screen-missed child; the Faroese and maternal cohorts "
     "give anchors only (PMID 23963628, 31373028, 37927485, 36321377)"),
    ("ped025", "qaly_per_event", "no utility or QALY loss for a primary carnitine deficiency crisis exists (spectrum: PMID 28841266)"),
    ("ped025", "cost_avoided", "$14,516 for a crisis admission (CY2024 Medicare DRG 642), not applied while p_avoid and qaly_per_event "
     "are unmeasured"),
    ("ped106", "sensitivity", "1.0 (22 of 22 registry patients' variants found; Khaikin 2018, PMID 29506905; spectrum PMID 24415674), "
     "upper-biased because registry entry may have required a molecular diagnosis, so the analyst's 0.85 stays"),
    ("ped109", "p_changed", "needs the 2026 count of US programs screening with succinylacetone (0.003 to 0.19; PMID 25066104, "
     "39728402), so the analyst's 0.04 stays"),
    ("ped109", "sensitivity", "0.88 (0.47 to 1.0) in one population's allele spectrum (PMID 31568711), not transferable as a US value"),
    ("ped107", "p_avoid", "the only contrast is screening against symptomatic identification (PMID 39431354), not a genome report; moot "
     "while p_changed is 0"),
    ("ped107", "qaly_per_event", "2.68 (2.68 to 5.7; mortality 14.6% after symptomatic identification against 3% after screening, PMID "
     "39431354), moot while p_changed is 0"),
    ("ped107", "cost_avoided", "$14,516 (CY2024 Medicare DRG 642; high $218,514, PMID 35790647), moot while p_changed is 0"),
    ("ped107", "action_cost", "moot while p_changed is 0: no child's care changes, so no action is charged"),
    ("ped107", "sensitivity", "no population value; examples only (PMID 39456016, 31112740)"),
)


def _scenarios() -> dict[str, tuple[int, dict]]:
    """Registry id -> (ease rank, the analyst's own parameters) for every analyst scenario."""
    reg = json.loads(_REGISTRY.read_text(encoding="utf-8"))
    return {c["id"]: (c["analyst_scenario"]["ease_rank"], c["analyst_scenario"]["parameters"])
            for c in reg["conditions"] if c.get("analyst_scenario")}


def _apply_scenarios(pm) -> None:
    pm.SCEN_RESEARCHED_2026_10_30 = SCEN_RESEARCHED_2026_10_30
    rec = SCEN_RESEARCHED_2026_10_30
    scen = _scenarios()
    for sid, key, value, low, high, tier, basis, price_year in _SCEN_VALUES:
        rank, raw = scen[sid]
        was = pm.SCEN_SOURCED.get(rank, {}).get(key, {}).get("value", raw[key])
        pm._scen(rank, key, value, low, high, tier, basis, price_year=price_year)
        rec.setdefault(sid, {})[key] = {"was": was, "now": value, "tier": tier}
    for sid, key, value, note in _SCEN_ANCHORED:
        rank, raw = scen[sid]
        assert (rank, key) not in pm.SCEN_SCALE and key not in pm.SCEN_SOURCED.get(rank, {}), (sid, key)
        pm.SCEN_SCALE[(rank, key)] = (value / raw[key], f"re-anchored {_DATE}, still an assumption: {note}")
        rec.setdefault(sid, {})[key] = {"was": raw[key], "now": value, "tier": "assumption"}
    for sid, key, note in _SCEN_SEARCHED_NOTES:
        rank, raw = scen[sid]
        old = pm.SCEN_SEARCHED.get((rank, key))
        pm.SCEN_SEARCHED[(rank, key)] = (f"{old}; " if old else "") + f"searched {_DATE}: {note}"
        rec.setdefault(sid, {}).setdefault(key, {"was": raw[key], "now": raw[key], "tier": "assumption", "searched_only": True})
    # SCID: Chan 2011 states its costs in 2005 dollars, so the action cost's price year is 2005, not 2010 (its value is 0, so only the
    # label and the restated high end move)
    # MSUD's row is a priced zero; the engine row says why (decision D-015)
    pm.SCEN_GATES.setdefault(scen["ped107"][0], {})["scope_note"] = (
        "valued at zero: classic MSUD is diagnosed by newborn screening before the genome report, so the result changes no care and adds "
        "no confirmation (Mengler 2024, PMID 38957900)")
    # ARPKD's zero harms rest on the incidence check nephronophthisis uses: the admitted count is below the clinical incidence (decision D-016)
    pm.SCEN_GATES.setdefault(scen["ped053"][0], {})["harms_zero_checked"] = True
    # Usher's row is valued at zero for the person, while the insurer still pays for the care the report starts (decision D-028)
    pm.SCEN_GATES.setdefault(scen["ped057"][0], {})["scope_note"] = (
        "valued at zero: newborn hearing screening already finds the deafness, and type 1 children implanted in childhood had their "
        "implants at a median 13 months, before any Usher diagnosis (Fehrmann 2024, PMID 38987893); families who rely on sign language, "
        "whose choice an early diagnosis might change, are unmeasured. The insurer still pays for the confirmation, the eye surveillance "
        "and the false-positive work-ups the report starts")
    action = pm.SCEN_SOURCED[scen["ped082"][0]]["action_cost"]
    action["price_year"] = 2005
    action["basis"] = f"{action['basis']}; price year corrected {_DATE}: Chan 2011 (PMID 21810544) states its costs in 2005 dollars"


def _record(model: str, name: str, p: dict, tier: str, value, **flags) -> None:
    RESEARCHED_2026_10_30.setdefault(model, {})[name] = {"was": p["value"], "was_tier": p["tier"], "now": value, "tier": tier,
                                                         **flags}


def _relabel(pm, model: str, name: str, tier: str, note: str) -> None:
    """Keep the value; give it the tier its basis already supports, and say why."""
    p = pm.MODELS[model][1][name]
    _record(model, name, p, tier, p["value"])
    p["tier"] = tier
    p["basis"] = f"{p['basis']}; tier {tier} since {_DATE}: {note}"


def _range(pm, model: str, name: str, lo: float, hi: float, note: str) -> None:
    """Keep the value and tier; re-anchor the one-way range on the evidence, with the PSA range clamped inside it."""
    p = pm.MODELS[model][1][name]
    _record(model, name, p, p["tier"], p["value"], range_only=True)
    p["basis"] = f"{p['basis']}; range re-anchored {_DATE}: {note}"
    lo, hi = min(lo, p["value"]), max(hi, p["value"])
    pm.RANGES[model] = [r for r in pm.RANGES.get(model, []) if r[0] != name] + [(name, lo, hi)]
    ps = next(((a, b) for k, a, b in pm.PSA_RANGES.get(model, []) if k == name), None)
    if ps and (ps[0] < lo or ps[1] > hi):
        a, b = max(ps[0], lo), min(ps[1], hi)
        pm.PSA_RANGES[model] = [r for r in pm.PSA_RANGES[model] if r[0] != name] + [(name, *((a, b) if a <= b else (lo, hi)))]


def _note(pm, model: str, name: str, label: str, note: str, **flags) -> None:
    """Keep the value, tier and range; add what was found to the basis."""
    p = pm.MODELS[model][1][name]
    _record(model, name, p, p["tier"], p["value"], **flags)
    p["basis"] = f"{p['basis']}; {label} {_DATE}: {note}"


def _decide(pm, model, name: str, value: float) -> None:
    """Set a policy weight to the project's value. The tier, the ranges (which must already hold the value) and the basis so far stay."""
    p = pm.MODELS[model][1][name]
    assert all(lo <= value <= hi for t in (pm.RANGES, pm.PSA_RANGES) for k, lo, hi in t.get(model, []) if k == name), (model, name)
    pm.REPLACED.setdefault(model, {})[name] = {"was": p["value"], "was_tier": p["tier"], "now": value, "tier": p["tier"]}
    RESEARCHED_2026_10_30.setdefault(model, {}).setdefault(name, {"was": p["value"], "was_tier": p["tier"], "tier": p["tier"]})
    RESEARCHED_2026_10_30[model][name].update(now=value, policy_weight=True)
    p["basis"] = f"{p['basis']}; set by the owner to {value:g} (decision D-011; was {p['value']:g})"
    p["value"] = value

def _price_years(pm) -> None:
    for model, name, year, note in _PRICE_YEARS:
        p = pm.MODELS[model][1][name]
        assert "price_year" not in p, (model, name)
        _record(model, name, p, p["tier"], p["value"], price_year=year)
        p["price_year"] = year
        p["basis"] = f"{p['basis']}; price year {year} (decision D-012): {note}"
    for model, name in _PRICE_YEAR_UNSTATED:
        pm.PRICE_YEAR_UNSTATED[model] = (*pm.PRICE_YEAR_UNSTATED.get(model, ()), name)
    for model in _RESTATED:
        assert model not in pm.PRICE_YEARS, model
        pm.PRICE_YEARS[model] = {k: p["price_year"] for k, p in pm.MODELS[model][1].items() if "price_year" in p}
        pm.PRICE_YEAR_UNSTATED.setdefault(model, ())

def _apc_us_costs(pm) -> None:
    """Register APC as restated and set its two costs at US prices with stated years (decision D-020)."""
    pm.PRICE_YEARS["apc"] = {k: p["price_year"] for k, p in pm.MODELS["apc"][1].items() if "price_year" in p}
    pm.PRICE_YEAR_UNSTATED.setdefault("apc", ())
    for name, value, basis, rng, psa, year in _APC_COSTS:
        history = "".join(f"; {s.strip()}" for s in _SEARCH_RECORD.findall(pm.MODELS["apc"][1][name]["basis"]))
        pm._research("apc", name, value, "derived", basis + history, rng=rng, psa=psa, price_year=year, record=RESEARCHED_2026_10_30)


def _glut1_avoided_cost(pm) -> None:
    """GLUT1's avoided cost is a Canadian diagnostic-care cost, converted to 2024 US dollars (decision D-021)."""
    from econ.parameters.currency import to_usd
    year, low, high = (to_usd(c / 4.1, "CAD", 2021) for c in (11_683.0, 9_200.0, 14_166.0))
    basis = (f"diagnostic work-up a genomic diagnosis avoids, a year of the delay: the standard diagnostic care of children with "
             f"initially unexplained developmental delay, intellectual disability or seizure disorders (two-thirds without seizures) "
             f"costs C$11,683 a child over 10 years (95% CI 9,200 to 14,166; 2021 Canadian dollars, discounted at 1.5%; laboratory, "
             f"imaging, physiologic and genetic tests only) in British Columbia (Regier 2024, PMID 38205742), / the 4.1-year delay = "
             f"C$2,849.51 a year. {year.label} [web:fed-g5a-archive] [web:worldbank-ppp]. It leaves out antiseizure drugs and seizure "
             f"admissions, which nothing measured; the high, the earlier assumed $6,000, stands for them. The model scales it with "
             f"years_earlier, which the source does not. Range ${low.value:,.2f} to ${high.value:,.2f} from the source's interval. Was "
             f"$2,850, described as diagnostic and seizure cost in children with epilepsy")
    pm._research("glut1", "avoided_cost_year", round(year.value, 2), "proxy_published", basis, rng=(round(low.value, 2), 6000.0),
                 psa=(round(low.value, 2), round(high.value, 2)), price_year=2024, record=RESEARCHED_2026_10_30)


def _psa_within(pm, model: str, name: str, value: float, rng: tuple) -> tuple:
    """The old PSA range clamped into the new one-way range; the whole new range when the clamp no longer holds the
    new base (a PSA range outside the evidence would widen the one-way range back out)."""
    old = next(((a, b) for k, a, b in pm.PSA_RANGES.get(model, []) if k == name), None)
    if old is None:
        return rng
    lo, hi = max(old[0], rng[0]), min(old[1], rng[1])
    return (lo, hi) if lo <= value <= hi else rng


def _fix_tsc_citation(pm) -> None:
    """The basis gave Lo 2021's Dravet range (0.17 to 0.78) as Lo 2022; Lo 2022's TSC range is -0.234 to 0.725."""
    p = pm.MODELS["tsc"][1]["qaly_per_dre_avoided"]
    p["basis"] = p["basis"].replace("seizure-state utilities span 0.17 to 0.78 (Lo 2022)",
                                    "TSC seizure-state time trade-off utilities span -0.234 to 0.725 (Lo 2022, PMID 34524653)")


def apply(pm) -> None:
    """Apply the 2026-10-30 research to the models of `pm` (econ.research.pediatric_models)."""
    pm.RESEARCHED_2026_10_30 = RESEARCHED_2026_10_30
    # NF1 (held): two single CY2024 Medicare national average allowed amounts, read from the CMS dataset the basis names;
    # the 2026-10-16 research recorded them as published, but only four NF1 inputs were relabeled then.
    for name in ("exam_cost", "visit_cost"):
        _relabel(pm, "nf1", name, "published",
                 "a single published US price, the CY2024 Medicare national average allowed amount [web:cms-physician-by-service-2024]")
    # Alagille (held): the same kind of single published price, missed then (decision D-019)
    _relabel(pm, "alagille", "c_surv_visit", "published",
             "a single published US price, the CY2024 Medicare national average allowed amount [web:cms-physician-by-service-2024]")
    _fix_tsc_citation(pm)
    for model, name, value, tier, basis, rng, *psa in _VALUES:
        # the earlier search records stay with the input (only them: other old wording, such as a "labeled default",
        # would change how the new basis is graded); a sixth item is an explicit PSA range, None for none
        history = "".join(f"; {s.strip()}" for s in _SEARCH_RECORD.findall(pm.MODELS[model][1][name]["basis"]))
        pm._research(model, name, value, tier, basis + history, rng=rng,
                     psa=psa[0] if psa and psa[0] else _psa_within(pm, model, name, value, rng), record=RESEARCHED_2026_10_30)
        if psa and psa[0] is None:
            pm.PSA_RANGES[model] = [r for r in pm.PSA_RANGES.get(model, []) if r[0] != name]
    for model, name, lo, hi, note, *psa in _RANGES:
        _range(pm, model, name, lo, hi, note)
        if psa:           # an explicit PSA range, inside the one-way range
            pm.PSA_RANGES[model] = [r for r in pm.PSA_RANGES[model] if r[0] != name] + [(name, *psa[0])]
    for model, name, note in _SEARCHED:
        _note(pm, model, name, "searched", "no value measuring this quantity: " + note, searched_only=True)
    for model, name, note, *decision in _WEIGHTS:
        label = f"policy weight, the owner's choice (decision {decision[0]}); evidence" if decision else \
            "policy weight, for the owner to decide; evidence"
        _note(pm, model, name, label, note, policy_weight=True)
    for model, name, value in _DECIDED:
        _decide(pm, model, name, value)
    # Marfan: the GenTAC contrast is the model's own comparison, but its size was not read verbatim (decision D-023)
    _note(pm, "marfan", "post_dissection_decrement", "evidence found 2026-11-01, not applied",
          "GenTAC compared Marfan patients after emergency repair of a dissection with those after elective surgery, the model's own "
          "comparison, and found lower SF-36 activity scores (p = 0.04) and marginally lower Karnofsky scores (p = 0.06) about 5 to 6 years "
          "later (Song 2012, PMID 22104675); an effect of about 0.46 SD, mapped by the SD of the EQ-5D-5L index in German Marfan adults "
          "(Andonian 2021, PMID 33968637), would give about 0.07, but the table values were not read verbatim, so 0.05 stays")
    # GLUT1: half of genome-found carriers mild, with drug-responsive epilepsy: (0.643 - (0.5 x 12/21 + 0.5 x 7/78)) x 12/13 (decision D-024)
    pm.SCENARIOS.setdefault("glut1", {})["half of genome-found carriers mild, their seizures remitting on drugs"] = {"efficacy_share": 0.29}
    # the earlier bases of two weights set to 0 stay as recorded scenarios, so the inputs they switch on keep a live range
    pm.SCENARIOS.setdefault("otc", {})["chronic scavenger for 5% of screen-detected attenuated males"] = {"early_start_male": 0.05}
    pm.SCENARIOS.setdefault("gaucher", {})["ERT started on a biomarker rise in half of the children who never need it"] = {"p_overtreat": 0.5}
    for model, name, note in _ALTERNATIVES:
        _note(pm, model, name, "alternative found, not applied", note, alternative=True)
    _apply_scenarios(pm)
    _price_years(pm)
    _apc_us_costs(pm)
    _glut1_avoided_cost(pm)
    # NF2: at the researched effect (at most 0.0014 a year) the cap on the removed share never binds, so its range moves nothing
    pm._drop_range("nf2", ["effect_cap"])
    _note(pm, "nf2", "effect_cap", "no one-way or PSA range since", "the cap binds only far above the researched "
          "effect_per_year (0 to 0.0014), where it never moves the result", range_only=True)
