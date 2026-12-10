# Unit 1: DM1 (DMPK CTG expansion) cardiac surveillance

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Decision: a person found to carry a DM1 expansion gets consensus cardiac surveillance (ECG and ambulatory ECG, electrophysiology study when indicated, prophylactic pacemaker or ICD).

Engine form: NMB = p_event x rrr x (QALYs lost per event x $118,891.36 + cost of event x 0.60) x discount - cost of acting.

## Recommended engine chain (read this first)

Keep p_event and rrr in the SAME population. The only effect estimate (Wahbi 2012) applies to DM1 adults with a conduction delay (PR > 200 ms or QRS > 100 ms). Do not apply its relative risk reduction to an all-carrier sudden-death rate.

| Step | Value | Derivation |
|---|---|---|
| Share of DM1 adults with conduction delay at referral | 53.2% | 486 / 914 (Wahbi 2012 abstract) |
| Sudden-death risk in that group without invasive strategy | 11.0% over median 7.4 years (about 1.5% per year) | 16 / 145 = 0.110; 16 / (145 x 7.4) = 16 / 1,073 = 1.49% per year (median used as mean follow-up, so approximate) |
| rrr for sudden death (EP-guided prophylactic pacing) | 0.72 to 0.76 | 1 - HR 0.28 and 1 - HR 0.24 |
| QALYs lost per sudden death | about 5.3 to 5.5 QALYs undiscounted at an ASSUMED age 53 at sudden death (sensitivity: 8.2 to 8.6 at age 45; 4.5 to 4.8 at age 55); LOW confidence, a lower bound (see Input 9) | DM1 remaining life-years from the de Die-Smulders survival points (7.8 years from age 53, ages 53 to 65 only) x utility 0.678 to 0.710 |
| Cost of the event | about $0 | Sudden death itself generates little treatment cost; no source read prices emergency response. State as an explicit zero. |
| Cost of acting | pacemaker implant $10,673 (Medicare HOPD, 2023) or commercial ranges; plus surveillance tests (ECG/Holter unit costs NOT sourced, a gap) | Input 10 to 12 |

Use the sudden-death HR as rrr and QALYs lost per sudden death as the payoff. The overall-survival HR (0.47 to 0.61) is a cross-check only; feeding both double counts.

## Inputs

### Input 1. Annual sudden-death incidence, DM1 and DM2 (expert consensus range)
- Value: 0.53% to 1.16% per year
- Unit: probability per year
- Population: DM1 and DM2 patients (mixed cohorts cited by the writing group)
- Source: Groh WJ et al. 2022 HRS expert consensus statement on evaluation and management of arrhythmic risk in neuromuscular disorders. Heart Rhythm 2022;19(10):e61-e120. PMID 35500790. DOI 10.1016/j.hrthm.2022.04.022
- Quote: "annual incidence of sudden death in DM1 and DM2 is between 0.53% and 1.16%"
- What I read: the author manuscript labeled "CONFIDENTIAL DRAFT FOR REVIEW ONLY" (titled "2021 HRS Expert Consensus Statement"), posted on UCL Discovery (discovery.ucl.ac.uk/10149684), pages 29 to 37 (DM1/DM2 sections). I did NOT read the final published Heart Rhythm text.
- Confidence: medium (draft wording; final text may differ slightly)
- Caveats: range spans cohorts with and without device therapy; referral-center adults.

### Input 2. Sudden-death rate, adult DM1 (Groh 2008), corroboration
- Value: 1.17% per year (derived)
- Unit: probability per year
- Population: 406 adults with genetically confirmed DM1, US neuromuscular clinics
- Source: Groh WJ et al. Electrocardiographic abnormalities and sudden death in myotonic dystrophy type 1. N Engl J Med 2008;358:2688-97. PMID 18565861. DOI 10.1056/NEJMoa062800
- Quote: "there were 27 sudden deaths" (paraphrase: over a mean 5.7-year follow-up, 81 of 406 died)
- Derivation: 27 / (406 x 5.7) = 27 / 2,314.2 person-years = 1.17% per year. Matches the HRS upper bound.
- Other abstract results: severe ECG abnormality relative risk 3.30 (95% CI 1.24 to 8.78); atrial tachyarrhythmia relative risk 5.18 (2.28 to 11.77).
- What I read: abstract only (NEJM returned HTTP 403).
- Confidence: medium-high for the rate; person-years approximated from mean follow-up.
- Caveats: some patients received pacemakers or ICDs during follow-up, so this is not a pure untreated rate.

### Input 3. Sudden death, large French cohort (Wahbi 2017), lower bound
- Value: 39 sudden deaths among 1,388 adults over a median 10 years; crude 2.8% cumulative, about 0.28% per year
- Population: 1,388 adults with DM1, six French centers, 2000 to 2013
- Source: Wahbi K et al. Incidence and predictors of sudden death, major conduction defects and sustained ventricular tachyarrhythmias in 1388 patients with myotonic dystrophy type 1. Eur Heart J 2017;38(10):751-758. PMID 27941019. DOI 10.1093/eurheartj/ehw569
- Quote: "Over a median 10-year follow-up, 253 (18.2%) patients died, 39 (3.6%) suddenly."
- Derivation: 39 / 1,388 = 2.8% (the abstract prints 3.6%; the mismatch is in the source and is not explained in the abstract, possibly a different denominator). Per year: 39 / (1,388 x 10) = 0.28% per year (median used as mean).
- Other abstract results: major conduction defects requiring pacing developed in 143 (19.3%); sustained VT in 26 (2.3%).
- What I read: abstract only.
- Confidence: medium
- Caveats: managed in French centers that practice systematic surveillance and prophylactic pacing, so this is a TREATED rate; it is consistent with surveillance lowering sudden death but is not a no-surveillance baseline.

### Input 4. Effect of EP-guided prophylactic pacing on sudden death (rrr)
- Value: adjusted HR for sudden death 0.24 to 0.28, so rrr 0.72 to 0.76
- Unit: hazard ratio (invasive vs noninvasive strategy)
- Population: 486 DM1 adults with PR > 200 ms and/or QRS > 100 ms, DM1 Heart Registry, Paris, 2000 to 2009 (341 invasive, 145 noninvasive)
- Source: Wahbi K et al. Electrophysiological study with prophylactic pacing and survival in adults with myotonic dystrophy and conduction system disease. JAMA 2012;307(12):1292-1301. PMID 22453570. DOI 10.1001/jama.2012.346
- Quote: "with HRs ranging from 0.24 (95% CI, 0.10-0.56; P = .001)" (paraphrase: upper end 0.28, 95% CI 0.13 to 0.61; sudden deaths were 10 in the invasive group and 16 in the noninvasive group)
- Overall survival (cross-check only, do not add to the chain): adjusted HRs "ranging from 0.47 (95% CI, 0.26-0.84; P = .01)" to 0.61 (0.38 to 0.99).
- Derivations: rrr = 1 - 0.28 = 0.72 and 1 - 0.24 = 0.76. Sudden death noninvasive 16/145 = 11.0%; invasive 10/341 = 2.9% (crude, median 7.4 years).
- What I read: abstract; the HRS draft (supportive text item 5, page 34) restates the same HRs.
- Confidence: medium (retrospective, propensity-adjusted, single center, France)
- Caveats: not randomized; the eligible group is the conduction-delay subgroup only.

### Input 5. Share of DM1 adults eligible for the invasive strategy (conduction delay)
- Value: 53.2%
- Population: 914 consecutive DM1 adults, Pitie-Salpetriere, Paris
- Source: Wahbi 2012 (as Input 4)
- Quote: "Among 486 patients whose electrocardiogram showed a PR interval greater than 200 milliseconds"
- Derivation: 486 / 914 = 0.532
- What I read: abstract
- Confidence: medium; referral population, likely more affected than a WGS-detected carrier.

### Input 6. Consensus recommendations (what "acting" consists of)
Source A: Ashizawa T et al. Consensus-based care recommendations for adults with myotonic dystrophy type 1. Neurol Clin Pract 2018;8(6):507-520. PMID 30588381. PMC6294540. DOI 10.1212/CPJ.0000000000000531. Read: full text (PMC).
- "Cardiac complications are the second leading cause of death in DM1."
- "Refer patients with cardiac symptoms, abnormal annual or biennial ECG indicative of cardiac involvement"
- and "patients aged above 40 years without previous cardiac evaluation" (to a DM1-experienced center)
- Threshold for the engine: "An expansion of 50 repeats or higher is consistent with a diagnosis of DM1."

Source B: HRS draft (as Input 1). Class of recommendation (COR) and level of evidence (LOE) as printed in the draft:
- COR 1, B-NR: evaluation with "physical examination, ECG, ambulatory ECG, and cardiac imaging" (paraphrase: at diagnosis, with periodic retesting even without cardiac symptoms)
- COR 2a, B-NR (pacing): "marked first-degree AV block (PR interval >240 ms) or intraventricular conduction delay" (native QRS > 120 ms), pacemaker "reasonable"
- COR 2a, B-NR: "with HV interval ≥70 ms on electrophysiological study, permanent pacemaker implantation is reasonable"
- COR 2a, B-NR (EP study in symptomatic mild-moderate conduction disease): "electrophysiological testing is reasonable for risk stratification for AV block and sudden cardiac death"
- COR 2b, B-NR: "in whom permanent pacemaker implantation is indicated, ICD therapy may be considered"
- COR 1, B-NR: in DM1/DM2 where ICD is planned, a system with pacing capability is recommended.
- Follow-up interval: "Annual follow-up and arrhythmia evaluation, even in asymptomatic patients"
- Strategy equivalence: "these approaches are comparable"; "cost-effectiveness of these two approaches have not been systematically compared"
- ECG criteria accuracy for sudden death: "positive predictive value of 12.1%, and negative predictive value of 97.1%" (sensitivity 74.1%, specificity 61.7%)
- Confidence: medium (draft text)

### Input 7. Anesthesia complication risk
- Value: 8.2% perioperative complications after a first general anesthetic (16 of 18 pulmonary; 5 acute ventilatory failure)
- Population: 219 DM patients, Chicoutimi Hospital, Quebec, Canada
- Source: Mathieu J et al. Anesthetic and surgical complications in 219 cases of myotonic dystrophy. Neurology 1997;49(6):1646-50. PMID 9409361. DOI 10.1212/wnl.49.6.1646
- Quotes: "The overall frequency of complications was 8.2% (18 of 219)."; "Most complications (16 of 18) were pulmonary"
- Risk factors: upper abdominal surgery OR 24.4 (4.0 to 149.3); proximal limb weakness OR 14.1 (1.5 to 134.4).
- Consensus text (Ashizawa 2018): "Most serious complications occur in the postanesthesia period."
- What I read: abstract (Mathieu); full text (Ashizawa).
- Confidence: medium; old (pre-1997 practice), Canadian, no counterfactual for how much "knowing" lowers the risk. No source read quantifies the reduction from forewarning the anesthesiologist, so this is NOT engine-ready as an rrr.

### Input 8. Survival and age at death in DM1 (for life-years lost)
- Mathieu J et al. A 10-year study of mortality in a cohort of patients with myotonic dystrophy. Neurology 1999;52(8):1658-62. PMID 10331695. DOI 10.1212/wnl.52.8.1658. Quote: "The mean age at death (53.2 years, range 24 to 81)". Also 8 of 75 deaths (11%) were sudden. Quebec, Canada. Abstract read.
- de Die-Smulders CE et al. Age and causes of death in adult-onset myotonic dystrophy. Brain 1998;121:1557-63. PMID 9712016. DOI 10.1093/brain/121.8.1557. Quote: "The median survival was 60 years for males and 59 years for females." Netherlands. Abstract read.
- Rakocevic Stojanovic V et al. Cardiologic predictors of sudden death in patients with myotonic dystrophy type 1. J Clin Neurosci 2013;20(7):1002-6. PMID 23683744. DOI 10.1016/j.jocn.2012.09.014. Quote: "The mean age at death was 55.6±12.5 years." Sudden death 41.7% of deaths. Serbia. Abstract read.
- Missing input: mean age AT SUDDEN DEATH in DM1. Not in any abstract read; Groh 2008 and Wahbi 2012/2017 full texts were not accessible.

### Input 9. Health-state utility in adult DM1
- Value: SF-6D median 0.710 (employed) and 0.678 (unemployed)
- Population: adults with DM1 in one included study (Heatwole et al., US, as cited by the review)
- Source: Landfeldt E et al. Health-Related Quality of Life in Patients with Adult-Onset Myotonic Dystrophy Type 1: A Systematic Review. Patient 2019;12(4):365-373. PMID 30714084. PMC6598969. DOI 10.1007/s40271-019-00357-y
- Quote: "median utility was estimated at 0.710 for employed patients and 0.678"
- What I read: full text (PMC). The review notes this is the only utility estimate found and that the pooled value was not reported.
- Confidence: low-medium; SF-6D (not EQ-5D), subgroup medians.
- Secondary: Beauchesne W et al. Neuromuscul Disord 2021;31(3):226-231. PMID 33509648. Canada, 72 DM1 patients: "EQ-5D index scores: 0.532±0.230 vs. 0.823±0.208" (therapeutic vs non-therapeutic cannabis users; not a representative mean). Abstract read.

DERIVATION, QALYs lost per sudden death (LOW confidence, labeled):
- Counterfactual is DM1 survival, not general-population survival: a person whose sudden death is prevented still dies of DM1 (respiratory failure is the leading cause).
- (An earlier draft subtracted mean age at death from median survival; that compares two summaries of one distribution and is NOT remaining life expectancy. Replaced below.)
- Survival points (de Die-Smulders 1998 abstract, survival from age 15): 88% to age 45 and 18% to age 65 (observed survival to ages 25, 45 and 65 "was 99%, 88% and 18%").
- ASSUMPTION: age at sudden death = 53 (Mathieu's mean age at all-cause death, 53.2; the mean age at SUDDEN death was not found). ASSUMPTION: survival declines linearly between 45 and 65.
- S(53) = 0.88 - 8 x (0.70 / 20) = 0.88 - 0.28 = 0.60.
- Expected years lived from 53 to 65 given alive at 53 = 12 x (0.60 + 0.18) / 2 / 0.60 = 4.68 / 0.60 = 7.8 years. This EXCLUDES any survival past 65 (18% are alive at 65), so it is a lower bound.
- QALYs = 7.8 x 0.678 = 5.29 to 7.8 x 0.710 = 5.54 (undiscounted).
- Sensitivity on the assumed age: age 45: S = 0.88; years to 65 = 20 x (0.88 + 0.18) / 2 / 0.88 = 12.05; QALYs 8.17 to 8.55. Age 55: S = 0.53; years to 65 = 10 x (0.53 + 0.18) / 2 / 0.53 = 6.70; QALYs 4.54 to 4.76.
- Direction of bias: up (post-65 survival excluded) and down (a person with conduction disease whose sudden death is averted probably has worse-than-average remaining DM1 survival; Lans 2026 reports mostly non-arrhythmic deaths after pacing). Keep LOW confidence; replace when the age at sudden death and a survival curve for paced DM1 patients are sourced.

### Input 10. Pacemaker implant cost (Medicare)
- Value: $10,673 (hospital outpatient department, HOPD); $8,131 (ambulatory surgery center, ASC)
- Price year: 2023
- Population: Medicare fee-for-service, CPT 33208 (dual-chamber pacemaker)
- Source: Puri P et al. Shifting sites of care in electrophysiology. Heart Rhythm 2025;23(9):2044-2049. PMID 40953741. DOI 10.1016/j.hrthm.2025.09.020
- Quote: "code 33208) cost $8131 in ASCs vs $10,673 in HOPDs"
- What I read: abstract only.
- Confidence: medium-high for Medicare payment; excludes follow-up and complications.

### Input 11. Pacemaker and ICD implant prices (commercial, US)
- Values (medians by insurer; a RANGE across 4 insurers, not a pooled median; do not take a midpoint):
  - Pacemaker insertion, facility: $6,366 (Aetna) to $17,678 (UnitedHealthcare); professional: $344 to $885
  - ICD placement, facility: $6,674 (Aetna) to $36,269 (UnitedHealthcare); professional: $610 to $1,581
- Price year: 2023 contract year (Transparency in Coverage data pulled April 2025)
- Source: Philips AP et al. Commercial Price Variation for Common Cardiovascular Services Across 4 Major US Insurers. JAMA Netw Open 2026;9(7):e2623326. PMID 42461633. PMC13377394. DOI 10.1001/jamanetworkopen.2026.23326
- Quotes: "Median facility fees for permanent pacemaker insertion ranged from $6366"; "median professional fees ranged from $344 (IQR, $261-$496) for Aetna to $885"
- What I read: full text (PMC); the per-CPT tables (ECG, Holter) are in eTables I could not read.
- Confidence: medium-high.

### Input 12. Pacemaker complication burden (adds to cost of acting)
- Values: net 3-year complication rate about 15% (single-chamber) and 16% (dual-chamber); acute infection 1.15% at incremental cost $80,247; lead revision 3.51% at $9,296
- Population: 72,701 US transvenous pacemaker implants, MarketScan, 2010 to 2014, mean age 75
- Source: Cantillon DJ et al. Complications and Health Care Costs Associated With Transvenous Cardiac Pacemakers in a Nationwide Assessment. JACC Clin Electrophysiol 2017;3(11):1296-1305. PMID 29759627. DOI 10.1016/j.jacep.2017.05.007
- Quotes: "The net 3-year event rates were approximately 15% and 16%."; "infection (1.15%, $80,247)"
- Price year: NOT stated in the abstract (claims 2010 to 2014).
- What I read: abstract. Industry-funded (Abbott authors).
- Confidence: medium.

### Input 13. Annual cost of illness, myotonic dystrophy (US)
- Value: $32,236 per patient per year (medical + nonmedical + lost income)
- Price year: NOT stated in what I read (published 2014)
- Population: US myotonic dystrophy patients (type not separated), commercial and Medicare claims plus MDA family survey
- Source: Larkindale J et al. Cost of illness for neuromuscular diseases in the United States. Muscle Nerve 2014;49(3):431-8. PMID 23836444. DOI 10.1002/mus.23942
- Quote: "annual per-patient costs to be $63,693 for ALS" ... "$32,236 for DM"
- What I read: abstract only (Wiley returned HTTP 403).
- Confidence: medium; includes indirect costs, so not a pure health-sector cost.

### Input 14. Real-world caution: prophylactic pacing cohort
- Lans M et al. Cardiac pacing in myotonic dystrophy type 1. Int J Cardiol 2026;462:134679. PMID 42468690. DOI 10.1016/j.ijcard.2026.134679. Sweden, 102 prophylactic CIED recipients, median 5-year follow-up, all-cause mortality 21%. Quote: "Mortality was predominantly non-arrhythmic." Abstract read. Supports that, once paced, competing respiratory deaths dominate (consistent with modest life-years per averted sudden death).

## DM2 (CNBP CCTG expansion)
- HRS draft (as Input 1): "The proposed arrhythmia management of DM1 is hereby extrapolated to those with DM2". Events "appear to occur less frequently than in DM1". So DM2 has a comparable recommendation by extrapolation, not by DM2-specific evidence. Confidence medium.
- Damen MJ et al. Life expectancy and causes of death in patients with Myotonic Dystrophy Type 2. J Neuromuscul Dis 2024;11(6):1221-1228. PMID 39240646. DOI 10.3233/JND-240089. Netherlands, 26 deaths in 125 patients. Quote: "Median age of death in DM2 (70.9 years) was significantly lower" (vs 78.1 matched cohort life expectancy). Cardiac disease caused 31% of deaths. Abstract read.
- Engine note: no DM2 sudden-death rate or intervention effect was found; any DM2 value would be an extrapolation from DM1 and should be labeled so.

## Caveats (apply to the whole unit)
1. Applicability gap: every cohort is clinically diagnosed adults at referral centers. A person found by WGS may be presymptomatic or mildly affected (smaller expansions). I found no source for the fraction of WGS-detected carriers who are already diagnosed or who have conduction delay; do not estimate it. The HRS draft notes life-threatening events "can also occur in patients with the smallest expansions".
2. Wahbi 2012 is observational (propensity-adjusted), single center.
3. Event cost of a sudden death is set to about zero by assumption (stated, not sourced).
4. ECG and ambulatory ECG unit costs were NOT sourced (gap). The Philips 2026 eTables likely contain them.

Searched:
- PubMed citation lookup: Groh 2008 NEJM; Wahbi 2012 JAMA; Ashizawa 2018 Neurol Clin Pract
- PubMed: "myotonic dystrophy type 1 sudden death incidence predictors 1388 patients"
- PubMed: "HRS expert consensus statement arrhythmic risk neuromuscular disorders 2022"
- WebSearch: "2022 HRS expert consensus neuromuscular myotonic dystrophy type 1 recommendation permanent pacing PR 240 QRS 120 ..." (led to UCL Discovery author draft PDF, text extracted locally with pypdf)
- PubMed: "Larkindale cost of illness neuromuscular diseases United States Muscle Nerve"
- PubMed: "Mathieu anesthesia surgical complications myotonic dystrophy 219 cases"
- PubMed: "myotonic dystrophy type 1 EQ-5D health utility"; "\"myotonic dystrophy\" AND (\"EQ-5D\" OR \"health utility\" OR \"utility values\")"
- PubMed: "Landfeldt myotonic dystrophy type 1 burden of illness costs quality of life"; DOI 10.1007/s40271-019-00357-y
- WebSearch: "myotonic dystrophy type 1 EQ-5D index mean utility patients study"
- PubMed: "myotonic dystrophy mortality age at death causes of death cohort survival"
- PubMed: "cost of pacemaker implantation United States Medicare hospital cost dual-chamber"
- PubMed: "implantable cardioverter-defibrillator cost-effectiveness United States" (2018+); "defibrillator implantation Medicare payment costs"
- PubMed: "ambulatory ECG monitoring Holter cost Medicare reimbursement United States" (no hits)
- WebSearch: "2025 Medicare physician fee schedule national payment amount CPT 93000 ... 93224" (no figures)
- PubMed: "myotonic dystrophy cost-effectiveness" (one 1997 hit, not relevant)
- WebFetch NEJM (403), Wiley Muscle Nerve (403), APHA abstract (403), Medicare procedure price lookup (JavaScript, no data)
