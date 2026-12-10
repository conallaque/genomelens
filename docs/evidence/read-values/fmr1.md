# Unit 3: FMR1 (CGG repeat): premutation reproductive risk, FXS cost/QALY, FXPOI, FXTAS

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Engine form: NMB = p_event x rrr x (QALYs lost x $118,891.36 + cost x 0.60) x discount - cost of acting.

## (a) Risk of a full-mutation child by maternal premutation size and AGG status

### Input A1. Model-based risk table (total CGG length x AGG count x maternal age) -- PREFERRED
- Value: probability that a transmitted maternal premutation allele expands to a full mutation (> 200 CGG). Selected cells from Table 1 (point estimate, 95% CI in source):

| Total CGG | Maternal age | 0 AGG | 1 AGG | 2 or 3 AGG |
|---|---|---|---|---|
| 55 | 30 | 1.6% | 0.5% | 0% |
| 60 | 30 | 6.4% | 2.2% | 0.1% |
| 65 | 30 | 22.9% | 9.0% | 0.5% |
| 70 | 30 | 56.3% | 30.0% | 2.1% |
| 75 | 30 | 84.8% | 65.0% | 8.5% |
| 80 | 30 | 96.0% | 89.0% | 28.7% |
| 85 | 30 | 99.1% | 97.2% | 63.6% |
| 90 | 30 | 99.8% | 99.3% | 88.3% |
| 95 | 30 | 99.9% | 99.8% | 97.0% |
| 100+ | 30 | 100% | 100% | 99.3% or higher |
| 70 | 20 | 22.7% | 8.9% | 0.5% |
| 70 | 40 | 85.0% | 65.3% | 8.6% |

- Population: 525 premutation mothers (710 premutation and 108 intermediate transmissions), four international clinical sites (US, Spain, Italy)
- Source: Yrigollen CM et al. AGG interruptions and maternal age affect FMR1 CGG repeat allele stability during transmission. J Neurodev Disord 2014;6(1):24. PMID 25110527. PMC4126815. DOI 10.1186/1866-1955-6-24
- Quotes: "83% (CI: 72.0%, 89.7%) of alleles with 75 total CGG repeats would expand" (no AGG); "only 17% (CI: 8.2%, 31.7%) would expand to a full mutation" (2 or 3 AGG); "a 16% increase in odds of expansion to a full mutation" per year of maternal age
- Definition (from the source): odds are "the probability of a full mutation child divided by the probability of a premutation child", i.e., CONDITIONAL on the child inheriting the expanded maternal allele.
- What I read: full text (PMC XML via NCBI E-utilities), Table 1 in full.
- Confidence: high (largest AGG-stratified model with CIs); note the text's 17% (75 repeats, 2-3 AGG) is a model value not shown at age 30 in Table 1 (table shows 8.5% at age 30, 28.9% at 40); use the table for age-specific values.

DERIVATION, per-pregnancy risk of an affected (FXS) child for a premutation mother:
- P(child inherits expanded allele) = 0.5 (X-linked; GeneReviews and EMQN).
- P(full mutation | inherits) = Table A1 cell.
- P(affected | full mutation) = 1.0 for males; about 0.5 for females (EMQN 2015, Table 1: "∼50% of females are affected with FXS"; EMQN best practice guidelines for fragile X testing, Eur J Hum Genet 2015, PMID 25227148, PMC4666582, full text read).
- With a 50/50 sex ratio: P(affected child per pregnancy) = 0.5 x P(FM | inherits) x (0.5 x 1 + 0.5 x 0.5) = 0.375 x P(FM | inherits).
- Example (age 30, 70 CGG): 0 AGG: 0.375 x 0.563 = 21.1%; 2 or 3 AGG: 0.375 x 0.021 = 0.79%.

### Input A2. Empirical counts for 45 to 69 repeats (corroboration)
- Value: full-mutation expansions per maternal transmission, 0-AGG alleles only: 55-59 repeats 1/23 (4%); 60-64: 2/35 (6%); 65-69: 6/33 (18%). No full-mutation expansion from any allele with 1 or more AGGs in this range (0/354 maternal transmissions with 1 to 4 AGGs: 180 + 159 + 13 + 2, matching Table I).
- Population: 457 maternal transmissions, US-led multicenter
- Source: Nolin SL et al. Fragile X AGG analysis provides new risk predictions for 45-69 repeat alleles. Am J Med Genet A 2013;161A(4):771-8. PMID 23444167. PMC4396070. DOI 10.1002/ajmg.a.35833
- Quote: "All nine full mutation expansions were inherited from maternal alleles with no AGGs."
- What I read: full text tables (Table II).
- Confidence: high for counts; small denominators.

### Input A3. Nolin 2015 and 2003 (abstract-level only)
- Nolin SL et al. Fragile X full mutation expansions are inhibited by one or more AGG interruptions in premutation carriers. Genet Med 2015;17(5):358-64. PMID 25210937. DOI 10.1038/gim.2014.106. 1,040 alleles, 705 families, 45-90 repeats. Quote (maternal alleles < 75 repeats): "89% (24/27) that expanded to a full mutation had no AGGs" The 5-repeat risk tables are in the paywalled full text, which I could NOT read.
- Nolin SL et al. Expansion of the fragile X CGG repeat in females with premutation or intermediate alleles. Am J Hum Genet 2003;72(2):454-64. PMID 12529854. PMC379237 (full text not available to the API or connector). Quote: "The smallest premutation alleles that expanded to a full mutation ... contained 59 repeats" and ascertainment-corrected risks for < 100 repeats "were lower than those previously published." The size-only risk table was NOT read.
- Confidence: medium (abstracts only).

### Input A4. Transmission rules
- Mother premutation: 50% transmission per child, size-dependent expansion (above). Father premutation: transmits a premutation to all daughters, none to sons; no full-mutation risk to children. Source: GeneReviews FMR1 Disorders, Hunter JE et al., rev. 2024-05-16, PMID 20301558 (summary read via Europe PMC): males with FXTAS "will transmit their FMR1 premutation expansion to all of their daughters". EMQN: daughters have a "> 99% risk to inherit the premutation".
- Premutation prevalence: "1 per 259 females and 1 per 813 males" (Jacquemont 2004, PMID 14747503, abstract).

## (b) Fragile X syndrome: US cost and QALY loss

### Input B1. Annual direct medical cost of FXS (US claims)
- Value: median annual all-cause health care cost per patient $2,222 to $2,955 (commercial/Medicare) and $4,548 to $9,702 (Medicaid), by age group
- Price year: NOT stated in the abstract (claims analysis published 2013)
- Source: Sacco P et al. The economic burden of fragile X syndrome: healthcare resource utilization in the United States. Am Health Drug Benefits 2013. PMID 24991348. PMC4031705
- Quote: "lower in the commercial/Medicare cohort (range, $2222-$2955)"
- What I read: abstract (full text was not retrievable through the API)
- Confidence: medium; MEDIANS (means would be higher); medical only; industry-sponsored (Novartis authors).

### Input B2. Lifetime cost per person with intellectual disability (US proxy for FXS)
- Value: $1,014,000 per person, lifetime, discounted 3%
- Price year: 2003
- Population: US persons with intellectual disability (then termed "mental retardation"); NOT FXS-specific
- Source: Centers for Disease Control and Prevention. Economic costs associated with mental retardation, cerebral palsy, hearing loss, and vision impairment--United States, 2003. MMWR 2004 (report mm5303a4). PMID 14749614. https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5303a4.htm
- Quote: "Average lifetime costs per person were estimated at $1,014,000 for persons with mental retardation."
- Note: indirect (productivity) costs were 63% to 81% of total costs across the four conditions; the medical-only share for intellectual disability is not given per person.
- What I read: the MMWR web page (via fetch summary).
- Confidence: medium as a proxy; low as an FXS-specific value. Female full-mutation carriers are milder on average, so apply mainly to affected males.

### Input B3. Utility in FXS (non-US)
- Values: mean EQ-5D 0.49 (France, n = 145 patients); adult patients 0.52 (France, n = 42) to 0.73 (Hungary, n = 2) across five European countries
- Sources: Chevreul K et al. Fragile X syndrome: economic burden and health-related quality of life of patients and caregivers in France. J Intellect Disabil Res 2015;59(12):1108-20. PMID 26369667. Quote: "Mean EQ-5D utility scores were 0.49 for patients and 0.75 for caregivers." Chevreul K et al. Eur J Health Econ 2016;17 Suppl 1:43-52. PMID 27072054. Quote: "varied from 0.52 in France (n = 42) to 0.73 in Hungary (n = 2)".
- Also from these: annual total direct cost in France EUR 25,800 per patient (healthcare only EUR 2,700); price year not stated in abstract. Europe: EUR 4,951 (Hungary) to EUR 58,862 (Sweden) per patient-year.
- What I read: abstracts
- Confidence: medium; France/Europe (EUR), proxy-reported, patient-association samples. Caregiver utility (0.75) suggests a spillover QALY loss that the engine may or may not count.
- QALY loss: no published lifetime QALY loss for FXS was found. Derivation the engine can apply: annual loss = (age-matched population utility, from the engine's existing norm source) - 0.49, accrued over the FXS life span (no FXS life-expectancy source read in this pass; gap).

### Input B4. Published US CEA of FMR1 carrier screening (context only)
- Musci TJ, Caughey AB. Cost-effectiveness analysis of prenatal population-based fragile X carrier screening. Am J Obstet Gynecol 2005;192(6):1905-12. PMID 15970847. Inputs in abstract: premutation prevalence 3.3 per 1,000 and expansion rate 11.3%. Result: "cost effective at 14,858 US dollars per quality-adjusted life-year" at $95 per test. The FXS lifetime cost and utility it used are in the paywalled full text (not read). Abstract read.

## (c) FXPOI in female premutation carriers

### Input C1. FXPOI risk
- Value: 20% of female premutation carriers (vs 1% general population); POI defined as hypergonadotropic hypogonadism before age 40
- Source: GeneReviews FMR1 Disorders, Hunter JE et al., rev. 2024-05-16. PMID 20301558. Read: summary via Europe PMC.
- Quote: "has been observed in 20% of women who carry a premutation allele"
- Confidence: high (consensus figure). Risk is not linear in repeat size (mid-range premutations carry the highest risk per the literature; I did not read the Sullivan 2005 or Allen 2007 size-specific papers, both of which returned ambiguous citation matches).
- GeneReviews action: "FXPOI: tobacco use as this decreases ovarian reserve" (avoid); FXPOI management is gynecologic/reproductive evaluation and hormone replacement.

### Input C2. Effect of fertility preservation (oocyte cryopreservation)
- Value: NO measured effect. In a French referral cohort, 13 of 63 carriers (20.6%) cryopreserved oocytes (median 15 oocytes over a median 2 cycles at median age 29); none had been used.
- Source: Le Poulennec T et al. Ovarian reserve in patients with FMR1 gene premutation and the role of fertility preservation. Ann Endocrinol (Paris) 2024;85(4):269-275. PMID 38702011. DOI 10.1016/j.ando.2024.04.004
- Quotes: "A median 15 oocytes [10-26] were cryopreserved in a median 2 cycles [1-3]."; "no oocytes had yet been thawed for in-vitro fertilization."
- Other values from this cohort: POI in 33 of 63 (52.4%) at median age 30 (referral population, enriched); 7 affected children among 20 births before the premutation was known.
- What I read: abstract. France.
- Confidence: low for any effect estimate (none exists). The engine should NOT assign an rrr to "earlier family planning / oocyte cryopreservation" from this source; at most it supports that the action is feasible. Cryopreservation cost was not sourced.

## (d) FXTAS in male carriers over 50

### Input D1. Penetrance by age (males)
- Value: combined intention tremor and gait ataxia in 17% (50-59), 38% (60-69), 47% (70-79), 75% (80+) of male premutation carriers (lower-bound estimates)
- Population: 192 individuals from California Fragile X Association families
- Source: Jacquemont S et al. Penetrance of the fragile X-associated tremor/ataxia syndrome in a premutation carrier population. JAMA 2004;291(4):460-9. PMID 14747503. DOI 10.1001/jama.291.4.460
- Quote: "(17%, 38%, 47%, and 75% [lower-bound estimates] for participants aged 50-59, 60-69, 70-79"
- What I read: abstract
- Confidence: medium (family-ascertained, likely inflated vs population carriers; GeneReviews gives about 40% lifetime for males, 16% to 20% for females, onset typically 60 to 65).

### Input D2. Does any treatment change the course of FXTAS?
- Value: No. GeneReviews (PMID 20301558): FXTAS treatment is "symptomatic and supportive and should be tailored to the individual."
- Actionable avoidances (no effect size): antipsychotics with strong anti-dopaminergic effects and metoclopramide (parkinsonism), anticholinergics (cognition), excessive alcohol (cerebellar dysfunction).
- Engine: rrr for FXTAS course = 0; any drug-avoidance benefit would need an assumed, labeled effect.

## Searched:
- PubMed: "Nolin fragile X full mutation expansion AGG interruptions premutation maternal transmission risk"
- PubMed: "Nolin expansion of the fragile X CGG repeat in females with premutation or intermediate alleles" (noisy); citation lookup Nolin 2003 AJHG
- NCBI E-utilities efetch (PMC XML) for PMC379237 (no full text), PMC4396070 (tables read), PMC6619443, PMC4666582, PMC4126815 (tables read), PMC10453298 (no full text), PMC4031705 (no full text)
- Europe PMC: open-access papers with "full mutation" AND premutation AND AGG AND risk (2012-2026)
- PubMed: "fragile X syndrome economic burden costs United States claims"; "fragile X carrier screening cost-effectiveness"
- PubMed: "Economic costs associated with mental retardation, cerebral palsy, hearing loss, and vision impairment United States 2003"; WebFetch CDC MMWR mm5303a4
- PubMed: "fragile X syndrome (utility OR QALY OR quality-adjusted) health state" (noisy); Europe PMC FMR1 titles with EQ-5D/QALY
- Europe PMC: premutation/FXPOI with oocyte cryopreservation/fertility preservation/AMH (2010-2026)
- PubMed citation lookup: Jacquemont 2004 JAMA; Sullivan 2005 and Allen 2007 Hum Reprod (ambiguous, not resolved)
