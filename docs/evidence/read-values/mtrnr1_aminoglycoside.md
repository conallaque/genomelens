# MT-RNR1 carrier avoids aminoglycosides: model inputs

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Decision: an MT-RNR1 carrier (m.1555A>G, m.1494C>T, m.1095T>C) avoids systemic aminoglycosides.

Guideline anchor: CPIC 2022, PMID 34032273 (McDermott et al., Clin Pharmacol Ther; full text read via PMC8613315). The recommendation is strong. Quote: "aminoglycosides should be avoided unless the increased risk of hearing loss is outweighed" (abstract/recommendation text). CPIC gives no penetrance number and no cost-effectiveness analysis; it says cost analyses "are beyond the scope of this document".

Engine slots this file fills: p_event = (a) x (b). QALYs lost per event comes from (c), cost of the event from (d), and cost of acting from (e). rrr is not researched here; see the caveat at the end.

Quote provenance. "Connector" means the text came verbatim from the PubMed connector, as an abstract or PMC full text. "WebFetch" means a summarizer model extracted the number from the PMC web page. Those cells are **not verified verbatim**, so their confidence is lowered one step.

---

## (a) 10-year probability that a US adult receives at least one systemic aminoglycoside course

No source reports this directly. It is derived from three components. The result is per person, by age band.

### a1. Hospital stays per person-year, US adults (component)
- **Values**, NHIS 2018 Summary Health Statistics, Table P-10a ("percent distribution of number of overnight hospital stays during the past 12 months"):

| Age | None | One | Two | Three or more |
|---|---|---|---|---|
| 18-44 | 94.2 | 4.6 | 0.6 | 0.6 |
| 45-64 | 92.3 | 5.0 | 1.6 | 1.1 |
| 65+ | 83.3 | 11.3 | 3.0 | 2.5 |

- **Derived.** P(at least 1 stay per year): 18-44 = 5.8%, 45-64 = 7.7%, 65+ = 16.7%. Stays per person-year, counting "3 or more" as 3 (conservative): 18-44 = 0.076, 45-64 = 0.115, 65+ = 0.248.
- **Source**: NCHS, National Health Interview Survey 2018, Summary Health Statistics Table P-10a (ftp.cdc.gov/pub/HEALTH_STATISTICS/NCHS/NHIS/SHS/2018_SHS_Table_P-10.pdf). Government table, no PMID.
- **Read**: the full table, extracted verbatim from the PDF with PyMuPDF.
- **Confidence**: high for the stay counts. 2018 is pre-COVID, and later years were not checked.
- **Caveat**: overnight stays exclude ED-only visits. The 18-44 band includes childbirth stays.

### a2. Share of US hospital discharges with at least 1 aminoglycoside dose (component)
- **Value**: 3.9% of discharges in 2012, down from 5.7% in 2006; 4.8% across all years 2006-2012. All ages.
- **Source**: PMID 27653796, Baggs J et al., 2016, JAMA Intern Med (Truven MarketScan Hospital Drug Database, weighted to national).
- **Quote** (connector abstract): the measure is the "proportion of hospital discharges in which a patient received at least 1 dose". Table 3, "Proportion of discharges by antibiotic class, %", aminoglycosides row: 2006 "5.7" ... 2012 "3.9", all years "4.8" (WebFetch).
- **Read**: the abstract (connector) and Table 3 (WebFetch).
- **Confidence**: moderate. It is a US national estimate, but the data are old, cover all ages (the text says aminoglycosides were among the most-used classes in the youngest age group, which includes NICU gentamicin), and the trend is falling.

### a3. Trend adjustment, 2015 to 2023 (component)
- **Value**: inpatients on an aminoglycoside on the survey day or the day before were 1.5% in 2015 and 0.9% in 2023, among the 151 hospitals in both surveys. The decline was significant, P < .001.
- **Source**: PMID 42553767, Keino BC, ..., Magill SS et al., 2026, Open Forum Infect Dis (CDC Emerging Infections Program point-prevalence surveys).
- **Quote**: Table 2, "Other aminoglycosides" class row: 2015 "149 (1.5)", 2023 "87 (0.9)" (WebFetch). Abstract context (connector): "Of 13 653 patients in 2023, 6785 (49.7%) received ≥1 antimicrobial".
- **Read**: the abstract (connector) and Table 2 (WebFetch). Only the class-level percentages are reported in the paper. Per-drug percentages, such as gentamicin at about 0.6%, were computed by the summarizer and are not used here.
- **Confidence**: moderate.
- **Caveat**: these are point prevalences, not per-admission probabilities. They are used only as a ratio (0.9/1.5 = 0.60) to carry the 2012 per-discharge rate forward.

### a4. DERIVED: annual and 10-year probability of at least 1 aminoglycoside course, US adult
- **Arithmetic**:
  - Per-discharge probability now: q = 3.9% x (0.9/1.5) = **2.34%** (derived).
  - Annual probability, upper: stays per year x q. Annual probability, lower: P(any stay) x q.
  - 10-year probability = 1 - (1 - annual)^10.

| Age band | Annual (lower to upper) | **10-year, base (q = 2.34%)** | 10-year, sensitivity (q = 3.9%, 2012 rate) |
|---|---|---|---|
| 18-44 | 0.14% to 0.18% | **1.4% to 1.8%** | 2.2% to 2.9% |
| 45-64 | 0.18% to 0.27% | **1.8% to 2.7%** | 3.0% to 4.4% |
| 65+ | 0.39% to 0.58% | **3.8% to 5.7%** | 6.3% to 9.3% |

- **Recommended base for a middle-aged adult (45-64)**: **2.7%** over 10 years. Range 1.8% to 4.4%.
- **Confidence**: low to moderate (a derivation from three sources).
- **Caveats**:
  1. Baggs's 3.9% covers all ages, including NICU gentamicin, which is heavy, so the adult per-discharge rate is probably lower.
  2. Carrying 2012 forward by the 2015-to-2023 ratio ignores any decline between 2012 and 2015, so q is probably overestimated.
  3. Treating years as independent overstates the 10-year person-level probability, because hospitalizations cluster in the same people.
  4. Counting "3 or more stays" as 3 understates.
  5. Not captured: ED single-dose gentamicin, IM gentamicin (an alternative gonorrhea regimen), outpatient parenteral therapy, inhaled tobramycin, and aminoglycoside-loaded bone cement. CPIC says avoidance of the cement "may be considered". These are unquantified; no NHAMCS search was run.
  6. Neonatal context only, not to be used for adults: Göpel 2014 shows that most very-low-birth-weight preterm infants are exposed (10 of the 12 carriers in that cohort). A Mayo perinatal biobank found exposure in "15.9 and 13.9%" of mothers and neonates respectively (PMID 39008985, Thompson WS 2024, Am J Perinatol, abstract).

---

## (b) Probability that an exposed carrier develops permanent hearing loss

**There are no unbiased data on exposed adult carriers.** Every estimate below is either from neonates or from families that were ascertained through a deaf member.

### b1. The only unbiased exposed cohort (preterm neonates, Germany)
- **Value**: 3 of 10 exposed carriers failed hearing screening (**0.30**). Both unexposed carriers passed. Among exposed non-carriers, 12.7% failed (561/4,408).
- **Source**: PMID 25155176, Göpel W et al., 2014, BMC Pediatr. The cohort is 7,056 very-low-birth-weight infants, 12 of them carriers.
- **Quote** (connector abstract): "3 out of 10 preterm m.1555A>G-carriers who were exposed to aminoglycosides failed". The 0/2 unexposed carriers and the 12.7% non-carrier rate come from the full text (WebFetch).
- **Read**: the abstract (connector) and the full text (WebFetch).
- **Confidence**: low. n = 10. The outcome is a failed screen at discharge, not confirmed permanent loss, and severity was not graded. The population is preterm.
- **Derived excess over non-carriers**: 0.30 - 0.127 = **0.17**. This is the variant-attributable part. Avoiding aminoglycosides also removes the background ototoxicity that non-carriers carry.
- **Corroboration**: the 2024 systematic review states that "30% of those with the m.1555A > G variant failed hearing screening". That is the same study, graded level 2. PMID 38629462, Gaafar D et al., 2024, J Antimicrob Chemother; abstract only.

### b2. Family series (ascertainment-biased, upper bound)
- **Value**: about **1.0** (100%).
- **Source 1**: PMID 9490575, Estivill X et al., 1998, Am J Hum Genet. 19 Spanish families. Quote (connector abstract): "all the patients with the A1555G mutation who received aminoglycosides became deaf". The full text was not extractable (scanned PMC1376822), so the counts are unknown.
- **Source 2**: PMID 18820594, Wang X et al., 2008, Pharmacogenet Genomics. 4 Chinese pedigrees. All 9 exposed matrilineal relatives developed loss: 7 profound and 2 severe (counts from the Results text, WebFetch). The paper's Discussion says "Eight", so it is internally inconsistent. Exposed relatives who were unaffected may not have been recorded.
- **Source 3**: PMID 38629462, Gaafar 2024 systematic review (abstract, connector). Quote: "high penetrance (up to 100%) of SNHL after AG exposure", graded level 3-4 evidence.
- **Counter-example**: PMID 24703164, Al-Malky G et al., 2014, Int J Pediatr Otorhinolaryngol. Children with cystic fibrosis on repeated aminoglycosides: "Of the two m.1555G patients identified one had severe-profound deafness". The authors suggest penetrance "may have been previously overestimated due to recruitment bias".
- **Confidence**: low. "Up to 100%" is a maximum from biased series, not a point estimate.

### b3. m.1494C>T
- **Value**: "up to 40%" penetrance of aminoglycoside-related loss, with the same bias. In 3 Chinese pedigrees, all 6 exposed relatives who were recorded had loss, 5 profound and 1 severe. Exposed relatives without loss were not reported (WebFetch).
- **Sources**:
  - Gaafar 2024, PMID 38629462. Quote (connector abstract): "penetrance of AG-related SNHL to be up to 40%".
  - Chen J et al., 2007, Gene, PMID 17698299: abstract via connector, pedigree text via WebFetch.
- **Confidence**: low.
- **m.1095T>C**: CPIC rates the evidence moderate. No penetrance figure was found.

### b4. Background risk in unexposed adult carriers (context)
- **Value**: no measurable excess hearing loss at age 44-45. Carrier prevalence 0.26% (1 in 385) in the British 1958 birth cohort.
- **Source**: PMID 22223843, Rahman S et al., 2012, BMJ Open. Quote (connector abstract): "hearing in those with m.1555A>G is not significantly different from the general population". Limitation stated: "No data were collected on aminoglycoside exposure".
- **Confidence**: moderate.

### b5. Recommended input
- **Base: 0.30.** This is the only unbiased exposed cohort.
- **Range: 0.17 to 1.0.** The low end is the excess over exposed non-carriers; the high end is the family series.
- **Confidence**: low.
- **Caveats**:
  1. **Severity mismatch.** Göpel counts any failed screen, while (c) and (d) assume bilateral severe-to-profound loss. In the family series, aminoglycoside-induced loss was mostly profound: 7/9 in Wang 2008 and 5/6 in Chen 2007.
  2. The Chinese "penetrance including vs excluding aminoglycoside cases" figures cover whole pedigrees. They are not P(loss | exposed) and must not be used as such. Examples: Tang 2007 (PMID 17341440), average 13.6% vs 5.3%; Peng 2013 (PMID 23357266), 28.1% vs 21.5%.
  3. The NIHR 2024 early value assessment (PMID 39487741, Shabaninejad H et al., Health Technol Assess; abstract only) lists "the magnitude of risk for aminoglycoside-induced hearing loss in neonates with m.1555A>G" as a key evidence gap. Its full report, with model inputs, sits on NCBI Bookshelf NBK608714 and journalslibrary.nihr.ac.uk. Both returned a bot check or a 403, and neither was bypassed. NICE HTG665 also returned 403.

---

## (c) QALY decrement from acquired bilateral severe-to-profound hearing loss in an adult

Instrument note: use HUI3, which has a hearing attribute. EQ-5D has no hearing dimension. In the Ontario HTA, EQ-5D in implant users was about 1.0 versus HUI3 of about 0.7-0.8 (PMID 30443278, Table 8, WebFetch).

### c1. US population norm, HUI3 (component)
- **Value**, mean HUI3 by age: 35-44 = 0.83, 45-54 = 0.83, 55-64 = 0.77, 65-74 = 0.80, 75-89 = 0.75.
- **Source**: PMID 18007166, Fryback DG et al., 2007, Med Care (National Health Measurement Study; US, n = 3,844).
- **Quote**: Table 3 "Mean HRQoL Index Scores of U.S. Adults Ages 35-89 by Gender and Age", HUI3 total row (WebFetch).
- **Confidence**: moderate.

### c2. Adult cochlear implant candidates before and after implantation, HUI3 (component)
- **Value**: 0.464 before implantation and 0.611 after; gain 0.146 (n = 81 postlingually deaf adults).
- **Source**: PMID 24536018, Arnoldner C et al., 2014, Laryngoscope (Toronto, **Canada**).
- **Quote** (connector abstract): "HUI-3 score increased from 0.464 ± 0.207 preoperatively to 0.611 ± 0.190 postoperatively".
- **Confidence**: moderate.

### c3. US cochlear implant utility gain (cross-check)
- **Values**: +0.204 (Wyatt 1996) and +0.20 (Palmer 1999), both HUI, US.
- **Sources** (both abstracts via connector):
  - Wyatt JR et al., 1996, Laryngoscope, PMID 8667975. Quote: "implanted group was greater than that of the candidate group by 0.204".
  - Palmer CS et al., 1999, Arch Otolaryngol Head Neck Surg, PMID 10555693. Quote: "The marginal 12-month health-utility gain for implant recipients was 0.20".
- Second-hand values: HUI3 "No intervention 0.62" and "Unilateral CI 0.74" (Dreyfuss 2021, Switzerland). These were read only as cited in Gatto 2024 (PMC11393020, WebFetch), not in the primary paper.

### c4. GBD disability weight (cross-check only; this is not a utility)
- **Value**: complete hearing loss 0.215. Weights for the severe and profound states were not read because the table was blocked (403).
- **Source**: PMID 26475018, Salomon JA et al., 2015, Lancet Glob Health. Quote (connector abstract): "complete hearing loss: GBD 2010 0·033 [0·020-0·052]; GBD 2013 0·215".

### c5. DERIVED decrement per year, to match the pathway in (d)
These are cross-study derivations: Canadian implant cohort minus US norms.
- **With cochlear implant (residual), recommended base**: 0.83 - 0.611 = **0.22 per year**.
- **Untreated, or while awaiting an implant**: 0.83 - 0.464 = **0.37 per year**.
- Range: 0.15 to 0.37. The lower end allows for the older age of implant candidates, whose norm is 0.77-0.80.
- **Duration**: lifelong. Aminoglycoside loss in m.1555A>G carriers is described as permanent (CPIC: "permanent hearing loss").
- **Discounted QALYs lost per event** (arithmetic only; the engine's own life table should supply the years), 3% annuity factor x decrement:

| Years remaining | 0.22 (with implant) | 0.37 (untreated) |
|---|---|---|
| 20 | 3.27 | 5.50 |
| 25 | 3.83 | 6.44 |
| 30 | 4.31 | 7.25 |

- **Confidence**: low to moderate.
- **Caveats**:
  1. HUI3 in implant candidates also reflects comorbidity.
  2. The delay between onset and implantation was not sourced; time spent untreated raises the loss.
  3. Vestibular toxicity (imbalance) is not included.

---

## (d) US cost of acquired severe-to-profound hearing loss in an adult

**Health-care cost** belongs in the engine's cost slot, which is multiplied by the 0.60 marginal share. **Productivity** is reported separately and should not go in that slot.

### d1. Health care, cochlear implant pathway (US, 2011 USD), recommended for the cost slot
- **Source**: PMID 23558665, Semenov YR et al., 2013, Ear Hear (Johns Hopkins; 6 US centers). The cohort is pediatric, but the device and surgery costs are not age-specific.
- **Quote** (WebFetch): "All costs were reported in 2011 US dollars."
- **Read**: the abstract (connector) and Table 3 (WebFetch, unilateral CI).
- **Table 3 components (2011 USD)**:
  - Preoperative: audiology $1,284, physician $100, other $287.
  - Implant device: $34,440.
  - Hospital and surgery: $5,724.
  - Complications: minor $459, revision $5,534, re-implantation $9,370, with probabilities 4.76%, 3.03% and 7.79%. These cells are **already probability-weighted expected costs**. Check: all 13 Table 3 cells sum to exactly $126,523, the table's "Total Direct Costs".
  - Processor upgrade: $11,743 lifetime, built from 7 upgrades at $2,834 each.
  - Annual: battery $50, extended warranty $400, device insurance $289.
  - Physician: $125, entered once in the table, not per year.
  - Lifetime audiology: $23,291 over 75.2 years at 3%.
- **DERIVED, adult horizon**:
  - One-time cost: 1,671 + 34,440 + 5,724 + 459 + 5,534 + 9,370 = **$57,198 (2011 USD)**.
  - Annual cost: 50 + 400 + 289 + audiology (23,291 / 29.72, the annuity factor for 75.2 years at 3%, = 784) = **$1,523 per year (2011 USD)**.
  - Processor upgrades: $2,834 about every 10.7 years.
  - Present value at onset, 3%: **$81,922 over 20 years, $87,289 over 25 years, $90,621 over 30 years (2011 USD)**.
- **Excluded**: pediatric rehabilitation ($12,151 lifetime), the $125 physician line, lost wages, and transportation.
- **Confidence**: moderate for the components (US, itemized) and low for the adult rescaling.
- **Caveats**:
  1. These are reimbursement and charge mixes from 2002-2011.
  2. Table 3 reconciles exactly to $126,523, the pediatric 75-year direct total. The Table 5 total ($111,968) and the figures in the text ($112,000; $160,453 for the youngest group) differ from it and were not used.
  3. The complication cells are the paper's pediatric lifetime expected values, used unchanged for adults.
  4. The current Medicare OPPS payment for CPT 69930 (APC 5166) was **not found**. CMS Addendum B was not opened, and searches returned no rate.
  5. Hearing aids for severe (non-profound) cases were not priced.
  6. Bilateral implantation would roughly double the device cost.

### d2. Societal lifetime cost (productivity-dominated); do not put in the cost slot
- **Mohr 2000**: **$297,000 lifetime**, of which 67% is productivity and 21% special education (children). The price year is not stated in what was read. "Persons who acquired their impairment in 1998" suggests **1998 USD (inferred)**. It is an average over all ages of onset, including prelingual cases above $1M.
  - Source: PMID 11155832, Mohr PE et al., 2000, Int J Technol Assess Health Care. Quotes (connector abstract): "Severe to profound hearing loss is expected to cost society $297,000 over the lifetime"; "Most of these losses (67%) are due to reduced work productivity".
  - Derived: the medical and other share is at most 100% - 67% - 21% = 12%, about $36,000. That residual also contains non-medical items.
- **Cejas 2024**: onset at 60 gives a **lifetime cost of $154,536** (95% interval 7,093-302,936). The abstract does not state the price year (likely early 2020s USD; **unknown**). "The primary driver being lost productivity".
  - Source: PMID 38742597, Cejas I et al., 2024, Laryngoscope (US; NHIS, NHANES, Medicare rates). Quote (connector abstract): "later onset of hearing loss (60 years old) lifetime costs were $154,536".
- **Confidence**: moderate for the published totals and low for any medical split.

---

## (e) Incremental cost of a non-aminoglycoside alternative

- **Value**: **no published estimate found.** Treat it as about $0, labeled "unpriced, no source" rather than as a sourced zero.
- **Supporting text**: CPIC scenario 1, PMID 34032273 (connector full text). Where an equally effective agent exists, "an aminoglycoside is typically being chosen for reasons of cost, antimicrobial stewardship, or personal/institutional preference". This implies the alternative's drug-cost difference is small but not necessarily zero.
- **Avoidance is not 100%.** CPIC scenario 3 covers XDR tuberculosis, pan-resistant Gram-negatives and resistant organisms, where aminoglycosides may still be used. The NIHR assessment (PMID 39487741, abstract) reports that "all those with a m.1555A>G genotype avoided aminoglycosides", but that was only 3 neonates.
- Possible offset, not quantified: an alternative also avoids aminoglycoside nephrotoxicity and the drug-level monitoring cost.
- **Confidence**: low.

---

## Caveats for the engine
- **rrr was not researched.** If avoidance removes exposure, the avoidable risk is P(loss | exposed carrier) minus the risk under the alternative, which is near 0 for the variant-specific part. Use b1's excess of 0.17 if the engine credits only the variant-attributable part.
- p_event = (a) x (b). Base: 0.027 x 0.30 = **0.0081 over 10 years** for age 45-64 (arithmetic only).
- All non-US figures are flagged: Arnoldner (Canada), Göpel (Germany), Rahman (UK), Estivill (Spain), Wang and Chen (China).

Searched:
- PMC8613315 full text (CPIC 2022), connector
- PMID 39487741 metadata; PMC11590116 full text (empty); WebFetch of PMC11590116 (references only); NCBI Bookshelf NBK608714 (bot check, stopped); journalslibrary.nihr.ac.uk/hta/TGAC4201 (403); NICE HTG665 html-content and PDF (403); Europe PMC REST PMC11590116 (500)
- WebSearch: "Genedrive MT-RNR1 early value assessment NICE DG51 m.1555A>G probability hearing loss after aminoglycoside model input"
- PubMed: "Estivill familial progressive sensorineural deafness A1555G aminoglycosides"; "m.1555A>G penetrance aminoglycoside exposure hearing loss carriers cohort" (0 hits); "1555 mutation aminoglycoside penetrance hearing loss"; "(m.1555A>G OR A1555G) AND aminoglycoside AND (risk OR penetrance) AND hearing" (66 hits, top 40 screened); "UK Biobank MT-RNR1 m.1555A>G hearing aminoglycoside" (0); "Bitner-Glindzicz prevalence mitochondrial 1555A>G mutation European children"; "Rahman hearing 44-45 year olds m.1555A>G population based cohort"; "12S rRNA 1642 Han Chinese pediatric aminoglycoside-induced nonsyndromic hearing loss penetrance" (0); "Guan MX Chinese pedigrees A1555G penetrance ..."; "C1494T 12S rRNA aminoglycoside-induced deafness Chinese family penetrance"
- WebFetch: PMC1376822 (Estivill; abstract only); PMC4236616 (Göpel); PMC2905378 (Wang 2008); PMC2014725 (Chen 2007)
- PubMed: "Magill prevalence of antimicrobial use US acute care hospitals point prevalence survey"; "aminoglycoside use trends United States hospitals inpatients percentage"; "Baggs estimating national trends inpatient antibiotic use US hospitals 2006 2012"; "aminoglycoside exposure hospitalized adults proportion admissions Premier database gentamicin" (0)
- Connector full text: PMC10847977 (Magill 2014; no aminoglycoside class prevalence in the main text); PMC13435615 (empty); WebFetch of PMC13435615 (Keino Table 2) and PMC10863902 (Baggs Table 3)
- WebSearch: "NHIS percentage of adults with an overnight hospital stay in the past 12 months 2022"; NHIS 2018 SHS Table P-10 PDF read
- PubMed: "Wyatt Niparko cost utility multichannel cochlear implants 258 profoundly deaf"; "Palmer prospective study cost-utility multichannel cochlear implant Health Utilities Index adults"; "Mohr societal costs of severe to profound hearing loss in the United States"; "health state utility values hearing loss systematic review severity HUI3 EQ-5D" (0); "Salomon disability weights Global Burden of Disease 2013 study"; "utility hearing loss severity cost-utility adults hearing aid cochlear implant utility values" (2015+); "cochlear implant adults Health Utilities Index Mark 3 preoperative postoperative mean utility"; "Fryback US norms six generic ..."; "cost-effectiveness cochlear implantation adults United States Medicare lifetime cost QALY" (0); "cochlear implant cost utility older adults United States"; "cochlear implantation reimbursement Medicare payment device cost hospital outpatient financial analysis" (0); "Semenov age-dependent cost-utility pediatric cochlear implantation"; "MT-RNR1 genotyping cost-effectiveness aminoglycoside hearing loss economic evaluation" (only the NIHR assessment)
- WebSearch: Mohr lifetime cost by age of onset; CPT 69930 / APC 5166 payment rate (2 queries, not found); US adult cochlear implant cost-utility with Medicare inputs
- WebFetch: Lancet Glob Health Salomon (403); Ontario HTA PMC6235073 (economic section not reached); Theriou 2019 Nottingham repository (403); globalrph Cejas summary (403); PMC11393020 (Gatto 2024); PMC3744006 (Semenov 2013 Table 3); AAA 2025 OPPS PDF (no 69930 row)
