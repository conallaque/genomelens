# Unit 2: Reproductive value of knowing you carry a dominant (or X-linked) repeat expansion

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Decision: a carrier of a dominant repeat expansion (HD, SCAs, DRPLA, C9orf72, DM1) learns this before having children and can use IVF with PGT-M or prenatal diagnosis (PND). (X-linked FMR1 is in fmr1.md.)

## Suggested engine chain (per planned pregnancy)
- p_event = transmission probability (0.5 for autosomal dominant) x penetrance of the inherited allele (condition-specific; see transmission notes)
- rrr = uptake of PGT-M or PND among informed carriers who plan children x effectiveness of the procedure at preventing an affected birth (procedure effectiveness was NOT sourced; PGT-M is not 100% accurate, so treat effectiveness as an assumption if used)
- QALYs lost per event and cost per event = affected child's lifetime values (below), discounted from the child's ONSET age (adult-onset diseases: HD about 40 to 50, C9orf72 50 to 64), which shrinks their present value heavily at 3%
- cost of acting = IVF + PGT-M cost to a live birth (below); PND costs were not sourced
- Counterfactual: as in Combs 2023, PGT-M is modeled as replacing an affected birth with an unaffected birth, not as "no child".

## A. IVF with PGT-M: US cost

### Input A1. IVF + PGT-M cost to a live birth (US)
- Value: $29,609 per live birth (up to three euploid transfers; natural conception cost set to $0)
- Price year: 2021
- Population: model of US couples at risk (sickle cell disease example); cost compiled from several US sources
- Source: Combs JC et al. Preimplantation genetic testing for sickle cell disease: a cost-effectiveness analysis. F S Rep 2023. PMID 37719105. PMC10504548
- Quotes: table cell "IVF + PGT-M cost to live birth | $29,609"; "All costs were adjusted to 2021 US dollars using the Consumer Price Index"
- Also: the text cites "a cost of $30,000 or more to have an unaffected live birth"; model result for SCD: "An incremental savings of $137,594 was demonstrated with a gain of 1.96 QALYs"
- What I read: full text (PMC XML), Table 1 and Table 2.
- Confidence: medium-high for a US per-live-birth figure; the per-cycle cost is not separated.

### Input A2. IVF cost per person and per successful outcome (US cohort, IVF without PGT-M)
- Values: median per-person IVF cost over 18 months $24,373; cost per successful outcome (delivery or ongoing pregnancy) $61,377
- Price year: NOT stated in the abstract (cohort recruited before 2011)
- Source: Katz P et al. Costs of infertility treatment: results from an 18-month prospective cohort study. Fertil Steril 2011. PMID 21130988. PMC3043157
- Quotes: "Median per-person costs ranged from $1,182 for medications only to $24,373"; "$61,377 for IVF, for example"
- What I read: abstract. Eight US infertility practices, 398 women.
- Confidence: medium; infertile population (lower success rates than fertile carriers using IVF only for PGT-M), so per-success cost likely overstates the carrier case.

### Input A3. Out-of-pocket IVF cost per couple and per additional cycle (US)
- Values: median out-of-pocket for IVF users $19,234; about $6,955 per additional IVF cycle
- Price year: NOT stated in abstract
- Source: Wu AK et al. Out-of-pocket fertility patient expense: data from a multicenter prospective infertility cohort. J Urol 2014. PMID 24018235
- Quotes: "those using in vitro fertilization had the highest at $19,234"; "Couples spent about $6,955 for each additional in vitro fertilization cycle."
- What I read: abstract. Out-of-pocket only (not total cost).
- Confidence: medium. A US per-cycle TOTAL cost for IVF + PGT-M (including the PGT-M laboratory fee) was NOT found in what I read (gap).

## B. Uptake of PGT-M or PND among informed carriers (HD)

### Input B1. Belgium, carriers who tested partly for family planning
- Value: 58% had children using PND or PGD; 35% chose no (more) children; 7% undecided/other (n = 46 carriers plus 2 equivocal)
- Source: Decruyenaere M et al. The complexity of reproductive decision-making in asymptomatic carriers of the Huntington mutation. Eur J Hum Genet 2007. PMID 17245406
- Quotes: "(58%) had chosen to have children with prenatal diagnosis or preimplantation genetic diagnosis"; "about one in three (35%) decided to have no children anymore after the test"
- What I read: abstract. Belgium, 1987 to 2004.
- Confidence: medium; selected group (family planning was a motive for testing), non-US.
- Engine note: for the engine both outcomes (PND/PGD use and choosing no children) avert an affected birth, but only PND/PGD preserves the birth; the "no children" arm changes the counterfactual and is not a health gain to an existing person.

### Input B2. Netherlands, outcomes among couples who used PND or PGD (1998 to 2008)
- Values: 132 of 162 couples (81.5%) used PND in 262 pregnancies; 54 (33.3%) started PGD; 76.5% of PND couples delivered at least one unaffected child; 44.4% of PGD couples delivered at least one PGD child (mean 2.5 cycles per couple)
- Source: van Rij MC et al. The uptake and outcome of prenatal and pre-implantation genetic diagnosis for Huntington's disease in the Netherlands (1998-2008). Clin Genet 2014. PMID 23350580
- Quotes: "44.4% of PGD couples delivered ≥1 PGD child(ren) (mean 2.5 cycles/couple)"; "76.5% of PND couples delivered ≥1 unaffected child(ren) after PND"
- What I read: abstract. Netherlands (exclusion PGD not allowed there).
- Confidence: medium. Denominator is couples who chose PND/PGD, not all carriers.

### Input B3. US attitudes (historical, not behavior)
- Value: 49% of at-risk persons said they would use a prenatal test; 43% of those would terminate an affected pregnancy
- Source: Markel DS et al. Am J Med Genet 1987. PMID 2949613. Michigan, 155 at-risk persons. Abstract read.
- Confidence: low (stated intention, 1987, before direct testing).
- Other: Sizer EB et al. 2012 (South Africa, PMID 21838519): only 3% of HD tests were prenatal. Bouchghoul H et al. 2016 (France, PMID 27302844, PMC5110058): after a favorable PND, "62% couples decided against another pregnancy".

## C. Transmission and anticipation (GeneReviews summaries via Europe PMC)
| Condition | Transmission | Anticipation / parent-of-origin note (quote) | Source |
|---|---|---|---|
| HD | 50% | "expansion occurs far more commonly in paternal transmission"; 36-39 CAG reduced penetrance; 40+ full penetrance | GeneReviews HD, PMID 20301482, rev. 2026-02-12 |
| SCA1 | 50% | "expansions are more likely to occur when the pathogenic ATXN1 allele is paternally transmitted" | PMID 20301363 |
| SCA2 | 50% | "The repeat may expand significantly, especially when transmitted by the father." | PMID 20301452 |
| SCA3 | 50% | prenatal finding "cannot be used to accurately predict onset, severity" | PMID 20301375 |
| DRPLA | 50% | repeat size depends on "the sex of the transmitting parent" | PMID 20301664 |
| C9orf72 | 50% | parent may be unaffected "due to age-dependent reduced penetrance" | PMID 25577942 |
| DM1 | 50% | "Pathogenic alleles may expand in length during gametogenesis" | PMID 20301344 |
| DM2 | 50% | "Anticipation is not confirmed in DM2." | PMID 20301639 |

## D. Lifetime cost of illness and QALY/LY loss of an affected child (source's own numbers)

### D1. Huntington disease
- Annual direct medical cost by stage, US claims 2002 to 2009 (commercial and Medicaid): commercial early to late $4,947 to $22,582; Medicaid $3,257 to $37,495 per patient-year. Price year NOT stated in abstract.
  - Source: Divino V et al. The direct medical costs of Huntington's disease by stage. J Med Econ 2013. PMID 23789925. Quote: "commercial: $4947 (SD = $6040)-$22,582 (SD = $39,028)". Abstract read. Confidence medium. Note: commercial late-stage nursing-home costs are poorly captured (abstract states this).
- Annual total cost, US Medicaid 2010 to 2014: mean $73,087 per patient-year with HD vs $26,834 matched non-HD (64% of the HD sample late stage). Price year NOT stated in abstract.
  - Source: Patel AM et al. Healthcare utilization and direct medical costs of Huntington's disease among Medicaid beneficiaries in the United States. J Med Econ 2023. PMID 37285853. Quote: "($73,087 [$75,140] vs. $26,834 [$47,659]". Abstract read. Confidence medium.
- Annual costs, Europe and USA (HDBOI, 2020 to 2021): direct medical EUR 12,663; early EUR 9,220, mid EUR 11,885, advanced EUR 18,985; indirect EUR 47,576. Currency EUR; price year not stated in abstract.
  - Source: Rodriguez-Santana I et al. Economic burden of Huntington disease in Europe and the USA. Eur J Neurol 2023. PMID 36421029. Quote: "€12,663 (n = 2094) for direct medical costs". Abstract read.
- Survival: "The median survival after onset is 15 to 18 years." Mean onset "around 40-50 years". (GeneReviews HD, PMID 20301482.)
- Utility (EQ-5D-5L, HDBOI incl. US participants): overall 0.59; early 0.72, mid 0.62, advanced 0.37.
  - Source: Rodriguez Santana I et al. Humanistic Burden of Huntington Disease: Evidence From the Huntington Disease Burden of Illness Study. Neurol Clin Pract 2022. PMID 36540140. PMC9757103. Quote: "The mean EQ-5D-5L (n = 336) utility score was 0.59 (SD, 0.27)". Abstract read. Confidence medium-high.
- DERIVED lifetime direct medical cost after onset (undiscounted, LOW confidence): annual cost x 15 to 18 years.
  - Medicaid INCREMENTAL basis (HD minus matched non-HD, same abstract): $73,087 - $26,834 = $46,253 per year; x 15 = $693,795 to x 18 = $832,554.
  - Medicaid TOTAL (gross all-cause) basis: $73,087 x 15 = $1,096,305 to $73,087 x 18 = $1,315,566. This includes costs a person without HD would also incur.
  - Commercial basis (average of early and late stage only, middle stage not in abstract; these are all-cause totals for HD patients, not incremental): ($4,947 + $22,582) / 2 = $13,765; x 15 to 18 = $206,468 to $247,761.
  - Which to use is the project's call: if the engine's 0.60 marginal-cost share is meant to convert gross to marginal cost, the TOTAL basis may be intended; otherwise use the INCREMENTAL basis. Patel's sample is 64% late stage, so any all-years average built from it is inflated relative to a time-weighted course. Medicaid includes nursing-home care; commercial largely does not.
- DERIVED QALYs lived after onset: 0.59 x 15 = 8.85 to 0.59 x 18 = 10.62 (undiscounted). QALY loss = the engine's age-matched population QALYs from onset age to normal life expectancy minus these (US norms and life tables were not sourced in this unit).

### D2. Spinocerebellar ataxias (non-US)
- Value: mean annual societal cost EUR 18,776 per patient; EQ-5D index 0.48 (0.38 high severity, 0.58 low severity)
- Source: Lopez-Bastida J et al. Social economic costs and health-related quality of life in patients with degenerative cerebellar ataxia in Spain. Mov Disord 2008. PMID 17999424. Quotes: "The mean annual cost per patient with SCA was 18,776 euros."; "The mean EQ-5D index score was 0.48"
- Population: 84 patients, Spanish Ataxia Federation, data year 2004. Societal perspective (informal care and early retirement dominate). Currency EUR, likely 2004 euros (data year; price year not explicitly stated in abstract).
- Disease duration for derivation (GeneReviews): SCA2 "ten- to 15-year disease duration"; SCA1 onset to death "ten to 30 years"; DRPLA "Disease duration is on average eight years" with age at death about 49.
- DERIVED (LOW confidence): EUR 18,776 x 10 to 15 years = EUR 187,760 to EUR 281,640 per affected person (societal, undiscounted). No US SCA cost-of-illness was found in what I read (gap).

### D3. C9orf72 ALS/FTD
- Annual total cost per ALS patient, USA: US$69,475 (2015 US$), from a systematic review of 12 studies
  - Source: Gladman M, Zinman L. The economic impact of amyotrophic lateral sclerosis: a systematic review. Expert Rev Pharmacoecon Outcomes Res 2015. PMID 25924979. Quotes: "Standardized to the 2015 US$"; "as high as US$ 69,475 in the USA". Abstract read.
  - Corroboration: Larkindale 2014 (PMID 23836444): ALS $63,693 per patient-year (price year not stated in abstract).
- Survival with C9orf72 ALS: 20 months vs 26 months without the expansion (age-matched, Ireland)
  - Source: Byrne S et al. Lancet Neurol 2012. PMID 22305801. PMC3315021. Quote: "shorter survival (20 months vs 26 months) in patients with the repeat expansion". Abstract read.
- Onset: "usually between 50 and 64 years" (GeneReviews C9orf72, PMID 25577942).
- DERIVED lifetime ALS cost for a C9orf72 ALS case (LOW-MEDIUM confidence; a TOTAL cost of illness, not incremental over a person without ALS, and per the review it may include indirect costs): $69,475 x 20/12 years = $115,792 (2015 US$, undiscounted; survival measured from onset or diagnosis per source, not stated in abstract). C9orf72 FTD costs and penetrance by age were NOT sourced (gap); FTD-only cases may cost more (long-term care) and last longer.

### D4. DM1 congenital and childhood forms
- Mortality, congenital DM1 (UK cohort, 115 patients): 25% chance of death before 18 months; 50% chance of survival into the mid-30s
  - Source: Reardon W et al. The natural history of congenital myotonic dystrophy: mortality and long term clinical aspects. Arch Dis Child 1993. PMID 8481038. PMC1029229. Quotes: "a 25% chance of death before 18 months of age"; "a 50% chance of survival into the mid-30s". Abstract read.
- Perinatal features (118 cases, Canada/Mexico): intubation and ventilation 58%; neonatal death 16%
  - Source: Zapata-Aldana E et al. J Neuromuscul Dis 2018. PMID 30010141. Quote: "neonatal death was reported in 16% of the cases". Abstract read.
- Adult DM1 survival and costs: see dm1_cardiac.md (median survival 59 to 60; annual US cost $32,236, price year not stated).
- Costs specific to congenital or childhood DM1: NOT found (gap). Utility for congenital DM1: NOT found (gap).

## Caveats
- PGT-M effectiveness (misdiagnosis rate) and PND costs were not sourced.
- Uptake data are European and from selected, counseled carriers; US behavior data were limited to a 1987 attitude survey.
- Adult-onset diseases: the affected child's costs and QALY losses start decades after birth; discounting at 3% from birth to onset (for example, 45 years) multiplies them by 1.03^-45 = about 0.264 (derived: ln(1.03) = 0.02956; x 45 = 1.330; e^-1.330 = 0.264).

Searched:
- PubMed: "preimplantation genetic testing monogenic cost-effectiveness United States IVF cycle cost"
- PubMed: "Huntington disease direct medical costs United States stage"
- PubMed: "Huntington disease prenatal testing preimplantation reproductive choices uptake carriers"; "Huntington disease mutation carriers family planning prenatal diagnosis proportion used after predictive testing" (no hits)
- NCBI E-utilities: PMC10504548 tables (Combs 2023)
- PubMed citation lookup: Neal 2018, Wu 2014, Katz 2011 (ambiguous; resolved via Europe PMC)
- Europe PMC: Huntington reproductive/prenatal titles; Huntington EQ-5D by stage; Huntington survival/duration; C9orf72 survival; ALS US per-patient costs; SCA/ataxia cost titles; congenital myotonic dystrophy mortality
- Europe PMC: GeneReviews summaries for HD, SCA1, SCA2, SCA3, DRPLA, C9orf72, DM1, DM2 (clinical and genetic counseling sections)
