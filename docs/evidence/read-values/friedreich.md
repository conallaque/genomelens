# Unit 4: Friedreich ataxia (FXN GAA, autosomal recessive)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Decision contexts:
(a) A person with biallelic FXN GAA expansions (possibly undiagnosed late-onset FA) learns the diagnosis and can start omaveloxolone (approved in the US for age 16+).
(b) A single-allele carrier: reproductive information only.

## Important correction to the brief
I found NO ICER report on omaveloxolone from 2022. ICER's Friedreich ataxia assessment (omaveloxolone and nomlabofusp) was announced 2026-05-26; the DRAFT Evidence Report was posted 2026-10-15 (public comment through 2026-11-11; evidence report due 2026-12-10; New England CEPAC meeting 2027-01-21; final report 2027-02-18). All ICER numbers below are from that DRAFT and may change. ICER does not give a Health-Benefit Price Benchmark in draft reports.

## Engine-ready summary

| Input | Value | Price year | Source |
|---|---|---|---|
| Incremental QALYs, omaveloxolone vs standard of care (lifetime, 3%) | 1.19 | | ICER draft 2026, Table 4.4 |
| Incremental evLYs | 1.56 | | same |
| Incremental life-years | 0.58 | | same |
| Incremental total cost | $2,792,000 | 2025 | same |
| Annual net price (WAC $413,904 less 23%) | $318,706 per year | 2025 | ICER draft Table E2.9 |
| ICER, base case | $2,300,000 per QALY; $1,800,000 per evLY | 2025 | ICER draft Table 4.5 |
| ICER, late-onset subgroup (> 24 years) | $3,200,000 per QALY | 2025 | ICER draft Table E5.2 |
| Annual price for $100,000/QALY | $16,193 | 2025 | ICER draft Table 4.11 |
| Annual price for $150,000/QALY | $22,934 | 2025 | ICER draft Table 4.11 |
| Derived annual price for $118,891.36/QALY | about $18,740 | 2025 | linear interpolation, below |
| NMB of treating at current net price (derived) | about -$2.65 million per patient | 2025 | derived, below |

Derivations:
- NMB at the engine threshold, using ICER's discounted incremental results: 1.19 QALYs x $118,891.36 = $141,481; $141,481 - $2,792,000 = -$2,650,519 per treated patient (healthcare sector, 3%, lifetime).
- Threshold price for $118,891.36/QALY: ICER's threshold prices rise linearly with the threshold. $16,193 + [(118,891.36 - 100,000) / 50,000] x ($22,934 - $16,193) = $16,193 + 0.37783 x $6,741 = $16,193 + $2,547 = $18,740 per year.
- Interpretation for the engine: at the current US net price, finding biallelic FXN expansions and starting omaveloxolone has strongly NEGATIVE net monetary benefit at $118,891/QALY. The clinical value is real (QALY gain about 1.2) but the drug cost dominates. If the engine values the diagnosis separately from the drug decision (e.g., cardiac surveillance, avoiding a diagnostic odyssey), that needs other inputs not sourced here.

## Inputs

### Input 1. Omaveloxolone efficacy, MOXIe part 2 (randomized)
- Value: mFARS difference -2.40 ± 0.96 points at 48 weeks vs placebo (p = 0.014); lower is better
- Population: 103 randomized (51 omaveloxolone, 52 placebo), ages 16 to 40, mFARS 20 to 80; 82 in full analysis set (40 vs 42); US, Europe, Australia
- Source: Lynch DR et al. Safety and Efficacy of Omaveloxolone in Friedreich Ataxia (MOXIe Study). Ann Neurol 2021;89(2):212-225. PMID 33068037. PMC7894504. DOI 10.1002/ana.25934
- Quote: "showed a difference between treatment groups of -2.40 ± 0.96 (p = 0.014)"
- What I read: abstract
- Confidence: high (RCT), moderate effect size; industry-sponsored (Reata).
- Caveat: ICER used -1.82 points in year 1 on the 93-point mFARS in the ITT population (manufacturer re-analysis), and a 27% slope reduction after year 1 (Nachbauer 2025), as model inputs.

### Input 2. Persistence of benefit (delayed-start analysis)
- Value: between-group mFARS difference -2.17 ± 1.09 at end of part 2, preserved at -2.91 ± 1.44 after 72 weeks of open-label extension
- Source: Lynch DR et al. Efficacy of Omaveloxolone in Friedreich's Ataxia: Delayed-Start Analysis of the MOXIe Extension. Mov Disord 2023;38(2):313-320. PMID 36444905. DOI 10.1002/mds.29286
- Quote: "was preserved after 72 weeks in the extension (-2.91 ± 1.44 points)"
- What I read: abstract
- Confidence: medium (open-label extension, noninferiority framing)
- Relevance: supports that starting EARLIER yields a lasting advantage that late starters do not recover, which is the mechanism by which earlier diagnosis could add value.

### Input 3. ICER cost-effectiveness (DRAFT, 2026)
- Source: Institute for Clinical and Economic Review. Disease-Specific Treatments for Friedreich's Ataxia: Draft Evidence Report, posted 2026-10-15. https://icer.org/wp-content/uploads/2026/10/ICER_Friedreichs-Ataxia_Draft-Evidence-Report_For-Publication_101526-2.pdf (no PMID). Text extracted locally with pypdf.
- What I read: executive summary (ES2-ES3), Sections 4.2 to 4.3 (pages 24 to 35), Supplement E2 and E5 tables.
- Quotes:
  - "At the current net price of $319,000 per year, omaveloxolone was associated with"; "health gains of approximately 1.2 QALYs"
  - "incremental cost-effectiveness ratios of $2.3 million per QALY"
  - "All costs used in the model were updated to 2025 dollars" (price year)
  - "Costs and outcomes were discounted at 3% per year."
  - Evidence rating for omaveloxolone vs no disease-specific therapy: "C++".
- Base-case table (Table 4.3, discounted): omaveloxolone total cost $3,596,000, QALYs 6.62, life-years 17.07; standard of care total cost $803,000, QALYs 5.43, life-years 16.49.
- Utilities used (Deger 2026, UK general-population TTO by mFARS band): 0-19: 0.85; 20-39: 0.76; 40-59: 0.60; 60-79: 0.25; 80-93: -0.18. Scenario using FA-COMS EQ-5D mapping roughly doubles the ICER ($4.8 million per QALY).
- Late-onset group in the model: mean age 49, baseline mFARS 43.2, natural progression 1.18 mFARS points per year while ambulatory (Rummey 2022, as cited by ICER).
- Non-drug annual health care costs used (Polek 2013 US data, restated to 2025 USD): not wheelchair-bound, e.g., hospital admissions $386, physician visits $1,163, therapist visits $2,663; mostly wheelchair-bound, e.g., homecare $36,760, hospital admissions $2,914. Heart failure (LVEF < 50%) $19,801 per year (Kazi 2024).
- Confidence: medium-high for the modeled numbers as a DRAFT; final values may change.
- Caveats: healthcare-sector perspective; modified societal perspective gives the same $2.3 million per QALY.

### Input 4. Does earlier diagnosis in late-onset FA change outcomes?
- Diagnostic delay exists, so WGS could move diagnosis earlier:
  - Indelicato E et al. Onset features and time to diagnosis in Friedreich's Ataxia. Orphanet J Rare Dis 2020;15:198. PMID 32746884. PMC7397644. DOI 10.1186/s13023-020-01475-9. EFACTS, 611 patients. Late-onset median time to diagnosis 3 years (IQR 1 to 7) vs 2 (1 to 5) for typical onset. Quote: "in the adulthood still leads to a significant diagnostic delay". Abstract read.
  - Machado DS et al. Prevalence and Diagnostic Journey of Friedreich's Ataxia in the State of Sao Paulo, Brazil. Cerebellum 2024;23(5):1916-1922. PMID 38520642. Quote: "Mean diagnostic delay was 7.8 ± 6.7 years". No difference between classical and late onset. Brazil. Abstract read.
- Direct evidence that earlier diagnosis improves outcomes in late-onset FA: NONE FOUND. The only indirect evidence is the delayed-start persistence (Input 2) and ICER's "Removal of Minimum Treatment Age" scenario ($2.1 million per QALY vs $2.3 million base), which models earlier initiation, not earlier diagnosis.
- Derived engine handling (labeled): years of earlier treatment = diagnostic delay avoided (median 3 years late-onset, Indelicato) x per-year benefit. Under ICER's model the per-year benefit is small relative to drug cost, so earlier diagnosis increases spending faster than QALYs; at the current price the NMB of earlier diagnosis via earlier drug start is negative.
- Confidence: low for any quantitative "earlier diagnosis" effect.

### Input 5. Course-modifying status and clinical guidance
- GeneReviews: Bidichandani SI et al. Friedreich Ataxia. GeneReviews, revised 2025-06-26. PMID 20301458. Read via the Europe PMC abstract (summary). Quote: omaveloxolone "has been shown to slow the progression of FRDA"; approved "in the United States and Europe for individuals age 16 years and older".
- At-risk relatives: echocardiography is offered "to determine if treatable cardiac manifestations of presymptomatic disease are present" (supports a cardiac-surveillance value of diagnosis, not priced here).
- Phenotype share: about 25% of biallelic expansion carriers have atypical FA, including late onset after age 25 (GeneReviews).

### Input 6. Carrier (single allele): reproductive only
- Carrier frequency about 1 in 100: Malaquias MJ et al. Mov Disord Clin Pract 2023;10(4):670-676. PMID 37070055. PMC10105111. Quote: "carriers are frequent (1/100)". Abstract read. (Population not specified in the abstract; Europe-based authors.)
- Recurrence: GeneReviews (PMID 20301458): if both parents are heterozygous, each child has "a 25% chance of inheriting biallelic FRDA-related genetic alterations".
- Derived: a carrier's risk of an affected child with a random partner = 1 x (1/100 partner carrier probability) x 1/4 = 1/400 = 0.25% per pregnancy, before partner testing. Reproductive value would use reproductive_dominant.md costs (IVF/PGT-M, prenatal testing) and an FA lifetime cost/QALY loss, which was NOT sourced in this unit (gap). ICER's SoC arm gives a modeled lifetime QALY total of 5.43 (discounted) from treatment start at age 16, which could anchor an FA QALY-loss derivation if needed.
- Confidence: medium for carrier frequency (European estimate); high for 25% recurrence.

## Caveats
- ICER numbers are DRAFT (October 2026). Re-check after the 2026-12-10 evidence report and the February 2027 final.
- Other HTA results (Canada CDA-AMC about $1.53 million CAD per QALY; Australia PBAC > $1,055,000 AUD per QALY) appeared only in web-search snippets; I did not read those documents, so they are NOT used as inputs.
- MOXIe's full analysis set was 82 of 103 randomized (40 vs 42); the abstract read does not give the reason for the difference.
- Engine handling of ICER values: ICER's QALYs and costs are already lifetime and discounted at 3%, so do NOT discount them again. Omaveloxolone acquisition cost is cost of acting; do not apply the 0.60 marginal-cost share to it.

Searched:
- PubMed citation lookup: Lynch 2021 Ann Neurol (ambiguous: 33938021, 33068037; resolved to 33068037 by volume 89, page 212)
- WebSearch: "ICER omaveloxolone Friedreich ataxia final evidence report 2022 cost per QALY health benefit price benchmark"
- WebFetch: ICER press release (2026-05-26); WebSearch "icer.org Friedreich's ataxia nomlabofusp omaveloxolone draft evidence report 2026"; WebFetch icer.org/assessment/friedreichs-ataxia-2027/; WebFetch ICER draft evidence report PDF (text extracted with pypdf, read pages 13-14, 34, 38-49, 128-153)
- PubMed: "omaveloxolone delayed-start analysis MOXIe open-label extension Friedreich"
- PubMed: "late-onset Friedreich ataxia diagnostic delay"
- Europe PMC REST API: GeneReviews Friedreich Ataxia (PMID 20301458) summary
