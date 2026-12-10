# Evidence ledger (rare-disease and pediatric pathways)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Machine-readable source: `data/evidence/pathway_evidence.json`. Rendered by `scripts/render_pathway_evidence_ledger.py`; do not edit by hand.

Every number a pathway model reads has an entry here; entries marked NOT VERIFIED or 'not used' are recorded so they are not re-introduced.

## GROSS2012 — Gross O et al. Kidney Int 2012;81:494-501
- **title**: Early angiotensin-converting enzyme inhibition in Alport syndrome delays renal failure and improves life expectancy
- **pmid**: 22166847
- **doi**: 10.1038/ki.2011.407
- **disease**: Alport syndrome
- **gene**: COL4A5/COL4A3/COL4A4
- **population**: European Alport Registry, three-generation families
- **sample_size**: 283
- **study_design**: retrospective registry cohort
- **intervention**: ACE inhibition by renal-function stage at start
- **comparator**: untreated relatives (n=109); treated at proteinuria (n=115)
- **endpoint**: age at dialysis
- **value**: untreated median 22; treated at proteinuria median 40; treated at impaired function median 25; sibling pairs: earlier therapy delayed dialysis 13 years; no patient treated at hematuria/microalbuminuria had reached renal failure; the 13-year delay is versus LATER OR NO therapy in older siblings (the abstract), so its comparator includes untreated patients
- **units**: years
- **evidence_level**: B strong observational
- **model_parameter**: median_age_kidney_failure_usual_care (40); time_shift_years (13, documentation only)
- **transformation**: the proteinuria-stage arm is the usual-care comparator; the sibling delay is scenario-only (level E) because its comparator includes no-therapy patients
- **limitations**: mixed genotypes and sexes; lead-time bias; confounding; abstract read, full text not available
- **verification**: PMID, abstract values verified via Europe PMC 2026-10-01

## GROSS2020 — Gross O et al. Kidney Int 2020;97:1275-1286 (EARLY PRO-TECT Alport)
- **title**: Early start of ramipril in children with Alport syndrome
- **pmid**: 32299679
- **doi**: 10.1016/j.kint.2019.12.015
- **disease**: Alport syndrome
- **population**: children 24 months to <18 years, hematuria/microalbuminuria, stage 0-1
- **sample_size**: 66
- **study_design**: randomized double-blind placebo-controlled phase 3 (22 randomized) plus open-label comparison (44)
- **intervention**: ramipril
- **comparator**: placebo / untreated
- **endpoint**: time to progression to the next albuminuria stage (co-primary with safety)
- **value**: HR 0.51 (0.12-2.20), not significant; open-label vs untreated 0.53 (0.22-1.29); safety rate ratio 1.00 (0.66-1.53) over 216.4 patient-years; the paper's Bayesian synthesis of both groups: HR 0.52 (0.19-1.39)
- **units**: HR
- **evidence_level**: A directly measured
- **model_parameter**: hazard_ratio_base (0.51; CI 0.12-2.20; Bayesian 0.52, 0.19-1.39 also shown)
- **transformation**: read as slower progression toward proteinuria and carried to the timing of kidney failure (a surrogate transfer, level D); also shown without carry-over beyond the usual-care start age
- **limitations**: 22 randomized; CI crosses 1; endpoint is albuminuria progression, not kidney failure; abstract only
- **verification**: abstract verified via Europe PMC; endpoint definition from the 2012 design paper PMC3395192

## ZENG2023 — Zeng M et al. Nephrol Dial Transplant 2023;38:2485-2493
- **title**: RAAS blockade in Alport syndrome: systematic review and meta-analysis
- **pmid**: 37218713
- **doi**: 10.1093/ndt/gfad105
- **url**: https://academic.oup.com/ndt/article/38/11/2485/7176081
- **disease**: Alport syndrome
- **population**: 8 studies (1 RCT, 7 cohorts)
- **sample_size**: 1182
- **study_design**: systematic review and meta-analysis
- **intervention**: RAAS blockade
- **comparator**: none
- **endpoint**: progression to kidney failure
- **value**: male XLAS HR 0.32 (0.22-0.48), low certainty; overall 0.33 (0.24-0.45)
- **units**: HR
- **evidence_level**: B strong observational
- **model_parameter**: hazard_ratio_high_benefit (0.32; the scenario)
- **transformation**: none; scenario only
- **limitations**: mostly observational; comparator is no blockade, not usual care; the male-subgroup certainty (low, per the abstract as read) was not independently verified
- **verification**: abstract values verified; PMID and DOI verified against the NCBI esummary record 2026-10-01

## JAIS2000 — Jais JP et al. J Am Soc Nephrol 2000;11:649-657
- **title**: X-linked Alport syndrome: natural history in 195 families and genotype-phenotype correlations in males
- **pmid**: 10752524
- **doi**: 10.1681/asn.v114649
- **disease**: X-linked Alport syndrome
- **gene**: COL4A5
- **population**: 401 males, 195 families, European
- **study_design**: registry cohort
- **endpoint**: end-stage renal failure by mutation class
- **value**: large deletion/nonsense/frameshift: 90% before age 30; splice 70%; missense 50%
- **units**: probability
- **evidence_level**: B strong observational
- **model_parameter**: (context for severity; not a model input)
- **limitations**: age-specific curves behind a paywall; mostly untreated era
- **verification**: abstract verified

## BEKHEIRNIA2010 — Bekheirnia MR et al. J Am Soc Nephrol 2010
- **title**: Genotype-phenotype correlation in X-linked Alport syndrome
- **pmid**: 20378821
- **doi**: 10.1681/asn.2009070784
- **disease**: X-linked Alport syndrome
- **gene**: COL4A5
- **population**: 681 males, 175 US families
- **study_design**: cohort
- **endpoint**: age at ESRD by mutation class
- **value**: mean age 37 missense, 28 splice, 25 truncating
- **units**: years
- **evidence_level**: B strong observational
- **model_parameter**: (severity context; not a model input)
- **verification**: abstract verified

## JAIS2003 — Jais JP et al. J Am Soc Nephrol 2003
- **title**: X-linked Alport syndrome: natural history and genotype-phenotype correlations in girls and women
- **pmid**: 14514738
- **doi**: 10.1097/01.asn.0000090034.71205.74
- **disease**: X-linked Alport syndrome
- **gene**: COL4A5
- **population**: heterozygous girls and women, 195 families
- **study_design**: cohort
- **endpoint**: ESRD before 40
- **value**: 12% in women vs 90% in men; risk rises after 60
- **units**: probability
- **evidence_level**: B strong observational
- **model_parameter**: (basis for excluding women from the male model)
- **verification**: abstract verified

## KASHTAN2018 — Kashtan CE et al. Kidney Int 2018;93:1045
- **title**: Unified classification system for disorders of the type IV collagen genes (Alport syndrome position)
- **pmid**: 29551517
- **doi**: 10.1016/j.kint.2017.12.018
- **disease**: Alport syndrome
- **gene**: COL4A5
- **study_design**: consensus position
- **value**: heterozygous COL4A5 women are not 'carriers' of X-linked Alport
- **evidence_level**: consensus
- **model_parameter**: _XLINKED_GENES['COL4A5'].female_het wording
- **limitations**: the wording is Kashtan's later summary (alportsyndrome.org 2019); the 2018 abstract does not address terminology
- **verification**: 2019 summary document text verified; 2018 abstract does not state it

## USRDS2024 — USRDS 2024 Annual Data Report, ESRD ch. 9
- **title**: Medicare spending for ESRD
- **url**: https://usrds-adr.niddk.nih.gov/2024
- **disease**: ESKD
- **population**: US Medicare FFS, primary payer
- **study_design**: registry cost report
- **value**: in-center hemodialysis $99,369 per person-year (2022); transplant $45,128; PD $85,845
- **units**: USD/person-year
- **currency_year**: 2022
- **evidence_level**: B strong observational
- **model_parameter**: cost_dialysis_year; cost_transplant_year
- **limitations**: prevalent patients; no first-year transplant split; Medicare FFS
- **verification**: read in a rendered browser 2026-10-01

## USRDS2025 — USRDS 2025 Annual Data Report, ESRD ch. 6 and CKD ch. 6
- **title**: Mortality; CKD costs
- **url**: https://usrds-adr.niddk.nih.gov/2025
- **disease**: CKD/ESKD
- **population**: US Medicare
- **study_design**: registry
- **value**: adjusted mortality dialysis 168.4 vs transplant 49.7 per 1,000 py (2023); dialysis age 18-44 73.7; CKD cost $31,176 per person-year (FFS 2023)
- **units**: per 1,000 py; USD
- **currency_year**: 2023
- **evidence_level**: B strong observational
- **model_parameter**: mortality_dialysis_year; mortality_transplant_year; cost_pre_failure_year
- **limitations**: CKD cost is any-CKD, age 66+; transplant 18-44 mortality not found
- **verification**: read in a rendered browser 2026-10-01

## WYLD2012 — Wyld M et al. PLoS Med 2012;9:e1001307
- **title**: A systematic review and meta-analysis of utility-based quality of life in chronic kidney disease treatments
- **pmid**: 22984353
- **doi**: 10.1371/journal.pmed.1001307
- **disease**: CKD
- **population**: adult late-stage CKD, 190 studies
- **sample_size**: 56000
- **study_design**: systematic review and meta-regression
- **endpoint**: utility (time trade-off)
- **value**: transplant 0.82 (0.74-0.90); pre-treatment CKD (adult stage 3-5) 0.79 (0.70-0.89); dialysis 0.70 (0.62-0.78)
- **units**: QALY weight
- **evidence_level**: B strong observational
- **model_parameter**: utility_pre_failure; utility_dialysis; utility_transplant
- **limitations**: adult; not Alport-specific; not pediatric
- **notes**: the PMID first supplied (22291572) resolves to an unrelated paper and was corrected
- **verification**: PMC full text read

## NADAC2026 — CMS NADAC, effective 2026-09-23
- **title**: National Average Drug Acquisition Cost
- **url**: https://data.medicaid.gov/
- **disease**: Alport syndrome
- **value**: ramipril 5 mg capsule $0.05141 per unit (about $18.77/year once daily)
- **units**: USD
- **currency_year**: 2026
- **evidence_level**: B strong observational
- **model_parameter**: cost_ramipril_year
- **limitations**: pharmacy acquisition cost, not dispensed price
- **verification**: queried live 2026-10-01

## BONILLA2015 — Bonilla FA et al. J Allergy Clin Immunol 2015;136:1186-1205
- **title**: Practice parameter for the diagnosis and management of primary immunodeficiency
- **pmid**: 26371839
- **doi**: 10.1016/j.jaci.2015.04.049
- **disease**: X-linked agammaglobulinemia
- **gene**: BTK
- **study_design**: guideline
- **value**: SS10 (grade C): proceed quickly with preventive/replacement therapy after diagnosis; SS11 (grade B): immunoglobulin replacement is indicated for disorders with significantly impaired antibody production
- **evidence_level**: guideline
- **model_parameter**: BTK clinical_action text
- **limitations**: does not state a dose of 400-600 mg/kg every 3-4 weeks (searched); does not quantify benefit of earlier start
- **verification**: full text read

## OTOOLE2022 — O'Toole D et al. J Clin Immunol 2022;42:827-836
- **title**: Retrospective analysis of USIDNET XLA patients
- **pmid**: 35288819
- **doi**: 10.1007/s10875-022-01237-1
- **disease**: X-linked agammaglobulinemia
- **gene**: BTK
- **sample_size**: 231
- **study_design**: registry retrospective
- **endpoint**: lower respiratory tract infection (ever)
- **value**: OR 1.216 (1.048-1.411) per year increase in age at start of therapy
- **units**: OR
- **evidence_level**: B strong observational
- **model_parameter**: (none: BTK is value-not-established)
- **limitations**: cross-sectional association; not a rate; no trough or hospitalization data
- **verification**: abstract verbatim via Europe PMC

## QUARTIER1999 — Quartier P et al. J Pediatr 1999
- **title**: Early and prolonged intravenous immunoglobulin replacement therapy in childhood agammaglobulinemia
- **pmid**: 10228295
- **doi**: 10.1016/s0022-3476(99)70246-5
- **disease**: X-linked agammaglobulinemia
- **sample_size**: 31
- **study_design**: retrospective survey
- **endpoint**: bacterial infections requiring hospitalization
- **value**: 0.40 to 0.06 per patient-year after treatment
- **units**: per patient-year
- **evidence_level**: B strong observational
- **model_parameter**: (none)
- **limitations**: cohort treated early; no delayed-start comparator
- **verification**: abstract verbatim

## PLEBANI2002 — Plebani A et al. Clin Immunol 2002;104:221-230
- **title**: Italian registry of X-linked agammaglobulinemia
- **pmid**: 12217331
- **doi**: 10.1006/clim.2002.5241
- **disease**: X-linked agammaglobulinemia
- **sample_size**: 73
- **study_design**: multicenter registry
- **endpoint**: chronic lung disease at diagnosis by age at diagnosis
- **value**: cumulative risk 0.17 / 0.40 / 0.78 for diagnosis at 5 / 10 / 15 years
- **units**: probability
- **evidence_level**: B strong observational
- **model_parameter**: (none)
- **limitations**: mixed treatment histories
- **verification**: abstract verbatim

## LOUGARIS2020 — Lougaris V et al. J Allergy Clin Immunol 2020
- **title**: Italian XLA registry: 168 patients
- **pmid**: 32169379
- **doi**: 10.1016/j.jaci.2020.03.001
- **disease**: X-linked agammaglobulinemia
- **sample_size**: 168
- **study_design**: registry
- **value**: regular IgRT reduced invasive infections; chronic lung disease 47% after 40 years; IgRT does not appear to influence chronic lung disease development
- **evidence_level**: B strong observational
- **model_parameter**: (none)
- **verification**: abstract only

## GRUNEBAUM2026 — Grunebaum E et al. Immunol Res 2026;74:111
- **title**: The cost-benefit of newborn screening for X-linked agammaglobulinemia and related B-cell lymphopenia
- **doi**: 10.1007/s12026-026-09842-7
- **disease**: X-linked agammaglobulinemia
- **study_design**: simplified cost-offset (budget-impact) arithmetic per 100,000 newborns
- **value**: the $111,053 per patient-year is an adult CVID figure taken from a review (PMID 39294910); $27,907 per life-year is borrowed from a SCID model (Chan 2011); full effect assumed
- **evidence_level**: not used
- **model_parameter**: (none: not used as an input)
- **limitations**: not a cost-effectiveness analysis; screening program, not a diagnosed child
- **notes**: a ChatGPT summary called this 'jackpot'; the full text does not support using it
- **verification**: full text read through a summarizer

## CAUDLE2020 — Caudle KE et al. Clin Transl Sci 2020;13:116-124
- **title**: Standardizing CYP2D6 genotype to phenotype translation: consensus recommendations from CPIC and DPWG
- **pmid**: 31647186
- **doi**: 10.1111/cts.12692
- **disease**: CYP2D6 pharmacogenomics
- **gene**: CYP2D6
- **study_design**: consensus
- **value**: Normal 1.25 <= AS <= 2.25; Intermediate 0 < AS < 1.25; Poor 0; Ultrarapid > 2.25
- **evidence_level**: guideline
- **model_parameter**: pgx/core.GENES['CYP2D6'].phenotype_bins
- **verification**: paper's Table 3 re-read after a summarizer misreported it

## CPICALLELE — CPIC CYP2D6 allele functionality table (API v405)
- **title**: CPIC allele table
- **url**: https://api.cpicpgx.org/v1/allele?genesymbol=eq.CYP2D6
- **disease**: CYP2D6 pharmacogenomics
- **gene**: CYP2D6
- **value**: *10 0.25; *41 0.25; *9 0.25; *17 0.5; *29 0.5; *1,*2 1.0; *3,*4,*5,*6 0
- **evidence_level**: guideline
- **model_parameter**: function_impact for rs1065852 (-0.75) and rs28371725 (-0.75)
- **notes**: the 2019 consensus had *9 and *41 at 0.5; lowered to 0.25 in the ClinPGx update of 2023-03-20
- **license_if_relevant**: CPIC curated content CC0 per the ClinPGx data-usage page
- **verification**: CPIC API read 2026-10-01

## CREWS2021 — Crews KR et al. Clin Pharmacol Ther 2021 (CPIC opioids)
- **title**: CPIC guideline for CYP2D6, OPRM1, and COMT genotypes and select opioid therapy
- **pmid**: 33387367
- **disease**: CYP2D6 pharmacogenomics
- **gene**: CYP2D6
- **study_design**: guideline
- **value**: labs may not detect duplications or hybrid genes; tests should state copy-number handling
- **evidence_level**: guideline
- **model_parameter**: structural_unresolved text
- **verification**: PDF text read

## FDA2017 — FDA Drug Safety Communication 2017-04-20
- **title**: FDA restricts use of prescription codeine pain and cough medicines and tramadol pain medicines in children
- **url**: https://web.archive.org/web/20171222145543/https://www.fda.gov/Drugs/DrugSafety/ucm549679.htm
- **disease**: CYP2D6 pharmacogenomics
- **study_design**: regulatory communication
- **value**: codeine and tramadol should not be used in children younger than 12 years
- **evidence_level**: regulatory
- **model_parameter**: EXCL_CYP2D6_CHILD text
- **license_if_relevant**: US government work
- **verification**: Wayback copy read (fda.gov URL now returns 404)

## MICHELSON2007 — Michelson D et al. J Am Acad Child Adolesc Psychiatry 2007;46:242-251
- **title**: CYP2D6 and clinical response to atomoxetine in children and adolescents with ADHD
- **pmid**: 17242628
- **disease**: CYP2D6 pharmacogenomics
- **gene**: CYP2D6
- **study_design**: pooled trial data
- **value**: poor metabolizers: greater symptom reduction, more heart-rate/BP rise, more decreased appetite and tremor
- **evidence_level**: A directly measured
- **model_parameter**: (none: no economic model)
- **notes**: efficacy and safety study, not a pharmacokinetic study as first described
- **verification**: abstract verbatim

## GUZAUSKAS2020 — Guzauskas GF et al. JAMA Netw Open 2020;3:e2022874
- **title**: Cost-effectiveness of population-wide genomic screening for hereditary breast and ovarian cancer
- **pmid**: 33119106
- **disease**: hereditary breast and ovarian cancer
- **gene**: BRCA1/BRCA2
- **study_design**: US Markov model, 2019 USD
- **value**: cascade: 70% of carriers inform family, 20% of relatives tested, $200+$200 per cascade test; ICER without cascade $92,600 at 30 and $354,500 at 45
- **currency_year**: 2019
- **evidence_level**: C externally derived
- **model_parameter**: carrier_hboc rows; cascade rows
- **limitations**: adult proband; no per-relative value; no child-proband model
- **verification**: PMC7596578 full text read

## KOLDEHOFF2021 — Koldehoff et al. Value Health 2021;24:303-312
- **title**: Systematic review of BRCA cascade screening cost-effectiveness
- **pmid**: 33518037
- **doi**: 10.1016/j.jval.2020.09.016
- **disease**: hereditary breast and ovarian cancer
- **study_design**: systematic review of 18 modeling studies
- **value**: cascade screening ICERs $6,500 to $50,200 per QALY
- **units**: USD/QALY
- **evidence_level**: B strong observational
- **model_parameter**: (none)
- **limitations**: mixed countries; no cost year in the abstract
- **verification**: abstract verbatim

## NOT_FOUND_SINGAPORE_ALPORT — AVBC 2025 cost-effectiveness of genetic testing for Alport syndrome with cascade testing (child.chi.sg), SGD 4,063 per QALY
- **title**: NOT FOUND
- **disease**: Alport syndrome
- **value**: not found
- **evidence_level**: not used
- **model_parameter**: (none)
- **notes**: searched; the site returned no such content; treat as unverified, possibly fabricated
- **verification**: NOT VERIFIED

## NOT_FOUND_JCO_BRCA1 — JCO 2024;42(16_suppl):10621, BRCA1 cascade $1,605/QALY
- **title**: NOT FOUND
- **disease**: hereditary breast and ovarian cancer
- **value**: not found
- **evidence_level**: not used
- **model_parameter**: (none)
- **notes**: publisher page returned 403; searches found nothing; implausibly low against every verified ICER
- **verification**: NOT VERIFIED
