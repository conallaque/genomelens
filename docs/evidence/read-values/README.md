# What GenomeLens calculates for the read-level findings: the evidence behind each input

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Decision D-041 (2026-11-08). The project's words: "i want the calculated results to show up", in reply to decision D-040's "no benefit is priced, because none has a reviewed anchor". The inputs are in `data/econ/read_finding_values.json`, in this program's own words. This folder holds the research notes and the quotations behind them. GeneReviews permits noncommercial reuse only, so its quotations stay here and never reach shipped data.

The notes were gathered on 2026-11-08 by two research agents working from public abstracts, PMC full text and public reports. Every figure listed below was checked against its source before use. A cell an agent read through a web summarizer, rather than verbatim, is marked so in its note. Bot checks were never bypassed: the NIHR full report, NICE HTG665 and some NCBI Bookshelf pages returned one, and are listed in the notes as not read.

| File | Decision it feeds | Inputs used |
|---|---|---|
| `mtrnr1_aminoglycoside.md` | MT-RNR1 carrier avoids aminoglycosides (conditional on a prescription) | chance of hearing loss when exposed: 0.173, the excess over non-carriers in Göpel 2014; effect 1.0 (avoid-the-drug tier); 0.219 QALY a year lost (Fryback 2007 minus Arnoldner 2014); cochlear-implant costs of $57,198 once plus $1,523 a year in 2011 dollars (Semenov 2013); ten-year chance of an aminoglycoside of 1.8%, 2.7% and 5.7% by age band (derived) |
| `mito_variants.md` | LHON carrier who does not smoke; zeros for m.3243A>G, m.8344A>G and m.8993T>G | penetrance 0.175 for men and 0.054 for women (Lopez Sanchez 2021); effect of not smoking 0.29 (Kirkman 2009, derived); 0.435 QALY a year lost (Lawrence 2025); 5% of vision loss begins after 50 (GeneReviews LHON) |
| `dm1_cardiac.md` | DM1 cardiac surveillance and electrophysiology-guided pacing | chance of sudden death 0.0585 over 7.4 years (Wahbi 2012, derived); effect 0.72; 5.4 QALYs lost per sudden death (derived, a lower bound); pacemaker $10,673 (2023, Medicare) for the 53.2% with conduction delay |
| `reproductive_dominant.md` | a planned pregnancy with preimplantation or prenatal testing: Huntington disease, the dominant ataxias (Huntington disease's inputs, labeled), C9orf72 | uptake 0.58 (Decruyenaere 2007); IVF with PGT-M $29,609 to a live birth (2021, Combs 2023); Huntington disease: onset at 45, 16.5 years ill, utility 0.59, $46,253 a year (Patel 2023); ALS: onset at 57, 20 months, $69,475 a year (2015) |
| `fmr1.md` | a woman with a premutation in a planned pregnancy; zero for FXTAS | Yrigollen 2014 full-mutation risk by size (one AGG, mother aged 30) times 0.375; fragile X utility 0.49 (Chevreul 2015); $2,955 a year (Sacco 2013) |
| `friedreich.md` | Friedreich ataxia: a computed zero (not treating is the cost-effective choice at today's price), with the treatment's figure beside it | 1.19 QALYs and $2,792,000 incremental (ICER draft evidence report, 2026-10-15, 2025 dollars) |
| `untreatable_check.md` | the sound zeros: no treatment changes the course | GeneReviews and reviews per condition |

Clonal hematopoiesis uses the figures already in `docs/evidence/chip/CHIP-RISK-FIGURES.json`: a coronary hazard ratio of 2.2 for clones at 10% of blood cells or more (Jaiswal 2017), valued by the CAD polygenic score's statin decision; the blood-cancer risk is a sound zero.

Known gaps, each labeled where it applies:
- no adult data on hearing loss in exposed MT-RNR1 carriers;
- no US health-care cost of LHON vision loss;
- no ECG or Holter unit costs;
- no cost or utility for congenital DM1, SBMA, or a child with Friedreich ataxia;
- no penetrance for HTT's 36 to 39 repeats;
- no US cost of illness for the spinocerebellar ataxias;
- price years not printed for Patel 2023 and Sacco 2013.
