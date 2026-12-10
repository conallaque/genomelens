# Newborn screening: cost-effectiveness with probabilistic sensitivity analysis (research model), results template

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

**Research model: probabilistic sensitivity analysis over the newborn models' inputs; not a finding about any person**

This page shows the layout of the newborn-screening results that the program-level models in `econ/program/` produce. It lists the
methods as the shipped code sets them. Every result cell is embargoed until after ISPOR 2027; run the code to see the results.

## Methods

Every value below is read from the shipped code or the parameter registry.

- **Models:** `econ/program/newborn_psa.py` (`MODELS`), one per condition: `newborn_mcad`, `newborn_sma`, `newborn_pompe`,
  `newborn_krabbe`, `newborn_xald`, `newborn_pku`, `newborn_cf` and `newborn_scid`. They read no genome, and no run calls them.
- **Arms, per 100,000 births:** A0 no screening; A1 today's screen; A2 genome sequencing in place of the screen; A3 genome
  sequencing added to the screen. Each draw runs all four arms on the same inputs.
- **Decisions:** the screening decision is A1 against A0. The genome decisions, A2 and A3 each against A1, charge no genome price,
  so they are reported as the break-even genome price per birth.
- **Probabilistic sensitivity analysis:** 10,000 draws (`N_DRAWS`), seed 20261201 (`SEED`), 200 bootstrap resamples for the
  standard error of the partial value of information (`N_BOOTSTRAP`). Inputs are drawn independently.
- **Willingness to pay:** $118,891.36 per QALY (registry `wtp_per_qaly`).
- **Discount rate:** 3% a year for costs and QALYs (registry `discount_rate`).
- **Price year:** 2026 US dollars.
- **US birth cohort:** 3,628,934 births (CDC NCHS Data Brief 535, births in the United States in 2024), for the per-cohort value
  of information.

## Results

| Condition | Incremental QALYs per birth (A1 vs A0) | Incremental cost per birth (A1 vs A0) | ICER (A1 vs A0) | Net monetary benefit per birth at the WTP (A1 vs A0) | PSA mean net monetary benefit per birth, with 95% interval | Probability cost-effective at the WTP | EVPI per birth | EVPI per US birth cohort | Break-even genome price per birth, A2 vs A1 | Break-even genome price per birth, A3 vs A1 |
|---|---|---|---|---|---|---|---|---|---|---|
| MCAD deficiency | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| Spinal muscular atrophy | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| Pompe disease (infantile onset) | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| Krabbe disease (infantile) | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| X-linked adrenoleukodystrophy | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| Phenylketonuria | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| Cystic fibrosis | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |
| Severe combined immunodeficiency | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 | embargoed until after ISPOR 2027 |

Results are embargoed until after ISPOR 2027 (May 23-26, 2027). The code ships; run it yourself:
`python -m tools.dev.newborn_conditions_formulas [--out PATH] [--draws N]`. Without `--out`, the document is written to your
Desktop; `--draws 0` leaves the uncertainty sections out.
