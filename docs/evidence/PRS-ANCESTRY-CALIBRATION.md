# Ancestry calibration of the polygenic percentiles: the held-out test that chose the method

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Written 2026-11-27 (X1; the scope of 2026-11-09, decisions D-043 on approved as recommended). The method is `risk/prs_calibration.py`, the test is `tools/benchmark/prs_calibration_validation.py`, and the panel it reads is described in
`docs/evidence/ANCESTRY-PCA-REFERENCE.md` (file SHA-256 `ff58a475400645d6a39cea61b0b180767b79875dbe4037d4d68281cf71596f0c`). Aggregate numbers only.

## The question

If a percentile means what it says, 20% of any group of people are at or above the 80th and 5% at or above the 95th. The program's polygenic percentile was the exact rank under a European Hardy-Weinberg model of each curated panel
(`risk/prs.py`, E-103). The test asks how the people of each ancestry fall under that, and under three ways of calibrating for ancestry, each fit WITHOUT the held-out people.

## What was compared

- `eur_hwe`: what the program did. - `blind`: the rank among the whole reference, ignoring ancestry. - `K6`, `K6_unshrunk`: the score regressed on the first six components (mean by least squares, variance on the log scale: Khera 2019,
Khan 2022), the percentile read in the standardized residuals; the second divides out the shrinkage of a held-out projection. - `neighborsK_pcP`: the person's rank among their K nearest reference people in the first P components
(unshrunk), with no model of the score's shape at all. The method shipped is `neighbors100_pc6`.

## Result

Across seven panels and five groups (35 cells per method), the share at or above the 80th and 95th percentile:

2,575 unrelated reference samples, 10-fold: every step is fit without the held-out fold. The share of each superpopulation at or above the 80th and 95th percentile (the target is 20% and 5%). Aggregate numbers only.

Reference: GRCh38_1000G_ALL (3,202 samples; the KING list's related samples removed); archive SHA-256 `a3749573b7f2bdbafbe724a13bf111d7fe0ba4c9daa18db0b8a68bb95094fca9`.

## Across the seven panels and five groups (35 cells per method)

| method | mean gap from 20% | worst gap from 20% | mean gap from 5% | worst gap from 5% | cells within 2 standard errors |
|---|---|---|---|---|---|
| eur_hwe | 11.0% | 48.6% | 4.9% | 27.9% | 12 of 35 |
| K6 | 1.4% | 6.3% | 1.3% | 4.5% | 27 of 35 |
| K6_unshrunk | 1.3% | 5.3% | 1.3% | 4.2% | 27 of 35 |
| blind | 8.7% | 25.2% | 3.0% | 10.1% | 8 of 35 |
| neighbors50_pc4 | 1.6% | 3.5% | 1.3% | 2.2% | 31 of 35 |
| neighbors50_pc6 | 1.6% | 3.6% | 1.2% | 2.3% | 31 of 35 |
| neighbors50_pc8 | 1.6% | 3.7% | 1.1% | 2.3% | 31 of 35 |
| neighbors100_pc4 | 1.1% | 2.9% | 0.8% | 2.1% | 33 of 35 |
| neighbors100_pc6 | 0.9% | 2.7% | 0.8% | 1.7% | 35 of 35 |
| neighbors100_pc8 | 0.9% | 2.3% | 0.8% | 1.9% | 35 of 35 |
| neighbors200_pc4 | 1.3% | 5.0% | 0.7% | 2.4% | 30 of 35 |
| neighbors200_pc6 | 1.1% | 4.7% | 0.6% | 2.2% | 33 of 35 |
| neighbors200_pc8 | 1.1% | 4.1% | 0.7% | 2.2% | 33 of 35 |

Shrinkage of a held-out projection per component (1 = none): PC1 1.00, PC2 0.99, PC3 0.97, PC4 0.96, PC5 0.80, PC6 0.75, PC7 0.71, PC8 0.64

### Coronary Artery Disease

12 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 0.1% / 0.0% | 29.3% / 13.1% | 19.5% / 6.9% | 17.3% / 3.2% | 5.9% / 0.6% |
| K6 | 19.5% / 4.9% | 21.9% / 7.4% | 20.7% / 7.9% | 19.6% / 3.4% | 20.0% / 2.5% |
| K6_unshrunk | 19.7% / 5.0% | 21.1% / 7.4% | 20.5% / 7.9% | 19.8% / 3.4% | 20.2% / 2.7% |
| blind | 0.6% / 0.0% | 40.2% / 15.1% | 29.2% / 8.9% | 26.3% / 4.8% | 15.5% / 0.8% |
| neighbors50_pc4 | 22.4% / 6.2% | 22.6% / 6.1% | 19.9% / 5.7% | 20.0% / 5.5% | 23.5% / 6.3% |
| neighbors50_pc6 | 22.0% / 5.6% | 21.2% / 5.5% | 19.3% / 6.9% | 20.0% / 5.5% | 23.3% / 6.7% |
| neighbors50_pc8 | 22.0% / 5.8% | 21.5% / 5.8% | 20.9% / 6.7% | 19.8% / 5.9% | 23.7% / 5.9% |
| neighbors100_pc4 | 21.6% / 5.9% | 21.4% / 6.5% | 18.9% / 5.9% | 18.9% / 5.1% | 21.5% / 6.5% |
| neighbors100_pc6 | 22.0% / 5.9% | 20.6% / 6.2% | 20.9% / 5.7% | 20.2% / 5.1% | 21.3% / 5.9% |
| neighbors100_pc8 | 21.3% / 6.0% | 20.6% / 6.2% | 21.3% / 6.3% | 20.6% / 5.1% | 21.3% / 6.1% |
| neighbors200_pc4 | 21.9% / 5.9% | 22.1% / 5.6% | 19.1% / 5.3% | 18.3% / 4.8% | 21.5% / 6.5% |
| neighbors200_pc6 | 22.5% / 6.6% | 21.4% / 5.6% | 19.3% / 5.9% | 19.2% / 5.1% | 21.5% / 6.5% |
| neighbors200_pc8 | 21.1% / 5.4% | 21.4% / 5.6% | 19.3% / 5.9% | 18.9% / 5.1% | 21.7% / 6.5% |

### Type 2 Diabetes

15 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 25.8% / 6.2% | 18.8% / 4.0% | 4.3% / 1.2% | 19.2% / 3.6% | 20.5% / 4.9% |
| K6 | 19.4% / 5.7% | 22.2% / 4.8% | 18.9% / 5.7% | 20.2% / 3.2% | 20.0% / 4.9% |
| K6_unshrunk | 19.5% / 5.7% | 21.9% / 4.8% | 19.3% / 6.1% | 20.4% / 3.2% | 19.8% / 4.5% |
| blind | 28.9% / 6.9% | 19.7% / 5.1% | 4.5% / 1.4% | 21.1% / 4.6% | 22.5% / 6.3% |
| neighbors50_pc4 | 21.6% / 5.5% | 20.3% / 4.6% | 21.9% / 6.7% | 20.9% / 6.5% | 21.3% / 7.2% |
| neighbors50_pc6 | 22.0% / 5.5% | 19.8% / 4.7% | 23.1% / 6.3% | 21.5% / 5.7% | 20.9% / 6.3% |
| neighbors50_pc8 | 21.8% / 5.8% | 20.1% / 4.7% | 23.5% / 6.3% | 21.7% / 5.1% | 21.9% / 5.5% |
| neighbors100_pc4 | 20.7% / 5.7% | 19.4% / 4.4% | 20.9% / 6.1% | 20.9% / 6.5% | 21.1% / 6.1% |
| neighbors100_pc6 | 21.0% / 5.4% | 19.4% / 4.4% | 19.9% / 6.3% | 20.8% / 6.3% | 20.0% / 5.7% |
| neighbors100_pc8 | 21.1% / 5.9% | 19.4% / 4.4% | 20.5% / 6.5% | 20.9% / 6.3% | 20.9% / 5.7% |
| neighbors200_pc4 | 20.4% / 5.1% | 20.9% / 5.9% | 21.1% / 5.5% | 20.4% / 5.1% | 20.0% / 4.7% |
| neighbors200_pc6 | 21.4% / 5.0% | 19.6% / 4.8% | 20.5% / 5.9% | 19.1% / 5.0% | 20.0% / 5.1% |
| neighbors200_pc8 | 21.3% / 5.4% | 19.6% / 5.0% | 20.7% / 5.9% | 19.1% / 5.0% | 20.0% / 5.3% |

### Breast Cancer

8 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 44.9% / 16.6% | 25.4% / 6.0% | 29.4% / 8.5% | 25.1% / 7.8% | 18.6% / 4.7% |
| K6 | 20.3% / 5.3% | 20.5% / 5.1% | 21.9% / 6.1% | 19.6% / 5.0% | 18.0% / 3.9% |
| K6_unshrunk | 20.1% / 5.3% | 20.8% / 5.1% | 21.5% / 5.9% | 19.4% / 4.8% | 18.2% / 4.1% |
| blind | 34.1% / 9.7% | 15.4% / 3.4% | 17.8% / 4.3% | 15.4% / 4.4% | 10.8% / 1.6% |
| neighbors50_pc4 | 20.2% / 6.2% | 21.7% / 6.4% | 19.7% / 5.1% | 22.9% / 7.2% | 20.9% / 6.3% |
| neighbors50_pc6 | 21.0% / 5.8% | 21.5% / 5.8% | 20.7% / 6.7% | 23.6% / 6.7% | 22.5% / 6.9% |
| neighbors50_pc8 | 19.9% / 5.8% | 21.2% / 5.8% | 20.9% / 6.7% | 22.3% / 6.5% | 21.5% / 5.7% |
| neighbors100_pc4 | 20.8% / 6.2% | 21.1% / 5.3% | 20.3% / 5.7% | 21.3% / 7.0% | 20.2% / 5.5% |
| neighbors100_pc6 | 20.7% / 6.2% | 21.8% / 5.6% | 20.9% / 6.1% | 21.7% / 6.5% | 20.5% / 6.5% |
| neighbors100_pc8 | 19.7% / 5.3% | 22.1% / 5.3% | 20.7% / 6.1% | 21.5% / 6.5% | 20.5% / 6.3% |
| neighbors200_pc4 | 20.0% / 6.0% | 19.2% / 4.7% | 19.1% / 5.7% | 22.3% / 7.4% | 20.0% / 4.5% |
| neighbors200_pc6 | 20.0% / 5.7% | 20.2% / 5.3% | 19.1% / 4.7% | 20.6% / 6.1% | 20.9% / 4.3% |
| neighbors200_pc8 | 21.0% / 5.9% | 20.2% / 5.3% | 19.1% / 4.7% | 20.9% / 6.3% | 20.7% / 4.1% |

### Prostate Cancer

7 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 68.6% / 32.5% | 20.5% / 6.0% | 19.3% / 5.9% | 17.1% / 4.8% | 39.5% / 14.3% |
| K6 | 20.4% / 4.5% | 22.8% / 7.1% | 19.5% / 4.3% | 17.3% / 4.6% | 21.5% / 5.9% |
| K6_unshrunk | 20.3% / 4.5% | 23.1% / 7.1% | 19.9% / 4.3% | 17.9% / 4.4% | 21.1% / 5.9% |
| blind | 44.4% / 13.7% | 9.7% / 1.7% | 8.5% / 1.2% | 6.3% / 1.1% | 19.6% / 3.9% |
| neighbors50_pc4 | 22.7% / 6.8% | 21.2% / 5.5% | 22.3% / 5.7% | 19.6% / 5.9% | 23.1% / 6.1% |
| neighbors50_pc6 | 22.0% / 6.4% | 20.9% / 6.1% | 21.5% / 6.3% | 19.4% / 5.7% | 22.7% / 6.1% |
| neighbors50_pc8 | 21.4% / 6.4% | 21.2% / 6.4% | 22.1% / 5.5% | 21.7% / 5.5% | 22.1% / 6.1% |
| neighbors100_pc4 | 21.3% / 5.3% | 21.1% / 5.6% | 19.9% / 5.3% | 19.2% / 5.1% | 21.3% / 5.9% |
| neighbors100_pc6 | 20.8% / 5.4% | 21.2% / 5.6% | 20.3% / 5.7% | 20.4% / 5.7% | 20.3% / 5.9% |
| neighbors100_pc8 | 19.8% / 5.6% | 21.2% / 5.6% | 20.5% / 5.5% | 20.9% / 6.5% | 19.6% / 5.3% |
| neighbors200_pc4 | 20.8% / 5.3% | 19.2% / 5.3% | 18.9% / 5.7% | 20.8% / 5.7% | 18.6% / 4.5% |
| neighbors200_pc6 | 21.0% / 5.3% | 19.9% / 5.6% | 18.7% / 5.5% | 20.8% / 5.9% | 18.8% / 4.7% |
| neighbors200_pc8 | 19.2% / 4.4% | 19.9% / 5.3% | 18.7% / 5.5% | 20.9% / 5.9% | 18.4% / 4.9% |

### Alzheimer's Disease (Late-onset)

15 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 37.7% / 14.4% | 17.1% / 3.4% | 11.2% / 2.0% | 21.3% / 4.8% | 14.9% / 5.1% |
| K6 | 20.0% / 0.9% | 20.8% / 5.1% | 17.8% / 8.1% | 26.3% / 2.9% | 18.0% / 9.2% |
| K6_unshrunk | 19.8% / 0.9% | 21.1% / 6.3% | 17.9% / 8.3% | 25.3% / 2.7% | 18.0% / 9.2% |
| blind | 35.4% / 11.6% | 14.8% / 1.1% | 9.3% / 1.6% | 19.6% / 3.4% | 13.7% / 3.1% |
| neighbors50_pc4 | 21.3% / 6.5% | 21.4% / 6.1% | 19.7% / 6.3% | 23.2% / 7.0% | 20.9% / 5.9% |
| neighbors50_pc6 | 20.4% / 5.8% | 21.5% / 5.8% | 21.1% / 7.3% | 22.5% / 6.7% | 22.5% / 6.9% |
| neighbors50_pc8 | 21.1% / 5.9% | 21.2% / 6.1% | 22.9% / 7.3% | 23.6% / 6.5% | 21.7% / 6.3% |
| neighbors100_pc4 | 20.0% / 5.9% | 20.8% / 5.3% | 19.5% / 5.7% | 21.7% / 5.9% | 20.9% / 5.9% |
| neighbors100_pc6 | 19.4% / 6.3% | 20.6% / 5.3% | 20.7% / 5.5% | 21.7% / 6.7% | 21.5% / 6.3% |
| neighbors100_pc8 | 20.3% / 5.7% | 20.6% / 5.6% | 20.5% / 6.3% | 22.1% / 6.9% | 20.7% / 5.9% |
| neighbors200_pc4 | 19.8% / 5.7% | 17.4% / 3.8% | 20.1% / 5.5% | 20.9% / 5.0% | 20.2% / 5.3% |
| neighbors200_pc6 | 19.5% / 5.3% | 18.1% / 4.2% | 21.5% / 4.9% | 20.8% / 5.5% | 20.2% / 5.1% |
| neighbors200_pc8 | 22.6% / 6.3% | 18.1% / 4.2% | 21.3% / 4.9% | 20.2% / 5.5% | 20.5% / 5.3% |

### Atrial Fibrillation

3 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 40.2% / 17.8% | 47.3% / 14.8% | 68.6% / 32.9% | 27.8% / 5.0% | 24.9% / 4.1% |
| K6 | 17.5% / 4.1% | 17.9% / 4.8% | 23.5% / 9.5% | 18.9% / 4.8% | 21.3% / 4.1% |
| K6_unshrunk | 17.5% / 4.1% | 17.7% / 4.8% | 23.5% / 8.1% | 19.6% / 4.8% | 21.9% / 4.1% |
| blind | 23.9% / 5.3% | 24.8% / 3.7% | 45.2% / 11.1% | 8.6% / 1.1% | 9.8% / 0.2% |
| neighbors50_pc4 | 22.8% / 5.2% | 21.2% / 6.4% | 23.1% / 6.9% | 21.5% / 6.9% | 21.7% / 6.9% |
| neighbors50_pc6 | 22.0% / 5.8% | 19.8% / 5.8% | 23.5% / 6.1% | 21.1% / 7.0% | 22.3% / 6.7% |
| neighbors50_pc8 | 20.3% / 6.4% | 20.1% / 6.1% | 21.9% / 6.3% | 20.9% / 5.9% | 22.1% / 6.7% |
| neighbors100_pc4 | 22.9% / 5.0% | 21.4% / 5.0% | 22.5% / 5.3% | 22.1% / 6.1% | 22.1% / 6.5% |
| neighbors100_pc6 | 21.1% / 5.7% | 20.6% / 5.0% | 22.7% / 5.1% | 19.2% / 6.3% | 21.3% / 6.3% |
| neighbors100_pc8 | 19.4% / 5.4% | 20.6% / 5.0% | 22.3% / 4.9% | 20.2% / 6.3% | 22.3% / 6.1% |
| neighbors200_pc4 | 21.4% / 4.9% | 22.1% / 6.2% | 22.5% / 2.6% | 24.9% / 6.3% | 24.9% / 5.7% |
| neighbors200_pc6 | 20.7% / 5.4% | 21.7% / 6.2% | 22.1% / 2.8% | 20.0% / 6.5% | 24.7% / 5.5% |
| neighbors200_pc8 | 18.5% / 4.7% | 21.7% / 6.2% | 22.1% / 2.8% | 20.0% / 6.5% | 24.1% / 5.5% |

### BMI / Obesity Tendency

7 variants. Share at or above the 80th / 95th percentile:

| method | AFR | AMR | EAS | EUR | SAS |
|---|---|---|---|---|---|
| eur_hwe | 10.9% / 1.6% | 4.8% / 0.6% | 4.5% / 0.2% | 17.7% / 3.2% | 12.1% / 2.0% |
| K6 | 20.3% / 5.7% | 21.1% / 4.3% | 18.9% / 6.3% | 21.7% / 4.6% | 18.6% / 4.5% |
| K6_unshrunk | 20.3% / 5.7% | 21.9% / 5.7% | 18.9% / 6.3% | 21.1% / 4.4% | 18.6% / 4.1% |
| blind | 21.0% / 4.7% | 12.5% / 2.0% | 11.4% / 2.4% | 29.7% / 8.0% | 20.7% / 6.3% |
| neighbors50_pc4 | 20.9% / 6.1% | 21.4% / 7.2% | 23.5% / 6.7% | 21.9% / 6.9% | 22.1% / 5.9% |
| neighbors50_pc6 | 21.6% / 7.0% | 21.5% / 6.7% | 21.3% / 6.7% | 21.9% / 6.7% | 21.7% / 5.1% |
| neighbors50_pc8 | 22.4% / 7.1% | 21.8% / 6.4% | 20.3% / 6.3% | 22.1% / 6.1% | 21.9% / 5.3% |
| neighbors100_pc4 | 19.7% / 5.4% | 19.4% / 5.3% | 22.3% / 6.5% | 20.9% / 7.0% | 20.5% / 5.7% |
| neighbors100_pc6 | 20.4% / 5.9% | 19.1% / 5.0% | 21.3% / 5.5% | 21.7% / 6.7% | 20.3% / 5.5% |
| neighbors100_pc8 | 20.1% / 5.9% | 19.1% / 5.0% | 21.5% / 5.5% | 21.1% / 5.9% | 20.3% / 6.1% |
| neighbors200_pc4 | 19.4% / 5.3% | 15.6% / 4.1% | 21.7% / 5.1% | 20.4% / 6.5% | 20.0% / 5.3% |
| neighbors200_pc6 | 20.8% / 5.6% | 16.0% / 3.6% | 21.1% / 5.1% | 20.2% / 5.7% | 20.0% / 5.1% |
| neighbors200_pc8 | 19.8% / 5.6% | 16.0% / 3.6% | 20.9% / 4.9% | 19.2% / 5.7% | 20.3% / 5.3% |

## What this says, and where it still misses

- **The old percentile was far off for every group but the one it was built for.** Under `eur_hwe`, 23 of 35 cells are outside two standard errors; the worst is the atrial fibrillation panel for East Asians (68.6% at or above the 80th and 32.9% at or
  above the 95th, against 20% and 5%) and, for African ancestry, 40.2% and 17.8% on the same panel and 0.1% at or above the 80th on the coronary artery disease panel. Even Europeans were off (27.8% for atrial fibrillation).
- **Ignoring ancestry is not the fix** (`blind`: 8.7% mean gap, 25.2% worst): it moves the error from one group to another.
- **The regression methods leave eight cells outside two standard errors**, four on the Alzheimer's panel (led by a few large discrete effects, so its shape differs by ancestry), three on coronary artery disease and one on atrial fibrillation;
  a location and a spread cannot move a tail whose shape differs. (Ignoring ancestry leaves 27 cells outside; the old percentile, 23.)
- **Ranking among the nearest reference people leaves none**: `neighbors100_pc6` has a mean gap of 0.9% from 20% and 0.8% from 5%, a worst gap of 2.7% and 1.7%, and 35 of 35 cells within two standard errors. Fewer neighbors (50) are noisier;
  more (200) are less local and miss in some cells (the Alzheimer's panel again); 6 or 8 components do equally well, 6 was kept because the weaker components are shrunk the most.
- **Refusals**: a person whose 100th-nearest reference neighbor is further away than 99.5% of the reference's own people are from theirs is not calibrated (nobody is near enough): 77 of 18,025 person-by-panel evaluations (0.43%, about the
  design's 0.5%), which keep the old percentile with the reason on the panel.
- **The curated allele frequencies agree with the reference** (no variant of the seven panels is more than 0.15 from the reference's European frequency of the same allele), so no effect-allele or strand error was found by this check.
- **What this does not fix**: how well a score predicts outside the ancestry its effect sizes were estimated in (`risk/genomic_statistics.py`, item 16 of `docs/METHODS.md`); a 3-to-15-variant panel is lumpy, so shares at a tier boundary
  move in steps; the reference is 2,575 unrelated people of 26 populations, so a person from an ancestry it does not hold is refused, not placed; the test removes none of a panel's own variants (a person whose score used fewer
  variants has the reference scored on the same ones, which the function does, but that case is not in this table).
