# Ancestry fallback panel, measured on public founders

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

The ancestry fallback panel, measured on public 1000 genomes founders; a match rate is not the accuracy of any result a person sees, because the engine shows no ancestry call from this panel.

Sources: per-locus region files (12 positions, 3202 samples) of the 1000 Genomes high-coverage panel. Founders: 2590 (EUR 525, EAS 512, AMR 353, SAS 514, AFR 686). 12 markers, 11 independent after the engine's one-per-block rule.

## The shipped frequencies against the founders'

Effect-allele frequency. A shipped value outside the founders' 95% interval is marked with `!`.

| Marker | Gene | Effect allele | EUR | AFR | EAS | SAS | AMR |
|---|---|---|---|---|---|---|---|
| rs1426654 | SLC24A5 | A | 0.999 vs 0.997 | 0.065 vs 0.074 | 0.006 vs 0.012 ! | 0.55 vs 0.679 ! | 0.48 vs 0.592 ! |
| rs16891982 | SLC45A2 (palindromic) | G | 0.98 vs 0.940 ! | 0.05 vs 0.034 ! | 0.01 vs 0.007 | 0.3 vs 0.059 ! | 0.55 vs 0.466 ! |
| rs1042602 | TYR | A | 0.36 vs 0.374 | 0.003 vs 0.012 ! | 0.001 vs 0.001 | 0.05 vs 0.062 | 0.12 vs 0.241 ! |
| rs1805007 | MC1R | T | 0.09 vs 0.073 | 0.005 vs 0.003 | 0.001 vs 0.001 | 0.005 vs 0.005 | 0.02 vs 0.016 |
| rs12913832 | HERC2 | G | 0.635 vs 0.648 | 0.03 vs 0.027 | 0.005 vs 0.001 | 0.05 vs 0.071 ! | 0.22 vs 0.201 |
| rs3827760 | EDAR | G | 0.005 vs 0.011 ! | 0.003 vs 0.003 | 0.9 vs 0.872 ! | 0.02 vs 0.015 | 0.35 vs 0.391 ! |
| rs17822931 | ABCC11 | T | 0.05 vs 0.135 ! | 0.005 vs 0.012 ! | 0.85 vs 0.781 ! | 0.05 vs 0.480 ! | 0.3 vs 0.139 ! |
| rs671 | ALDH2 (selection) | A | 0.002 vs 0.000 | 0.002 vs 0.001 | 0.21 vs 0.174 ! | 0.005 vs 0.000 ! | 0.02 vs 0.003 ! |
| rs1229984 | ADH1B (selection) | A | 0.03 vs 0.028 | 0.005 vs 0.002 | 0.7 vs 0.695 | 0.07 vs 0.020 ! | 0.18 vs 0.058 ! |
| rs2814778 | DARC/ACKR1 | C | 0.005 vs 0.006 | 0.97 vs 0.965 | 0.005 vs 0.000 ! | 0.01 vs 0.000 ! | 0.06 vs 0.076 |
| rs4988235 | LCT (selection) | A | 0.51 vs 0.519 | 0.1 vs 0.026 ! | 0.005 vs 0.000 ! | 0.3 vs 0.112 ! | 0.3 vs 0.220 ! |
| rs182549 | MCM6 (selection) | T | 0.51 vs 0.521 | 0.1 vs 0.026 ! | 0.005 vs 0.000 ! | 0.3 vs 0.122 ! | 0.3 vs 0.222 ! |

**33 of 60** shipped values lie outside the founders' interval.

## What the fallback prefers, with the code's frequencies

Founders scored: 2590. Matches the recorded superpopulation: 2139 of 2590 (83%; 81% to 84%); without the admixed AMR group: 1921 of 2237 (86%; 84% to 87%). Founders for whom the engine made an ancestry call: 0.

| True group | Match | said EUR | said AFR | said EAS | said SAS | said AMR |
|---|---|---|---|---|---|---|
| EUR | 475 of 525 (90%; 88% to 93%) | 475 | 0 | 0 | 30 | 20 |
| AFR | 663 of 686 (97%; 95% to 98%) | 0 | 663 | 0 | 4 | 19 |
| EAS | 497 of 512 (97%; 95% to 98%) | 0 | 0 | 497 | 1 | 14 |
| SAS | 286 of 514 (56%; 51% to 60%) | 50 | 0 | 0 | 286 | 178 |
| AMR | 218 of 353 (62%; 57% to 67%) | 61 | 8 | 11 | 55 | 218 |

| The engine's own flag or margin | Matches |
|---|---|
| ambiguous | 508 of 872 (58%; 55% to 61%) |
| not ambiguous | 1631 of 1718 (95%; 94% to 96%) |
| margin 0 to 1 nats | 285 of 427 (67%; 62% to 71%) |
| margin 1 to 2.3 nats | 223 of 445 (50%; 45% to 55%) |
| margin 2.3 to 5 nats | 430 of 504 (85%; 82% to 88%) |
| margin 5 to 10 nats | 1155 of 1168 (99%; 98% to 99%) |
| margin 10 or more nats | 46 of 46 (100%; 92% to 100%) |

## The same, with the founders' own frequencies (in-sample: an upper bound for this panel)

Founders scored: 2590. Matches the recorded superpopulation: 2311 of 2590 (89%; 88% to 90%); without the admixed AMR group: 2079 of 2237 (93%; 92% to 94%). Founders for whom the engine made an ancestry call: 0.

| True group | Match | said EUR | said AFR | said EAS | said SAS | said AMR |
|---|---|---|---|---|---|---|
| EUR | 471 of 525 (90%; 87% to 92%) | 471 | 0 | 0 | 24 | 30 |
| AFR | 665 of 686 (97%; 95% to 98%) | 0 | 665 | 0 | 2 | 19 |
| EAS | 504 of 512 (98%; 97% to 99%) | 0 | 0 | 504 | 1 | 7 |
| SAS | 439 of 514 (85%; 82% to 88%) | 31 | 0 | 3 | 439 | 41 |
| AMR | 232 of 353 (66%; 61% to 70%) | 55 | 8 | 17 | 41 | 232 |

| The engine's own flag or margin | Matches |
|---|---|
| ambiguous | 373 of 580 (64%; 60% to 68%) |
| not ambiguous | 1938 of 2010 (96%; 96% to 97%) |
| margin 0 to 1 nats | 128 of 250 (51%; 45% to 57%) |
| margin 1 to 2.3 nats | 245 of 330 (74%; 69% to 79%) |
| margin 2.3 to 5 nats | 613 of 677 (91%; 88% to 93%) |
| margin 5 to 10 nats | 1048 of 1056 (99%; 99% to 100%) |
| margin 10 or more nats | 277 of 277 (100%; 99% to 100%) |

## The same, held out: frequencies measured on one half of the founders, scored on the other half (two folds)

Founders scored: 2590. Matches the recorded superpopulation: 2300 of 2590 (89%; 88% to 90%); without the admixed AMR group: 2077 of 2237 (93%; 92% to 94%). Founders for whom the engine made an ancestry call: 0.

| True group | Match | said EUR | said AFR | said EAS | said SAS | said AMR |
|---|---|---|---|---|---|---|
| EUR | 468 of 525 (89%; 86% to 92%) | 468 | 0 | 0 | 27 | 30 |
| AFR | 665 of 686 (97%; 95% to 98%) | 0 | 665 | 0 | 3 | 18 |
| EAS | 507 of 512 (99%; 98% to 100%) | 0 | 0 | 507 | 1 | 4 |
| SAS | 437 of 514 (85%; 82% to 88%) | 31 | 0 | 3 | 437 | 43 |
| AMR | 223 of 353 (63%; 58% to 68%) | 56 | 8 | 25 | 41 | 223 |

| The engine's own flag or margin | Matches |
|---|---|
| ambiguous | 374 of 593 (63%; 59% to 67%) |
| not ambiguous | 1926 of 1997 (96%; 96% to 97%) |
| margin 0 to 1 nats | 128 of 255 (50%; 44% to 56%) |
| margin 1 to 2.3 nats | 239 of 329 (73%; 68% to 77%) |
| margin 2.3 to 5 nats | 597 of 662 (90%; 88% to 92%) |
| margin 5 to 10 nats | 1076 of 1084 (99%; 99% to 100%) |
| margin 10 or more nats | 260 of 260 (100%; 99% to 100%) |

## How to read this

- A match is the engine's best single-population affinity equaling the founder's recorded superpopulation. The engine shows no ancestry call from this panel, so this is what the best match would be if it were shown, not the accuracy of anything on a report.
- The AMR group is recently admixed, so a different answer for one of them is often true of their ancestors.
- The measured-frequency run is in-sample, so it is an upper bound for twelve markers; the held-out run measures the frequencies on one half of the founders and scores the other half, so it is the honest estimate for a table measured this way. The gap between the code's own numbers and these is what the typed numbers cost.
- Founders are people in a public sequencing project, not a sample of any population.
