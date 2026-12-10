# Supplement-rule firing rates by 1000 Genomes superpopulation

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

A firing rate is the share of assessable founders a rule suggests a product to. It is not an accuracy: it says nothing about whether a suggestion is right for anyone.

Sources: a multi-sample panel (3202 samples); per-locus region files of a multi-sample panel (15 positions, 3202 samples). Founders only. Each cell is fired / assessable.

Cross-check between sources: 9,606 genotype pairs compared, 0 differ.

| Rule | Loci | AFR | AMR | EAS | EUR | SAS | ALL | Note |
|---|---|---|---|---|---|---|---|---|
| b12 | rs1801198, rs602662 | 577 / 686 (84%) | 339 / 353 (96%) | 512 / 512 (100%) | 484 / 525 (92%) | 507 / 514 (99%) | 2419 / 2590 (93%) | fires for nearly everyone (2590 founders assessable) |
| caffeine | rs762551 | 465 / 686 (68%) | 145 / 353 (41%) | 279 / 512 (54%) | 276 / 525 (53%) | 359 / 514 (70%) | 1524 / 2590 (59%) |  |
| comt | rs4680 | 421 / 686 (61%) | 172 / 353 (49%) | 310 / 512 (61%) | 275 / 525 (52%) | 277 / 514 (54%) | 1455 / 2590 (56%) |  |
| creatine | rs1815739 | 686 / 686 (100%) | 353 / 353 (100%) | 512 / 512 (100%) | 525 / 525 (100%) | 514 / 514 (100%) | 2590 / 2590 (100%) | fires for nearly everyone (2590 founders assessable); takes wellness, passed as none |
| curcumin | rs1800795 | 685 / 686 (100%) | 339 / 353 (96%) | 512 / 512 (100%) | 423 / 525 (81%) | 502 / 514 (98%) | 2461 / 2590 (95%) | fires for nearly everyone (2590 founders assessable); takes phewas, passed as none |
| glutathione | rs1695, rs6721961 | 523 / 686 (76%) | 283 / 353 (80%) | 311 / 512 (61%) | 352 / 525 (67%) | 309 / 514 (60%) | 1778 / 2590 (69%) | takes tier1, passed as none |
| iron | rs855791 | 134 / 686 (20%) | 266 / 353 (75%) | 425 / 512 (83%) | 321 / 525 (61%) | 411 / 514 (80%) | 1557 / 2590 (60%) | takes carrier, passed as none |
| mthfr | none | 0 / 686 (0%) | 0 / 353 (0%) | 0 / 512 (0%) | 0 / 525 (0%) | 0 / 514 (0%) | 0 / 2590 (0%) | by design: the rule never suggests a product |
| mthfr_a1298c | none | 0 / 686 (0%) | 0 / 353 (0%) | 0 / 512 (0%) | 0 / 525 (0%) | 0 / 514 (0%) | 0 / 2590 (0%) | by design: the rule never suggests a product |
| omega3 | rs174547 | 30 / 686 (4%) | 283 / 353 (80%) | 394 / 512 (77%) | 295 / 525 (56%) | 135 / 514 (26%) | 1137 / 2590 (44%) |  |
| vitamin_d | rs10741657, rs2228570, rs2282679, rs731236 | 686 / 686 (100%) | 353 / 353 (100%) | 512 / 512 (100%) | 525 / 525 (100%) | 514 / 514 (100%) | 2590 / 2590 (100%) | fires for nearly everyone (2590 founders assessable); takes wellness, phewas, passed as none |
| zinc_dhea | rs1799941 | 49 / 686 (7%) | 96 / 353 (27%) | 1 / 512 (0%) | 235 / 525 (45%) | 77 / 514 (15%) | 458 / 2590 (18%) |  |

## What a suggestion rests on (all superpopulations)

Among the founders a rule suggests a product to: how many of those rest on a carried variant (the rest are a baseline suggestion with no variant carried), and the strongest tier of the suggestion.

| Rule | Suggested to | On a carried variant | Essential | Recommended | Optional |
|---|---|---|---|---|---|
| b12 | 2,419 | 2,419 (100%) | 0 (0%) | 2,419 (100%) | 0 (0%) |
| caffeine | 1,524 | 1,524 (100%) | 0 (0%) | 0 (0%) | 1,524 (100%) |
| comt | 1,455 | 1,455 (100%) | 390 (27%) | 0 (0%) | 1,065 (73%) |
| creatine | 2,590 | 2,114 (82%) | 0 (0%) | 2,114 (82%) | 476 (18%) |
| curcumin | 2,461 | 2,461 (100%) | 0 (0%) | 2,461 (100%) | 0 (0%) |
| glutathione | 1,778 | 1,778 (100%) | 0 (0%) | 1,778 (100%) | 0 (0%) |
| iron | 1,557 | 1,557 (100%) | 0 (0%) | 0 (0%) | 1,557 (100%) |
| omega3 | 1,137 | 1,137 (100%) | 395 (35%) | 742 (65%) | 0 (0%) |
| vitamin_d | 2,590 | 2,440 (94%) | 478 (18%) | 1,962 (76%) | 150 (6%) |
| zinc_dhea | 458 | 458 (100%) | 0 (0%) | 0 (0%) | 458 (100%) |
