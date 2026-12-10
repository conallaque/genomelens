# BRCA1 parameter readiness

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

Status vocabulary is deliberately non-vague. `PARTIAL` is not
available, because it hides which of several different problems
applies.

| status | meaning |
|---|---|
| `READY_PRIMARY` | primary source, value + uncertainty, population matches, US-transferable |
| `READY_SECONDARY` | value + uncertainty from a source citing a primary not itself retrieved |
| `READY_REBASED` | usable after a stated currency/price-year or population rebasing |
| `SCENARIO_ONLY` | a value exists but cannot carry a validated claim |
| `SOURCE_IDENTIFIED_NOT_ACCESSIBLE` | the right source is known and behind a paywall |
| `NOT_FOUND` | searched, not retrieved |
| `CONFLICT` | two high-quality sources disagree; not to be averaged |

---

| parameter | source | primary? | value? | uncertainty? | population match? | US-transferable? | status |
|---|---|---|---|---|---|---|---|
| **breast penetrance, age-banded** | PMID 32676552 Table 2 | yes | yes, 6 anchors | yes, CIs | mixed ascertainment, flagged upward-biased | pooled multi-country | **`READY_PRIMARY`** |
| **ovarian penetrance, age-banded** | PMID 32676552 Table 2 | yes | yes, 5 anchors | yes, CIs | as above | as above | **`READY_PRIMARY`** |
| RRM → breast incidence | PMID 41931296 | yes | 2 vs 162 /10,000 PY | counts, no ratio CI | Swedish nationwide, unaffected carriers | structurally yes | **`READY_PRIMARY`** |
| RRM → residual breast risk | PMID 41931296 | yes | 2 /10,000 PY (1 of 507) | single event | as above | yes | **`SCENARIO_ONLY`** — one event |
| **RRSO → ovarian incidence** | as-cited "80–95%" | no | range only | **none** | unstated | unknown | **`NOT_FOUND`** |
| RRSO → all-cause mortality | PMID 38421677 | yes | BRCA1 HR 0.28 | 0.20–0.38 | international, BRCA1 separate | partly | `SCENARIO_ONLY` — Structure B only |
| **RRSO → breast incidence (BRCA1)** | PMID 36900415 vs PMID 38201529 | yes, both | RR 0.89 vs OR 0.62 | both | both BRCA1-separable | both | **`CONFLICT`** → modeled as **zero** |
| MRI → breast-cancer mortality | PMID 38421676 | yes | HR 0.20 | 0.10–0.43 | BRCA1-specific | partly | `SCENARIO_ONLY` — blocked downstream |
| MRI → stage shift | — | — | — | — | — | — | **`NOT_FOUND`** |
| MRI / mammography specificity | — | — | — | — | — | — | **`NOT_FOUND`** |
| background all-cause mortality | SSA 2023 q_x, pinned | yes | 240 rows | published e_x benchmark | SSA-area, not US-resident | flagged | **`READY_PRIMARY`** |
| **cancer survival by stage** | — | — | — | — | — | — | **`NOT_FOUND`** — blocks the screening arm |
| RRM uptake | 4 cohorts, 4 countries | yes | 12.5%–42% | counts | none US | **no US figure** | `SCENARIO_ONLY` |
| RRSO uptake | PMID 38421677 | yes | 67.8%, mean age 45.4 | counts | international | partly | `READY_SECONDARY` |
| perioperative mortality, RRM and RRSO | — | — | — | — | — | — | **`NOT_FOUND`** |
| RRM complication rate | PMID 41931296 | yes | 19/507 = 3.7% | counts | Swedish | structurally yes | `READY_SECONDARY` |
| post-surgical utility | PMID 20644999 | vignette | 0.88 / 0.88 | SD | US, hypothetical raters | yes | `SCENARIO_ONLY` — vignette TTO |
| post-RRSO utility | PMID 20644999 | vignette | 0.90 / 0.95 | SD | as above | yes | `SCENARIO_ONLY` |
| cancer-state utilities | PMID 20644999 | vignette | breast 0.84, ovarian 0.83 | SD | as above | yes | `SCENARIO_ONLY` — no treatment/survivorship split |
| metastatic utility | — | — | — | — | — | — | **`NOT_FOUND`** |
| screening cost | PMID 20644999 | yes | MRI $1,219; mammography $129 | none | **direct + indirect, not payer** | 2009 USD | **`READY_REBASED`** — perspective mismatch |
| surgery cost | PMID 20644999 | yes | RRM $10,591; RRSO $6,373 | none | as above; **no reconstruction split** | 2009 USD | `READY_REBASED` |
| cancer treatment cost | PMID 20644999 | yes | by phase of care | none | as above | 2009 USD | `READY_REBASED` — not by stage |
| confirmatory testing cost | PMID 20644999 | yes | $3,175 bundled | none | pre-*Myriad* pricing | 2009 USD | **`NOT_FOUND`** — figure unusable |
| **ascertainment probability** | as-cited 70% / 95% | no | point only | **none** | US | US | **`SCENARIO_ONLY`** |
| ascertainment timing | PMID 41931296 | yes | median age at testing 43.7 | range | Swedish nationwide | partly | `READY_SECONDARY` |
| discount rate | PMID 27623463 | yes, perspective | 3% secondary only | 0–5% sensitivity | US reference case | yes | `READY_SECONDARY` |

---

## Counts

| status | n |
|---|---|
| `READY_PRIMARY` | 4 |
| `READY_SECONDARY` | 4 |
| `READY_REBASED` | 3 |
| `SCENARIO_ONLY` | 8 |
| `CONFLICT` | 1 |
| `NOT_FOUND` | 6 |

**Six `NOT_FOUND` parameters, and one of them is structural:** cancer
survival by stage blocks the screening arm entirely, because the MRI
mortality effect cannot be reached without a stage→survival link.

**Highest-tier validation requires zero material `SCENARIO_ONLY`
parameters. There are eight**, including every utility and the
ascertainment probability that governs attribution. The expected
terminal tier is therefore `VALIDATED_SCENARIO`, and that is the
correct outcome rather than a shortfall.
