# `econ/pgx_pathways.py` — audit of the table behind every numeric row

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

The eight currently-numeric economic rows are all pharmacogenomic. They are
priced from `DRUG_GENE_PATHWAYS` in `econ/pgx_pathways.py`, which no prior
audit had examined: the price-year work, the methods audit and the anchor
verification all pointed at `econ/params.py` and the curated tables in
`econ/health_economics.py`. So the table that generates the published
numbers had escaped scrutiny precisely because attention was elsewhere.

## 1. Thirty numerics, none registered

Five pathways, six numeric parameters each — `act_cost`,
`p_event_given_exposure`, `relative_risk_reduction`, `event_cost`,
`qaly_loss_per_event`, `population_p_rx`. All are literals in the dataclass
constructor. **None passes through `econ/params.py`**, so none carries a
tier and none appears in `assumption_burden()`.

This is the same defect class as `pgx_value_per_person` (250.0) and
`bia_annual_offset_per_actionable` (900.0), both surfaced and registered
earlier — but thirty times larger, and sitting directly under the only rows
that produce output. Registered coverage is reported as 56 of 74
parameters; these thirty are outside that denominator entirely.

## 2. Two tables price the same quantities and disagree six times

`econ/value_of_information.py::PGX_CEA` holds the same five quantities per
pathway under different names (`p_adr`, `rrr`, `adr_cost`, `qaly`, `p_rx`).
Compared field by field:

| pathway | field | `DRUG_GENE_PATHWAYS` | `PGX_CEA` | ratio |
|---|---|---|---|---|
| CYP2C19 / clopidogrel | QALY loss per event | 0.35 | 0.20 | 1.75x |
| HLA-B*57:01 / abacavir | QALY loss per event | 0.50 | 0.30 | 1.67x |
| TPMT / thiopurines | event cost | 25,000 | 18,000 | 1.39x |
| TPMT / thiopurines | QALY loss per event | 0.40 | 0.25 | 1.60x |
| NUDT15 / thiopurines | event cost | 25,000 | 18,000 | 1.39x |
| NUDT15 / thiopurines | QALY loss per event | 0.40 | 0.25 | 1.60x |

**The file documents one of these six.** The `CYP2C19` note says
"PARAMETER DISCREPANCY ... the disagreement is a real inconsistency between
two repository tables", singular. The abacavir and thiopurine disagreements
are undocumented.

**The direction is systematic.** `DRUG_GENE_PATHWAYS` is higher on every
QALY disagreement — 1.60x to 1.75x. That is not the signature of two
independent extractions from different sources, which would disagree in
both directions. It is the signature of one table having been revised
upward, or of two different judgment calls, and either way the benefit
magnitude depends on which table a consumer reads.

**Neither table is a superset.** `PGX_CEA` carries `SLCO1B1/simvastatin`
and `PGx-generic`, which `DRUG_GENE_PATHWAYS` lacks. So coverage differs in
both directions and neither can be deleted in favor of the other without
losing pathways.

## 3. Repetition consistent with judgment rather than extraction

Across five pathways: `event_cost` takes 3 distinct values, with 25,000
appearing three times; `qaly_loss_per_event` takes 3, with 0.40 three
times; `population_p_rx` takes 3, with 0.03 three times.

One event cost of 25,000 spans DPYD fluoropyrimidine toxicity, irinotecan
toxicity and thiopurine myelosuppression — three different toxicity
profiles with different management pathways. Round numbers repeated across
unlike conditions is the same structural tell that identified the curated
tables' shared `cost: 2_000` across BRCA1, BRCA2 and PALB2.

## 4. One source per pathway, six parameters per pathway

Each entry carries a single `source` — for example Schackman 2008 for
abacavir, Deenen 2016 for DPYD. A single CEA can plausibly supply an event
cost and an effect size. It will not supply `population_p_rx`, the
prescribing prevalence in this pipeline's population, which is a property
of the cohort rather than of the study. No parameter is individually
attributed, so which of the six the source actually supports is not
recoverable from the file.

## 5. Checked and found correct — TPMT/NUDT15 share all six values

This looked like the strongest instance of section 3 and is not a defect.
Both genes govern the same thiopurine dosing decision and the file says so:
"both genes govern the same thiopurine dosing decision, so a patient
deficient in both has one benefit, not two." They deliberately share an
economic benefit id, consistent with `econ/double_counting.py`'s rule that
two genomic findings can be one economic benefit. Identical parameters are
the correct representation, not duplication.

## Disposition

Nothing here is changed by this audit. The findings are ordered by what
would change a published number:

1. **Reconcile the two tables, or make one authoritative.** Six
   disagreements on quantities that set benefit magnitude, five
   undocumented. This is the only item that changes output today.
2. **Register the thirty literals** so they enter `assumption_burden()`.
   Expect registered coverage to fall again, for the same reason it fell
   from 77.8% to 75.7% earlier: the assumptions already existed.
3. **Attribute parameters individually** rather than one source per
   pathway, or state per parameter which are judgment.
4. `population_p_rx` is a cohort property and is unlikely to be sourceable
   from any published CEA — it may be honest to mark all five as
   assumptions rather than seek a citation.
