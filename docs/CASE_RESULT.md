# Case result

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

One structured finding, run through the production engine, reported with the
figures a payer or grant reviewer asks for. It adds no economic logic: the
figures are the engine's, restated and labeled. Private; not for a public build.

    python3 -m tools.build_case_result --records records.json --out DIR \
        --provider NAME [--prepared YYYY-MM-DD] [--notice-file FILE] \
        [--footer-file FILE] [--pdf]

`DIR` must be outside the repository (the tool refuses otherwise) and is
treated as private. `--provider` is printed on the labels ("NAME-PROVIDED
FACT"); the code carries no partner name. `--notice-file` is the user's own
wording, printed at the top, and `--footer-file` the project's wording printed on
every page; both are printed verbatim and never generated (paragraphs are
separated by a blank line). Anything shared with a partner needs both. The
footer is a table footer a browser repeats on every printed page; a fixed-position
box was tried and rejected because it clipped content or landed at the top of the
page. `--pdf` uses headless Chrome
through `core/pdf_export.py` if it is installed. Each record yields
`case-result_<label>.html` and `.json`. Example records:
`examples/case_result/synthetic_records.json` (synthetic).

## Scope

X-linked Alport syndrome (COL4A5), pathway `carrier_xl_alport_early_raas`: a
male child identified before kidney failure, earlier RAAS blockade against
blockade started at the proteinuria stage (assumed age 15). Per identified
carrier. The test that found the variant, program costs and any value to
relatives are not in the figures, and the document says so.

## Record

`label`, `gene` (COL4A5), `sex`, `age`, `zygosity`, `classification` are
required. Optional: `hgvs`, `review_stars`, `clinical_note`,
`current_medications`, `proteinuria_status`, `clinical_data` (hematuria,
egfr_creatinine, blood_pressure, hearing, eyes), `source`. An unknown field is
refused, so a misspelling is never read as "not provided". Nothing is inferred
from a missing field. The engine's variant screen needs review stars and
coordinates a partner record may not carry; placeholders are used and a test
shows the result does not depend on them.

## What the document shows

1. **Result.** Incremental QALYs, incremental cost (2019 USD, including the
   one-time counseling visit), net monetary benefit, and the **ICER** by the
   engine's own `CEAResult` rule: a ratio only where it means something
   (cost per QALY gained, or saving per QALY lost); "dominant", "dominated" and
   "no QALY difference" are stated, not divided. Beneath it, **Uncertainty**:
   what the model itself supports and what it does not (see below).
2. **Proteinuria status.** `not_provided`, `absent`, `microalbuminuria`,
   `proteinuria`. The model does not branch on the first three. A reported
   `proteinuria` makes the value zero by construction, because usual care in
   this model already starts blockade at that stage; the engine is not run,
   no ratio is printed, and the document says it is a label, not a modeled stage.
3. **Payer timing.** Cumulative difference in health-care spending at 1, 3, 5,
   10, 20, 30 years, to age 18, and lifetime, on two conventions side by side:
   the 3% present value the net monetary benefit uses, and the same flows
   undiscounted in constant dollars of the engine's price year, 2026 (a budget-year view). The lifetime row
   is reconciled to the engine's row. Costs are Medicare fee-for-service
   averages, not a state Medicaid schedule.
4. **Parameters.** Every parameter and assumption in five categories (patient
   fact, published, proxy, derived, model assumption) plus "missing, not
   imputed".
5. **Not computed.** Relatives (cascade), variant-specific progression,
   the cost of finding the variant, uptake, extra-renal outcomes.
6. **Reproducibility.** Engine commit and working-tree state, SHA-256 of the
   input and of the result (the same input on the same code gives the same hash).

## Uncertainty

Reported only where the model supports it, in the engine's own dollars, by the
engine's own function (`modeled_total._carrier_value`) applied to the model's
own readings. The base reading must reproduce the headline net monetary benefit
to the cent, or the block is withheld.

* **The range across the two readings** of the trial's hazard ratio: the base
  (slower progression, carried to kidney failure) and the lower bound (the
  effect only until usual care would start, no carry-over). Neither is measured.
* **One-way sensitivity at the published bounds** of the trial's 95% interval
  and of the paper's Bayesian synthesis, and at no effect, every other input at
  its base value; and the model's own one-way ranges for its other inputs.
* **The break-even hazard ratio** (in the engine's dollars) and **P(hazard
  ratio < 1)** under each published interval, a statement about the trial's own
  endpoint.
* **What is not established**, stated on the document: there is **no
  probability interval on the net monetary benefit**. The usual-care start age,
  the shape of the time to proteinuria and the carry-over of the effect are
  assumptions with no source distribution, so there is nothing to propagate,
  and the one-way ranges are never combined into an interval.

The figures tie to the pathway's methods table
(`docs/pathways/ALPORT_METHODS.md`): at age 5 the base is $40,244, the lower
bound $11,548, and the trial's interval bounds $149,209 and -$39,403.

## When a total is not summed

The evidence-supported value in the result table comes from the modeled total.
If `econ.additivity` refuses that sum (two rows crediting one consequence, or
rows on bases that contradict), the figure is `None`, the document prints "Not
summed" with the reason, and it is never printed as $0.

## Adding or changing a parameter

`econ/case_result._PARAM` holds one entry per key of
`econ/alport_pathway.PARAMS`: label, category, role and, for a proxy, the reason.
A test requires the two key sets to be equal, so a parameter added to the model
cannot reach a partner table uncategorized. The category is an analyst's
judgment of how far a figure travels from its source; it is not derived from
the model's A to E evidence level.

**The categories are not model tiers.** `modeled_total.basis_of` and `status_of`
treat any tier other than "assumption" as sourced, so a category passed to them
would render as VERIFIED. Nothing in the model imports this module, and a test
checks it.

## Known limits

One pathway. One pooled severity curve: the reported variant does not change
the figures. Proteinuria is a label on a stated status, not a state. Figures are
in 2026 dollars, the engine's price year (the `_2019` suffix on some output keys is an old name). A program-level ratio needs the cost of testing and delivery
added to the per-carrier figures here.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
