# Economics hardening: long-haul report

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-23. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

**Date:** 2026-09-23. **Branch:** `decision-economics`, private repository only.
**Inputs:** synthetic fixtures, repository fixtures and public literature. No
personal genome, lab, report or run directory was read.

## 1. HLA (§2–§10, §85, §91)

**HLA_EVENT_VALUE_MISAPPLIED = PARTIALLY_CONFIRMED.** Full evidence table:
`hla_source_audit.md`.

- **Confirmed from the code.** Every carrier was booked a flat value, with no
  exposure probability and no reaction probability.
- **Confirmed from the sources.** No citation states the figures, and two of
  the cited analyses do not exist.
- **Inferred, not confirmed.** That the figures are per-event consequences.

| Pathway | Source estimand | Production estimand (before) | Match | Fix |
|---|---|---|---|---|
| B*58:01 / allopurinol | ICER per initiator, by ancestry (PMID 27916277) | 45,000 USD / 0.40 QALY per carrier | NO | ACTIONABLE_BUT_UNVALUED |
| A*31:01 / carbamazepine | UK ICER per tested (PMID 26046144) | 35,000 / 0.35 per carrier | NO | ACTIONABLE_BUT_UNVALUED |
| B*15:02 / carbamazepine | US ICER, Asian ancestry (PMID 31158306) | 60,000 / 0.50 per carrier | NO | ACTIONABLE_BUT_UNVALUED |
| B*57:01 / abacavir | incremental per tested (PMID 18784465) | tree, per carrier, unsourced p_rx | structure only | unchanged; blocker |

Headline impact: the personal headline was $0 before and after. The payer
projection lost $53,698,000 of modeled savings, and the top-interventions
list lost three HLA rows.

## 2. Headline reconciliation (§11–§18)

- **The personal total was built outside the canonical set.** On the §62
  reference profile, all 9 items (89,250 USD) lacked a pathway id.
- **Seven of those blocks were second pricings** of findings their upstream
  producers already emit. They bypassed upstream refusals: COMT and OPRM1
  (source-genre mismatch), addiction (a hypothetical source), vitamin D.
- **The public GIAB trio's identical 5,937 USD** was two of those items.
- The blocks are collapsed; see `personal_second_path_collapse.md`.
- **The two surviving items** (DPP and a measured, older biological age) are
  canonical, UNRESOLVED and never headline-eligible. The DPP effect is now
  the 10-year one (34%, PMID 19878986), not the 2.8-year one (58%).
- **The main report, the PDF and the econ sheet lead with the reconciled
  qualified headline.** It comes from one shared renderer reading
  `reconciliation.headline_value`. The pooled NMB stays visible with its
  UNRESOLVED badge.
- **The five contradictions** (CCR5, OPRM1, vitamin D, HFE H63D, MEFV) were
  reproduced from real analyzers. The monetized flag was a constant True.
  It is now derived from the canonical refusal: all five are unvalued with
  reasons, and the validator reports zero errors.

## 3. States, beneficiaries, visibility, parity (§12–§14, §26–§42)

- **Every canonical result carries four derived fields:** `additive`
  (credited in the reconciliation), `economic_state`, `bookable` and
  `headline_eligible`. The economic state is one of QUALIFIED, TRUE_ZERO,
  UNRESOLVED, REFUSED, ACTIONABLE_BUT_UNVALUED, INFORMATION_ONLY,
  DIFFERENT_BENEFICIARY or NO_ECONOMIC_PATHWAY.
- **Visibility is measured** by `tools/econ_parity.py`: every rendered dollar
  figure in report.html, economic_analysis.html and economics.html is
  canonical with its state, or a stated price.
- **The qualified panel is sectioned A–G** with the §35 ledger columns. The
  personal-mode suppression of figures is retired: the independent renderers
  stay off, and their canonical results are shown.
- **Refused rows print "not valued"**, never $0.
- **Qualified values on the reproductive, payer and family-cascade arms, and
  VOI, never reach the headline** (tested with a qualified fixture).
- **The reproductive benefit id was hard-coded to CFTR.** It now names the
  genes the arm prices.

## 4. Large values (§19–§25)

`large_value_audit.md`: NAT2, PON1, GSTT1, IL28B, exercise response and
chronotype are refused as source-genre mismatches, each with a verified
PMID. The detox rows alone carried 343,265,000 USD in the payer projection.
Flat per-carrier constants remain visible as UNRESOLVED; that is an open
blocker.

## 5. Final gates (measured by `python3 -m tools.econ_gates`)

| Gate | Reference scenario | Qualified fixture |
|---|---|---|
| ECONOMIC_SINGLE_SOURCE_OF_TRUTH | PASS | — |
| HEADLINE_WITHOUT_RECONCILED_PATHWAY | 0 | 0 |
| BOOKED_QUANTITY_WITHOUT_BENEFIT_ID | 0 | 0 |
| BOOKED_QUANTITY_WITHOUT_COMPARATOR | 0 (structural) | 0 (structural) |
| HEADLINE_RECONCILIATION_RESIDUAL | 0.0 | 0.0 |
| CROSS_BENEFICIARY_DOUBLE_COUNT | 0 | 0 |
| INFORMATION_VALUE_BOOKED_AS_ACTION_VALUE | 0 | 0 |
| UNVALUED_RENDERED_AS_ZERO | 0 | — |
| MONETIZED_WITHOUT_CANONICAL_VALUE | 0 | — |
| Validator errors | 0 | — |
| Headline value | NOT AVAILABLE | 800.0 (= 500 + 300) |

BOOKED_QUANTITY_WITHOUT_COMPARATOR cannot be nonzero under the current
qualification rule, because a result without an established comparator is
not evidence-qualified. It is a structural gate and is not covered by
mutation testing.

## 6. Open blockers

Recorded in `open_blockers.md`:

- HLA_ACTIONABLE_ROWS_UNVALUED
- HLA_STRATUM_GATE_NOT_ENFORCEABLE
- HLA_B5701_ABACAVIR_PARAMETERS_UNSOURCED
- ZERO_WRITTEN_FOR_UNVALUED_ROWS (data-level zeros; rendering is fixed)
- PGX_TREE_SILENT_PARAMETER_DEFAULTS
- EXTERNAL_CEA_KEYED_BY_DRUG_NOT_DECISION
- PERSONAL_SHEET_SURVIVORS_REST_ON_UNSOURCED_CONSTANTS
- UPSTREAM_ROWS_WITHOUT_CANONICAL_IDENTITY
- CROSS_ITEM_TOTALS_UNWIRED_FROM_THE_PERSONAL_SHEET
- UNKEYED_WELLNESS_ROWS_IN_THE_CANONICAL_LEDGER
- FLAT_PER_CARRIER_CONSTANTS_LABELED_AS_EXPECTED_VALUES

## 7. Privacy

| Gate | Value |
|---|---|
| PUBLIC_PUSH | NO (the public push URL is disabled) |
| PERSONAL_GENOMIC_FILES_ACCESSED | NO |
| PERSONAL_MEDICAL_FILES_ACCESSED | NO |

Every commit passed the structural privacy guard.

## 8. Release-blocker pass (after the adversarial review)

Synthetic inputs only: the §62 reference scenario, the synthetic chip fixture
(`data/test_genome.txt`) and the synthetic whole genome
(`scripts/make_econ_sample.py`). BEFORE is checkpoint `9a67e84`.

| Field | Reference | Chip | WGS | Change |
|---|---|---|---|---|
| Qualified NMB / ΔQALY / ΔLY | None | None | None | UNCHANGED |
| Pooled NMB (UNRESOLVED) | $5,173 → not available | $3,833 → $1,070 | $86,317 → $78,187 | REMOVED_UNSUPPORTED_VALUE |
| Pooled ΔCost | −$5,173 → n/a | −$3,086 → −$323 | −$23,006 → −$17,347 | REMOVED_UNSUPPORTED_VALUE |
| Pooled ΔQALY | 0.0 → n/a | 0.0075 → 0.0075 | 0.6331 → 0.6084 | REMOVED_UNSUPPORTED_VALUE |
| P(cost-effective) stated | 0.89 → not stated | 96.5% → not stated | 100% → not stated | RECLASSIFIED_VISIBLE_NOT_BOOKED |
| Cohort projection | $1.59M → None | $34.99M → None | $194.8M → None | REMOVED_UNSUPPORTED_VALUE |
| Personal-sheet total / ratio | $9,223 / 13.2 → None | — | — | REMOVED_UNSUPPORTED_VALUE |
| CYP2C19 NPV | −$54.85 → −$4.85 | — | — | REMOVED_DOUBLE_COUNT |
| Value of information | "−$599 (CI −$599 to −$599)" → not established | — | — | REMOVED_UNSUPPORTED_VALUE |
| Curated sources resolvable | 47.2% → 40.8% | — | — | CANONICALIZATION_ONLY |

What changed, in one line each:

- Refused rows never enter the pooled model (`haircut or 1.0` restored a
  refused row's 0.0 to full weight; 2 refused rows on the chip, 14 on the
  whole genome). An empty pool publishes no reference case, PSA or curve.
- Every hero claim is released only by its own result's qualification, and
  every probability of cost-effectiveness, share of cost-saving draws and
  number needed to screen only when the pooled NMB is qualified.
- PGx NPV and payback net the booked share of one shared genome reading.
- The value of information is one canonical statement everywhere.
- Flat per-carrier constants are refused at their producers: polygenic
  panels (the VOI policy text), MTHFR (ACMG, PMID 23288205), MR rows (exact
  outcome names; the "overl-oad" substring match is closed), HbS.
- `additive` marks the credited result, not its pathway; the validator
  recomputes the headline from its own predicates; cross-item totals over
  unqualified items are withheld with a stated reason, and the cohort
  projection counts qualified credited rows only.
- Parity is entity-level: every canonical figure carries an anchor checked
  for benefit id, pathway id, quantity, unit, sign, state, beneficiary,
  headline eligibility and ratio.

Final gates (fresh chip and whole-genome runs, `--run-dir`): unmatched
figures 0 on all four artifacts; entity, sign and ratio parity PASS;
findings-first 100% in payload with every page stating its state; refused
rows in the pool 0; unqualified CE-probability, NNS and VOI dollar statements
0; zero-width intervals 0; MTHFR booked value 0; cohort value from flat
constants 0; validator errors 0. The PDF's 21 dollar figures all appear in
the audited `report.html`.

Visible but not booked: the pooled NMB, ΔCost, ΔQALY, PSA mean and interval
(UNRESOLVED); the ΔLY of 0.3218 from the structural Markov cross-check, which
is not genome-attributable; replacement testing (payer, $990.6); the
reproductive arm (prospective child, not valued); the family-cascade proxy.

New entries in `open_blockers.md`: DRD2_BDNF_G6PD_FLAT_CONSTANTS_UNADJUDICATED,
UNREACHABLE_FLAT_TABLES_WITHOUT_A_PRODUCER_GUARD, COST_OF_INACTION_BLOCK_UNREACHABLE,
STRUCTURAL_LIFE_YEARS_NOT_GENOME_ATTRIBUTABLE,
VOI_DERIVED_PAYLOAD_BLOCKS_CARRY_FIGURES_WITHOUT_STATE and
POOLED_INTERNALS_READ_ZERO_WITHOUT_A_POOL. ZERO_WRITTEN_FOR_UNVALUED_ROWS
remains open at the data layer.

