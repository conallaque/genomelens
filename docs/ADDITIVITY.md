# Additivity: when the modeled total may add its rows

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

`econ/qualification/additivity.py` decides, for each published sum in `econ/totals/modeled_total.py`,
whether its rows may be added or whether adding them would count something
twice or mix things that are not commensurable. It is not a ban on combining
components: different diseases, different horizons, a cost-saving row beside a
QALY row, a lifetime value split into its first 10 years and the years after,
and axes a source simply does not state are all added, to the cent, exactly as
before. A set is refused only for a reason the module can name.

A refused set has **no total**: the figure is `None` (never `0.0`), its reason is
in `not_summed`, every consumer prints "not summed" with the reason, and the rows
keep their own values. The guard never raises into a build; an error inside it is
itself a refusal.

## What refuses

| kind | refuses when |
|---|---|
| `duplicate_credit`, `overlap` | two rows claim the same (intervention, outcome) (the repository's `double_counting` ledger decides); two windows of one outcome that are not the declared disjoint pair `first_10y` + `after_10y`; a windowless row beside a windowed one; a pool row for a disease a carrier decision in the same sum owns |
| `role`, `construct` | a row that cannot enter a subtotal (a benchmark alternate, a conditional value) or is not a QALY-based net monetary benefit |
| `price_year` | a cost of unknown price year in a constant-dollar sum (the labeled nominal sum is assessed with this rule off) |
| `population` | a value that accrues to relatives |
| `discount_rate` | rows that each *declare* a different source discount rate, or one row that contradicts its own |
| `perspective` | rows that EXPLICITLY declare different perspectives, read from the row's own `perspective` field (the pediatric registry's) or its source setting and normalized to `econ.economic_attribution.Perspective`: the consumer's own costs (`PATIENT_OUT_OF_POCKET`), the health-care sector (`HEALTHCARE_SECTOR`, which is payer and provider direct medical costs, so a payer row and a health-care-sector row are one perspective), `SOCIETAL`; or one row whose field and setting disagree |
| `stage` | a genome-first *screening* value beside post-sequencing values (project, 2026-09-28) |
| `unverifiable_identity` | **evidence tier only:** a non-zero row with no authored identity |
| `guard_error` | the check itself failed |

## How a perspective is read

The row's own `perspective` field first, then its source context's `setting`; the
pooled engine's rows carry the engine's own declaration (the health-care sector,
`engine.cheers_checklist`, pinned by a test). Only the HEAD of a declaration, the
clause before its first `:` or `;`, names the perspective: the pediatric
registry's "the consumer, assuming full insurance coverage: ... the payer cost is
reported apart and not charged" is a consumer figure, and matching "payer" in its
tail would read it as the opposite. A declaration that names two perspectives
("Healthcare sector (reference case), societal reported alongside") is
ambiguous: not classified, listed under `perspective_ambiguous_rows`, never
guessed. A row that declares none is UNSTATED and is never refused for that.
Compatible wordings are one perspective (the registry's "the consumer" and "the
individual" rows add); a refusal keeps one subtotal per declared perspective, and
the rows that state none form their own.

## What is disclosed, never refused

Horizons present; the ages at which values are struck; every axis a row does not
state (counted); the wording each perspective was declared in
(`perspective_declarations`); a source that did not count cost reductions ("cost
reduction not counted" is a scope limit the source states about itself, not a
perspective);
and, in the **research** tier, rows with no authored identity (named, because the
guard can establish neither overlap nor its absence for them, and the qualified
ledger already keeps them out of its own headline).

## What is published, and where

`modeled_total["additivity"]` holds one verdict per figure (`evidence_supported`,
`research`, `combined` for the internal reconciliation sum, `nominal`,
`per_drug_rows`): `additive`, `conflicts` (kind, the rows, why), `disclosed`,
`basis`, and, when refused, `groups` (the legitimate subtotals: rows that agree on
the axes that refuse and do not overlap each other) and `barred_rows` (rows that
can enter no subtotal, with why). `modeled_total["not_summed"]` maps each refused
figure to its reason. The uncertainty interval of a refused tier is `None` too.

## Project decisions this encodes (one line each)

* `additivity.BASIS_REFUSES`: which declared basis differences refuse
  (`discount_rate`, `perspective`, `stage`). A difference taken out of the set is
  disclosed under `disclosed["basis_differences"]` instead.
* `additivity.UNVERIFIABLE_BY_TIER`: the evidence tier fails closed on a row with
  no authored identity; the research tier discloses it (every finding is priced
  and reaches a headline, 2026-09-24).
* `modeled_identity.DISJOINT_WINDOWS`: the only window pair that is not double
  credit.

## The sunk-cost framing

The test price of an already-sequenced genome is sunk: it does not change whether
acting on a finding is worth it, so it is not charged. `value_net_of_test` is that
genome's findings less the price paid: a **retrospective, observed-findings**
figure (`value_net_of_test_basis`, the repository's `AnalysisBasis.OBSERVED_FINDINGS`).
It is not the expected value for someone deciding whether to be sequenced, which
averages over findings not yet known (`PROSPECTIVE_EXPECTED_YIELD`) and says
nothing about any one genome.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
