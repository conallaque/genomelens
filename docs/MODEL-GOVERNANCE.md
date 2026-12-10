# GenomeLens model governance

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

How the economic model decides what it may say, and what it refuses to say.
Written to be shown to a partner's scientific or HEOR reviewer.

## Model scope

**What is valued.** A clinical decision the sequence can change, where an
intervention exists, the genomic identity is established, a comparator says
what would have happened anyway, and a sourced effect estimate exists.

**What is not valued, deliberately.**

| Not valued | Why |
|---|---|
| Reproductive outcomes | Attaching a figure to an affected birth prices a prospective child. Reported as a decision, never as a dollar amount to the individual. |
| Findings with no intervention | A disease association with nothing to do about it is information, not value. |
| Pathways with no sourced trigger probability | A payoff without a probability is not an expectation. Reported as a conditional payoff, never converted. |
| Findings usual care would have reached | Real clinical value, no *genomic* value. |
| Sequencing-company benefit | A commercial benefit, not the individual's net monetary benefit. Never priced. |

## Data provenance

Every parameter carries a tier, and the tiers are enforced rather than
documented:

| Tier | Meaning | Constraint |
|---|---|---|
| `published` | A named source with a PMID or DOI | must cite |
| `derived` | Computed from published inputs | must name its inputs |
| `assumption` | A declared modeling choice | **may not cite a source** — the registry fails to load if it does |
| `registry` | A curated reference asset | carries its own provenance file |

Reference assets carry provenance in-band: `data/mt_rcrs_reference.tsv` records
the NCBI accession, retrieval date, sequence length and SHA-256 of the
sequence each base was read from; `data/y_haplogroup_coordinates.tsv` records
the lift source and what the result was verified against.

## Evidence qualification

A pathway is qualified only when every gate passes. Each gate can refuse, and a
refusal is reported at the stage it occurred with the specific evidence that
would clear it:

```
identity established  ->  intervention exists  ->  comparator resolved
  ->  effect estimate sourced  ->  trigger probability sourced
```

## Genomic attribution

The question is not what correct treatment is worth, but what sequencing added
over the route that would have happened anyway. Total management value and
genomic-attributable value are carried under **separate names** so no caller
can print one while meaning the other.

## Beneficiary separation

Value accruing to a payer, a relative, or a prospective child is not the
sequenced individual's gain. Beneficiaries are tracked per pathway and never
pooled into one figure attributed to one party. A total spanning several is
labeled as spanning them, and second-person address is selected by
`Metric.permits_second_person` rather than written by hand.

## Uncertainty

Conditional payoffs and expected present values are never summed and never
allowed to wear each other's label — the pairing is checked at construction,
not at render time. Scenario figures are reported and excluded from every
total. Ranges are labeled by basis (`illustrative_multiplier` is not a
confidence interval).

## Reproducibility

Every rendered figure traces to a computed payload; every payload figure traces
to a named parameter. Renderers are formatters and are structurally prevented
from computing — the guard is an AST walk, not a text scan. A render produced
from a modified working tree says so on its face.

## Fail-closed rules

The standing rule is **unsupported is unresolved, not zero**. Zero asserts that
acting is worth nothing; unresolved says the evidence does not support a
number. A model that emits zero for both is systematically overconfident
exactly where it knows least.

Instances currently enforced:

- unsourced trigger probability → conditional, never expected
- unresolved comparator → no attribution, not zero attribution
- un-orientable allele → no call, not non-carrier
- multi-base reference inside a reference block → no call (a block does not
  exclude an indel the caller was never asked about)
- unsupported genome build → refuse, do not coerce onto other coordinates
- population frequency not established → not "rare"
- marker contradicting the reference sequence → refused, not used
- one decision reached by two genomic routes → counted once

## Cohort governance

Individual conditional payoffs are **not** summed into a cohort total: they
refer to different unrealized triggers and are not commensurable. The type
system enforces it — a `CohortAggregate` built on `SUM_OF_EXPECTED` over a
conditional state cannot be constructed. Every cohort quantity carries its
aggregation basis, beneficiary scope, realization state, cohort size and
limitations.

Input reconciliation is checked against the **input count**, not derived from
the summaries, so dropping a genome raises rather than silently balancing.

## What this governance does not establish

Software correctness, consistently and reproducibly applied. It does not
establish that the model's clinical or economic assumptions are correct, and
it is not evidence of patient benefit. No clinical, payer or regulatory
validation is claimed.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
