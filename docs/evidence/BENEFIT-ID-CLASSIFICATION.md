# The 784 benefit ids, classified

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-11. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Reproduce: `PYTHONDONTWRITEBYTECODE=1 python3 -m tools.classify_benefit_ids`
Pinned by: `tests/unit/test_benefit_id_classification.py`

## Why this is a classification and not a conversion

The identity-drift audit reported **784 distinct benefit ids, 762 declaring
no mechanism**. Read as a defect count that invites one fix: declare a
mechanism for 762 ids. That fix would be wrong, and the tranche brief said so
explicitly — *"Do NOT force all 784 into the mechanism system if many are not
economic benefits."*

They are not. **750 of the 784 are one enumerated family** —
`benefit:{context_id}:{clinical_state}` from
`risk/carrier_clinical.py::economic_benefit_id` — which is an f-string over
two closed vocabularies, 50 clinical contexts × 15 clinical states. It is a
**finding identity key**, not a benefit. Giving all 750 an economic mechanism
would assert that this repository can price things it cannot, including the
absence of a finding.

## Census

Two axes, deliberately kept separate. Conflating them is how a test fixture
ends up counted as a live economic obligation.

| reach | n | meaning |
|---|---|---|
| `live_production` | 772 | produced by a module the report path imports |
| `test_only` | 25 | `benefit:t:*`, `benefit:test:*` and named fixtures |
| `analysis_tool_only` | 1 | `benefit:odyssey:carrier_panel`, in `tools/coverage_frontier_v4.py` and `v5.py` only — offline analysis, never in a user's report |

| econ role | n | meaning |
|---|---|---|
| `display_only` | 600 | a combinatorial finding key with a substantive clinical state; identifies a finding, books no money |
| `non_economic` | 150 | combinatorial keys whose state **cannot** denote a benefit (below) |
| `unknown` | 26 | 25 test fixtures + the one analysis-tool id |
| `alias_of_economic` | 9 | the four original PGx decisions, reached under nine ids across three surfaces |
| **`economic`** | **13** | **an economic surface actually books these** |

Total 798 by this census against the audit's 784; the census is a superset
because it enumerates the combinatorial family exhaustively and adds the
`decision:*` aliases the audit counted separately.

## The 150 that cannot be economic, by construction

| state | n | why not |
|---|---|---|
| `not_observed` | 50 | the absence of a finding |
| `identity_blocked` | 50 | a refusal to call a finding |
| `uncertain` | 50 | an unresolved call |

None can carry a treatment effect, so none can carry a dollar. This is
asserted, not asserted-about: `test_a_non_benefit_state_is_never_economic`
checks all three against the live economic surfaces.

## The 8 that must declare a mechanism — and all 8 do

| benefit id | mechanism | producing surface |
|---|---|---|
| `benefit:cascade:fh_relative_identification` | `family_cascade` | `econ/cascade_value.py` |
| `benefit:hfe_hh1_management` | `individual_health` | `econ/hfe_iron_pathways.py` |
| `benefit:lipid:ldl_lowering_management` | `individual_health` | `econ/lipid_pathways.py` |
| `benefit:pgx:abacavir` | `pharmacogenomic` | `econ/pgx_pathways.py` |
| `benefit:pgx:clopidogrel` | `pharmacogenomic` | `econ/pgx_pathways.py` |
| `benefit:pgx:fluoropyrimidines_5_fluorouracil_capecitabine` | `pharmacogenomic` | `econ/pgx_pathways.py` |
| `benefit:pgx:thiopurines_azathioprine_6_mercaptopurine` | `pharmacogenomic` | `econ/pgx_pathways.py` |
| `benefit:reproductive:cftr_partner_screening` | `reproductive` | `econ/reproductive_state.py` |
| `benefit:pgx:warfarin_dosing` | `pharmacogenomic` | `econ/pgx_pathways.py::SECONDARY_BENEFIT_IDS` |
| `benefit:pgx:codeine_antidepressant_metabolism` | `pharmacogenomic` | same |
| `benefit:pgx:tacrolimus_dosing` | `pharmacogenomic` | same |
| `benefit:pgx:simvastatin_myopathy_avoidance` | `pharmacogenomic` | same |
| `benefit:pgx:irinotecan_dosing` | `pharmacogenomic` | same |

The last five were declared during this tranche to finish the live identity
promotion. **CYP2C9 and VKORC1 deliberately share
`benefit:pgx:warfarin_dosing`** — they are one warfarin dosing decision, and
before the declaration each keyed on its own rendered label, so a person
carrying both actionable genotypes produced **two bookings for one
decision**. Keying the new ids on the gene rather than the decision would
have encoded that double-book permanently.

**Undeclared: 0.** The mechanism system's real coverage of its real
obligation is 13 of 13, not 22 of 784. The "762 undeclared" figure was
measuring a population the contract was never meant to govern.

## The measurement nearly passed vacuously

First run of the classifier reported `economic: 0, undeclared: 0` — a clean
bill of health produced by introspection that found nothing, because it
guessed at attribute names (`pgx.pathways`, `PATHWAY_SPECS`) that do not
exist. This repository has hit that failure once before, when a state-collapse
audit passed because `dir()` on an `Enum` returns only member names.

`econ_surfaces()` now **raises** if it finds zero ids, and
`test_the_economic_surface_scan_finds_something` asserts a floor of 8 with a
non-empty mechanism on each. A classifier that cannot fail is not a
classifier.

A second correction in the same spirit: the first version called any id
outside `tests/` `live_production`, which promoted
`benefit:odyssey:carrier_panel` — reachable only from two offline analysis
tools — into the live surface. `tools/` is now its own reach class.

## What remains open

* The 600 `display_only` ids have no declared mechanism and **should not get
  one**. What they do need is a guarantee that no economic surface ever keys
  on them. That is currently true by construction (the economic surfaces
  enumerate their own ids) but is not enforced by a type.
* `benefit:hla:HLA-B*57:01:abacavir` is an alias of `decision:pgx:abacavir`
  and resolves correctly, but it is a third naming convention for one
  decision. The alias table handles it; reducing the conventions would be
  better than continuing to alias them.
