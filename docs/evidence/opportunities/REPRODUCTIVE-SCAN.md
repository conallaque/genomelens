# Reproductive and carrier screening — economic opportunity scan

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

## Premise corrected

**The three-way affected-child cost divergence is already dispositioned,
not live.** `econ/research/reproductive_state.py` (module docstring) names it — the same CF
outcome priced at $300,000, $300,000 and $7,718,929. Figure 1 is
`CARRIER_ECONOMICS` (`econ/totals/health_economics.py`), figure 2 is
`_AFFECTED_CHILD_COST_RETIRED` (frozen and unused, with a
four-point rationale in the comment above it), figure 3 is `AVERTED_OUTCOMES`
(`econ/pathways/reproductive/reproductive_value.py`). Post-mortem at
`econ/pathways/reproductive/reproductive_canonical.py` (module docstring). Reporting it as live would misstate
the repo.

## The live defect: 7 of 9 priced genes ship a naked point estimate

There is a **fourth** divergence, between two modules both on the report
path: `econ/pathways/reproductive/reproductive_value.py` (`AVERTED_OUTCOMES`) prices CFTR on modulator
acquisition alone; `econ/pathways/reproductive/reproductive_canonical.py` (`CFTR_RECORD`) prices it on
modulator **plus** non-drug disease management **plus** non-modulator
standard of care. Both reachable (`pipeline/stages/separate_arms.py` (`run`)).

The engine handles this correctly **when CFTR prices**:
`pipeline/stages/separate_arms.py` (`run`) stamps `total_nmb_status = "superseded"` and
`total_nmb_is_reference_case = False`.

**The gap is the guard.** `pipeline/stages/separate_arms.py` (`run`) is `if _sc:`, and `_sc` is
built there only from `CANONICAL_RECORDS`, which
`tests/unit/test_reproductive_canonical.py` (`test_frozen_scenarios_are_labelled_as_history_not_targets`) pins to `{"CFTR"}`.
The supersession stamp sits *inside* that block.

> For a person carrying SMN1, HBB, HEXA, GBA, SERPINA1, SMPD1 or ASPA
> **and not CFTR**, `_sc` is empty. No `scenario_range` is attached, no
> `total_nmb_status` is set, and `total_nmb`
> (`econ/pathways/reproductive/reproductive_value.py` (`value_carrier_findings`)) ships as an **unlabelled point estimate
> with no interval**. That is 7 of the 9 priced genes.

Compounding it: penetrance ranges are **collapsed to a midpoint** at
`econ/pathways/reproductive/reproductive_value.py` (`value_carrier_findings`), while `risk/family_planning.py` already
stores `(lo, hi)` — GBA is `(0.30, 0.90)` (`_RECESSIVE_CARRIER_FREQ`), SERPINA1
`(0.30, 0.70)` (`_RECESSIVE_CARRIER_FREQ`). A 3× spread is discarded at the collapse.

## Coverage

| Quantity | Count |
|---|---|
| ACMG 2021 Tier 3 target (~113 genes at ≥1/200) | ~113 — **gene list not present in this repo** |
| Genes with a registered carrier frequency | **18** (`risk/family_planning.py` (`_RECESSIVE_CARRIER_FREQ`)) |
| Genes with an era-correct averted-outcome magnitude | **8** (`econ/pathways/reproductive/reproductive_value.py` (`AVERTED_OUTCOMES`)) |
| Genes on a placeholder fallback | **1** (HFE) |
| Genes present-but-unvalued, with a stated reason | **9** (FLG, PAH, ACADM, GALT, BTD, ATP7B, ALDOB, BCKDHA, MEFV) |
| Genes with a componentized record **and an interval** | **1** (CFTR) |
| **X-linked reproductive pathways instantiated** | **0** — `Inheritance.X_LINKED` declared at `econ/research/reproductive_state.py`, used nowhere |

Every priced row is weighted through one shared cascade:
`p_partner_carrier × 0.25 × penetrance × 0.667`
(`econ/pathways/reproductive/reproductive_value.py` (`ReproductiveFinding.p_affected_child`)), minus one partner-screening charge,
scaled by `P_PLANNING_PREGNANCY = 0.50`.

## The collision answer is structural, and it reframes the question

- `Outcome` (`econ/qualification/double_counting.py`) has five members. **No
  reproductive member.**
- `Intervention` has six. **No reproductive member.**
- `LEDGER` holds **no reproductive credit.**
- `econ/qualification/qualified_surface.py` (`from_reproductive`) builds the CFTR reproductive identity
  from `_refusal_identity(...)`, and `EconomicIdentity.__post_init__`
  forces any sentinel identity to `NON_AGGREGATABLE`.

**No live reproductive pathway holds a non-sentinel `credit_key`.**
Collision with the personal-medical arm is impossible by construction;
the only risk is intra-arm. So "check for collision" converts into
**"new `Intervention`/`Outcome` enum members are a registration
prerequisite"** — a candidate cannot be aggregated at all until the
pair is nameable.

This also settles MUTYH: personal-arm surveillance and reproductive
partner-relevance are the same gene with different credit keys.
Authority: `econ/qualification/double_counting.py` (`EconomicIdentity`), *"A GENE SYMBOL IS NOT AN
IDENTITY."* No collision.

## Constructs missing from this arm

| Construct | Status |
|---|---|
| **Sequential / conditional partner testing** | **ABSENT and not refused.** Partner screening is charged unconditionally and once (`econ/pathways/reproductive/reproductive_value.py` (`ReproductiveFinding.nmb`), `econ/pathways/reproductive/reproductive_canonical.py` (`CFTR_RECORD`), `econ/totals/health_economics.py` (`_family_planning_findings`)). The real decision is sequential. Note the direction: the charge falls on someone already known to be a carrier, so the saving accrues to the *program*, not this person — which changes the beneficiary |
| **Recessive sibling cascade** | ABSENT. `econ/pathways/reproductive/cascade_value.py` (`CASCADE_PATHWAYS`) instantiates exactly one pathway, autosomal-dominant FH. `MENDELIAN_FIRST_DEGREE_SHARING = 0.5` coincides numerically for a recessive carrier's sibling but its *source string* asserts a dominant derivation — reusing it verbatim would be a false citation |
| **Confirmatory/diagnostic pathway cost** | PARTIAL. CPT cascade priced (`econ/pathways/open_pathway_adjudication.py` (`ADJUDICATIONS`)). Counseling **refused** because CPT 96040 has no fee-schedule row (`ADJUDICATIONS`) — correct; deriving from RVUs would manufacture a number. **IVF/PGT-M and prenatal-diagnosis cost absent**, flagged as a KNOWN GAP at `econ/pathways/reproductive/reproductive_canonical.py` (`CFTR_RECORD`) with the direction correctly stated: omitting it OVERSTATES net benefit |
| **VUS / inconclusive disutility** | ABSENT entirely. Actively protected from a bad fix: `econ/parameters/cost_utility_registry.py` (`COST_GAPS`) registers `"any_lifetime_cost": "no source consulted reports one"`, enforced by a test. Also: `ResidualRisk` (`econ/research/reproductive_state.py`) records that **no panel detection rate is registered anywhere**, so false-reassurance harm cannot be sized even in principle |
| **Expanded-panel yield** | The F_ROH → yield refusal (`econ/voi/value_of_information.py` (`ROH_FOUNDER_F_THRESHOLD`)) is **correct** — a person's own F_ROH describes their parents' relatedness, not their children's (`ROH_FOUNDER_F_THRESHOLD`). But it is **narrower than the construct**: tier-based yield is anchored on per-gene carrier frequency and needs no autozygosity input. That is simply absent |

## Ranked candidates

| Rank | Candidate | Beneficiary | Class | Countervailing harm |
|---|---|---|---|---|
| 1 | **Attach an interval to the 7 non-CFTR priced genes** (close the `if _sc:` guard in `pipeline/stages/separate_arms.py` (`run`)) | prospective child | **READY** | The interval will be wide and will include values below the decision cost for ASPA and SMPD1 — it can make the arm look worse, correctly |
| 2 | **FMR1 premutation, dual-arm** | **split**: FXPOI/FXTAS → person sequenced; fragile X → prospective child | **BLOCKED (analytic validity)** — *corrected; was READY (structure)*. The reproductive arm turns on the CGG repeat SIZE, and short-read 30x cannot supply it: short reads are "unable to genotype large and/or complex" expansions (PMID 34034831), and a full mutation exceeds 600 bp. A ready structure is moot when the input cannot deliver the discriminating measurement — the same reasoning row 6 already applies to alpha-thalassemia phase. Magnitudes remain NEEDS_PARAMETER_WORK behind that | Premutation disclosure creates reproductive-window anxiety and FXTAS anticipation with no preventive therapy; AGG-interposition uncertainty makes transmission risk an interval by construction |
| 3 | **Tier-based panel yield as a COUNT** | prospective child | READY as a count, NOT_SUPPORTABLE as a dollar figure | Every added gene adds VUS — a yield count published without a VUS count is a benefit without its harm |
| 4 | Sequential partner-screening cost | screening **program** | NEEDS_PARAMETER_WORK | Sequential testing delays the result; in an established pregnancy, delay forecloses options |
| 5 | Recessive sibling cascade | **sibling** — a third beneficiary | NEEDS_PARAMETER_WORK | Family-disclosure harm; sibling's own reproductive autonomy |
| 6 | Alpha-thalassemia (HBA1/HBA2) | child **+ pregnant person** (Hb Bart's carries maternal risk) | NEEDS_PARAMETER_WORK | Requires cis/trans deletion phase, which short reads do not resolve — same defect that blocks CFTR poly-T (`econ/pathways/reproductive/reproductive_value.py` (`_modifier_block`)) |
| 7 | GJB2 hearing loss | prospective child | NEEDS_PARAMETER_WORK | **Deafness-community framing.** Valuing averted deafness as averted cost is contested in a way averted Tay-Sachs is not; any figure needs an explicit statement of whose utility it uses |
| 8 | IVF/PGT-M and prenatal-dx cost | child (cost side) | NEEDS_PARAMETER_WORK | None — this *lowers* the arm, which is the point |
| 9 | VUS disutility | person + partner | **NOT_SUPPORTABLE** | — |
| 10 | F_ROH → yield multiplier | child | **NOT_SUPPORTABLE** (already refused) | — |
| 11 | The 9 unvalued genes as a batch | child | **NOT_SUPPORTABLE as a batch** — but ATP7B, BCKDHA and MEFV are *not* cheap-to-manage and look like collateral in a blanket rationale written for newborn-screening successes | — |

### Acceptance test for candidate 1

A fixture carrying **SMN1 only** must produce a `scenario_range` with
`low != high` and `total_nmb_is_reference_case is False`. Today this
fails. Also: no payload may emit `total_nmb` without a sibling
`total_nmb_status`; the GBA/SERPINA1 low:high ratio must be ≥3,
reflecting the registered range rather than the midpoint; and
`(economic_benefit_id, analysis_arm, beneficiary)` must be
byte-identical to the canonical strings, because dedup is exact string
equality over that tuple (`econ/research/reproductive_state.py` (`REPRODUCTIVE_ARM`)) — any
re-spelling lets both claims survive and both book.

## Not established

1. Whether `reproductive_econ["total_nmb"]` reaches a **rendered**
   surface when `_sc` is empty. The payload-builder gap is real;
   whether a reader sees the unlabelled figure depends on
   `report/renderers.py`, which was not exhausted. Confirm before
   acting.
2. The ACMG Tier 3 gene list. No copy exists in this repo. The ~113
   figure is domain knowledge, not a file. Every coverage count above
   is computed against the repo's own 18 genes, which is verifiable;
   the denominator is not.

---

## FMR1 capability audit — correction of the row 2 status

The row 2 status was **READY (structure)**. It is corrected to **BLOCKED
(analytic validity)**. The correction is established from this repository's
own capability declarations, not from a literature inference, and every claim
below is checkable in the tree.

| current claim | actual implemented capability | what short-read 30x can establish | what it cannot | source | disposition |
|---|---|---|---|---|---|
| FMR1 premutation dual-arm READY (structure) | **No FMR1 call is produced.** FMR1 is enumerated in `DECLARED_UNCALLED_REPEAT_LOCI` (`interpret/sections.py`) so a reader does not assume exclusion | SNVs/indels in and near *FMR1* that a short-read caller reports normally | The CGG repeat **size**, which is what separates normal / intermediate / premutation / full mutation | `interpret/sections.py` (`DECLARED_UNCALLED_REPEAT_LOCI`) | **SPECIALIZED-ASSAY-REQUIRED** |
| — | Repeat adapter is **"DESIGNED, not wired"**; FMR1 returns **INDETERMINATE** rather than borrowing a neighboring locus's boundary | — | Any banded FMR1 interpretation at all, because no threshold rule is populated for it | `core/capability_matrix.py` (`MODALITY_CAPABILITY`) | **UNSUPPORTED** until wired |
| — | `core/repeat_calls.py` is a contract, not a caller: **"It does not call repeats. Nothing here reads a BAM."** | — | A count of any kind without an external caller | `core/repeat_calls.py` (module docstring) | **UNSUPPORTED** |
| — | `SPANNING_LIMIT` exists precisely for this: the honest reading is *"at least this long", never an exact count* — "the ordinary case for large C9orf72 and **FMR1 full mutations**" | A lower bound on a large expansion | An exact repeat count for a full mutation | `core/repeat_calls.py` (`RepeatCallStatus`) | **NARROW** to a lower bound |
| — | Full-mutation status **"involves methylation, which a repeat count alone does not measure"** | — | Full-mutation status even given a perfect repeat size | `core/repeat_calls.py` (module docstring) | **SPECIALIZED-ASSAY-REQUIRED** |
| — | AGG interposition changes transmission risk; `repeat_interruptions=None` means *not assessed*, deliberately distinct from *none found* | — | Transmission-risk refinement, so the reproductive arm's key quantity stays an interval | `core/repeat_calls.py` (`RepeatCall`) | **NARROW** |

**Why this is not merely a spanning problem.** Two of the rows above are
independent of read length. Even a validated exact CGG count would not
establish full-mutation status, because methylation is part of the definition
and a repeat count does not measure it. And the premutation arm turns on
*instability risk on transmission*, not on the carrier's own phenotype, which
AGG interposition modifies. So the gap is not "short reads are too short" —
it is that two of the three quantities the reproductive arm needs are not
repeat counts at all.

**What would change this.** A wired repeat-expansion caller (the matrix pins
ExpansionHunter v5.0.0, Apache-2.0 at that tag) plus populated FMR1 threshold
bands read from primary sources, and — for full-mutation status — a
methylation-sensitive assay, which sequencing depth alone does not provide.
Until then FMR1 SNV/indel detection is real and FMR1 repeat interpretation is
not, and the two must not be reported as one capability.

**Guard.** `tests/unit/test_repeat_call_adapter.py` asserts this row cannot be
returned to READY while FMR1 remains in `DECLARED_UNCALLED_REPEAT_LOCI`.
