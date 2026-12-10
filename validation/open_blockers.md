# Open blockers

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Evidence record**, written 2026-09-22. The code cites it as the source of a value or a rule, so its findings stand; its paths, line numbers, counts and test results describe the program as it was then. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Recorded so they survive phase boundaries. Each entry states what is wrong,
the evidence, and what would close it. Nothing here is fixed.

## LOCAL_ANCESTRY_VARIANT_ONLY_REFERENCE_BIAS

**Status:** open, not fixed. Found during the ROH investigation, deliberately
not fixed there — the two subsystems share a root cause but no code.

**Defect.** `ancestry/local.py:104`:

```python
for rsid, info in AIMS_PRIORS.items():
    if rsid not in snps_df.index:
        continue
```

An ancestry-informative marker absent from the frame is silently skipped.

**Why it matters on a variant-only callset.** A variant-only VCF records
positions where the sample differs from reference. Every AIM at which the
person is homozygous-reference is therefore absent from the frame, and is
dropped here — so the surviving AIM set is enriched for non-reference
genotypes. Ancestry is then estimated from a biased subsample of the panel.

**Why it is worse than the ROH defect it was found beside.** ROH *refuses*
this input and says so. Local ancestry proceeds and reports
`available: True`, so the output looks measured. A skipped marker and a
marker the person is reference at are indistinguishable downstream.

**Scope.** Same root cause as the ROH unavailability (a variant-only
representation cannot express homozygous-reference), but they share no
preprocessing function: ROH reads `snps_df["genotype"]` directly, ancestry
does `snps_df.index` lookups. Fixing one does not fix the other.

**What would close it.** A canonical dense-genotype evidence layer that can
return HOM_REF / HET / HOM_ALT / NO_CALL at an arbitrary locus from sequence
evidence. Ancestry would then ask that layer rather than testing frame
membership. Until such a layer exists, the honest interim behaviour is to
report the assessable AIM fraction and refuse when it is too low — which is
also not implemented.

**Related pattern, wider than ancestry.** A sweep found 10+ sites doing raw
`rsid not in snps_df.index` membership tests that bypass
`core.locus_resolution.resolve_locus`, which already distinguishes
no-call from homozygous-reference correctly. Not audited individually.

---

## ACCESSOR_LAYER_BYPASSES_THE_CALLABLE_MASK

**Status:** open. Root cause of ~15 downstream consumer defects, including the
ancestry bias recorded above. Found by the cross-consumer audit, 2026-09-22.

**Defect.** `core/locus_resolution.py` exports four entry points. Only
`resolve_locus` (:412) consults the callable mask when a locus has no row.
`allele_dose` (:940) returns `REASON_NOT_IN_CALLSET` first, and `allele_string`
(:1030) returns `None` first. Proven by execution with a mask installed over
`rs2814778` and a frame carrying no row for it:

    resolve_locus  -> mask_confident_hom_ref, genotype TT, dosage 0
    allele_string  -> None
    allele_dose    -> dose None, callable False, "locus not present"

`core/snp_registry.py:162` has the same shape: its guard sits one line ABOVE
the `resolve_locus` rescue at :176, so the rescue can never fire for a locus
with no row.

**Why this is the root cause.** Every module migrated onto the shared
accessors was fixed only for the gVCF reference-block case (row present,
genotype blank). For variant-only input (no row at all) they are unchanged.
The canonical accessor re-implements the bypass it exists to remove.

**Severity is conditional, and the condition is the input class under audit.**
`--callable-regions` defaults to None, so on a default run `resolve_locus`
also returns MISSING and the short-circuit is inert. With a mask supplied --
the repository's own designated remedy for variant-only input -- the bypass is
live. Only `analyze.py:685` consumes mask evidence: the remedy is wired to 1
of 21 consumers.

**Highest-harm consumers** (false negative claims, not degraded estimates):
`risk/carrier.py:77` (reproductive screen reports 0 carriers from 0 tested);
`pgx/core.py:908` (a `*1` allele IS a confirmed-absence claim, so asserting
normal-metabolizer status from an unassessed locus yields a dosing
recommendation).

**Measured, on public data.** Rebuilding a variant-only frame from the HG002
GIAB benchmark VCF at the carrier positions: 50 of 50 panel entries yield no
dose (`not_in_callset` 49, `allele_unresolved` 1), and `analyze_carriers`
returns `n_tested: 0, n_untested: 50, carriers: 0`.

**Precondition that blocks a clean fix.** `_carrier_position_map()` covers 30
of 48 panel rsIDs. The other 18 have no registry coordinate and are
unreachable by mask, back-fill, or any rsID-keyed service. Coordinate coverage
must close first or a genotype service silently inherits the same gap.

**Migration hazard, previously realised.** `risk/carrier.py`'s own audit block
records four entries whose REFERENCE base was recorded as pathogenic, and that
three "did exactly that the first time gVCF reference blocks were resolved" --
hom-ref counted two copies and reported AFFECTED. Six UNRESOLVED entries and
seven indel entries must be re-audited in the same change that makes them
reachable.

## MASK_CONFIDENT_HOM_REF_CONTRACT_CONTRADICTION

**Status:** open, needs a project decision rather than an engineering one.

`core/locus_resolution.py:72` defines
`_HOM_REF_STATES = (EXPLICIT_HOM_REF, REFERENCE_BLOCK_HOM_REF)`.
`MASK_CONFIDENT_HOM_REF` is absent, so `may_assert_absence` returns False for
it. Yet `analyze.py:695` promotes exactly that state to a tier-1 clinical
genotype with `evidence="confident_region"`.

A state whose own contract forbids absence claims is the basis for one. The
two resolutions point opposite ways and the choice is a clinical-safety
judgement, not a refactor:

  (a) add it to `_HOM_REF_STATES` -- consistent with the mask's purpose, but
      widens the set of loci about which the engine may assert absence;
  (b) stop `analyze.py` promoting it -- conservative, but discards the
      evidence the mask exists to supply.

Not decided here.

## ASSESS_CARRIER_CALLABILITY_IS_LOGGED_ONLY

**Status:** open. `DEFENSIBLE_VALUE_LOST_TO_WIRING`.

`pipeline.py:1655` computes `assess_carrier_callability(read_source)` and uses
the result exclusively inside `log()` f-strings. Its own docstring states that
"the reproductive arm's value scales with how many panel genes were actually
assessed", but `reproductive_econ` is computed from `carrier_result["carriers"]`
-- positives only -- and never sees the callability counts.

The BAM-based remedy for the carrier false-negative problem already exists,
already runs, and reaches no report and no economic consumer.

## TWO TESTS THAT DO NOT TEST WHAT THEY CLAIM

- `tests/unit/test_shared_allele_string_accessor.py:55` pins
  `allele_string(empty_frame, rsid) is None` but installs no mask, so
  `resolve_locus` would return MISSING anyway. It does not guard the mask case
  and would not break if the short-circuit were removed.
- `tests/unit/test_callable_region_mask.py:343`, explicitly labelled
  "Anti-vacuity", asserts only that the strings `"mask_is_safe_for_build"` and
  `"callable_regions"` appear in `pipeline.py` source text. It would pass if
  the mask branch were unreachable.

## CANDIDATE_ANCHOR_COLLISIONS_WOULD_DOUBLE_BOOK_IF_PROMOTED

**Status:** open, inert today
**Found:** 2026-09-22, during the BRCA1 185delAG identity restoration.

`risk/carrier.CARRIER_COI_CANDIDATES` (9 entries, all anchored) contains two
anchors reached by two *different* disease strings each:

| anchor | disease strings |
|---|---|
| `BreastOvarian` | `Hereditary Breast/Ovarian Cancer`; `Hereditary Breast/Ovarian/Prostate Cancer` |
| `Parkinsons` | `Gaucher Disease Type 1 / Parkinson's Risk`; `Gaucher Disease Type 2/3 / Parkinson's` |

These differ from the duplicate-rsID defect: they are genuinely distinct
diseases, not two spellings of one. They are **inert today** — production
routes through `CARRIER_COI_KEY` (40 entries, 4 anchored, zero collisions),
verified 2026-09-22 — so no live figure double-counts.

**Why it is still recorded:** promoting either pair into `CARRIER_COI_KEY`
unchanged would let one person book one anchor's benefit twice — e.g. a
carrier of both a BRCA1 and a BRCA2 founder allele claiming `BreastOvarian`
once per disease string. The economic question ("what is the incremental
value of the *second* finding for a disease already flagged?") is unanswered,
and the answer is not obviously the full value again.

**Decision needed from owner:** whether a second pathogenic allele for an
already-anchored condition contributes incremental value at all, and if so
how much. Until then these must not be promoted.

**Ratchet:** `tests/unit/test_carrier_panel_identity.py` holds
`CARRIER_COI_KEY` to *zero* collisions with no allowlist, and pins the
candidate table to exactly these two — a third fails the suite.

## BRCA1_185DELAG_PER_ALT_INTENT_UNDECLARED

**Status:** open, fails closed
**Found:** 2026-09-22, by regenerating `data/multiallelic_intent.tsv` after
restoring 185delAG.

`rs80357914` is **multiallelic**. dbSNP registers two ALTs against
`REF=CTCT`:

| ALT | event | is this 185delAG? |
|---|---|---|
| `CT` | two-base deletion | **yes** |
| `CTCTCT` | two-base duplication | no — a different variant |

The *coordinate* is verified by three independent sources (dbSNP SPDI,
GRCh38 left-alignment, the repo's own variant-identity contract). What is
**not** declared is which of the two registered ALTs the panel screens.

`tools/resolve_multiallelic_intent.py`, run offline on 2026-09-22, classes
both rows `INTENT_UNKNOWN` / `IDENTITY_PARTIAL`, basis
`indel_site_alt_strings_not_comparable`, action *"fail closed; per-ALT
evidence needed"*.

**This was caught correcting my own error.** The clinical layer was first
written `identity_verified` on the reasoning that the only stated basis for
the previous `identity_conflict` — the shared rsID — had been resolved. That
skipped the multiallelic question. The repository's own generated registry
disagreed, and the registry is right: the deletion-vs-duplication choice is
*inferable* from the variant name but is not *evidenced* per-ALT. An
inference from a name is not a ClinVar confirmation.

Now `PARTIAL`, so `identity_permits_value()` returns False and the row books
no economic value. No dollar figure moves either way — the disease string
routes to no live anchor.

**To close:** a per-ALT ClinVar VID confirming `CTCT>CT` is 185delAG. Then
`identity_verified` is earned rather than argued.

**General lesson:** resolving the stated basis for a defect flag is not the
same as establishing the positive claim the flag was withholding.

## VARIANT_ONLY_CALLSET_YIELDS_A_CONFIDENT_FALSE_NEGATIVE_F_ROH

**Status:** OPEN, live in production, measured 2026-09-22
**Severity:** high — it produces a reassuring clinical statement from nothing.

### The measurement

Same synthetic sample, 2,000 backbone positions on chr22, one planted 10 Mb
homozygous run, run through `risk.roh.detect_roh` two ways:

| input | rows | `was_assessed` | `n_runs` | `f_roh` | `context_tier` |
|---|---|---|---|---|---|
| variant-only frame | 1,333 | **True** | **0** | **0.0000** | **`none_detected`** |
| backbone-densified | 2,000 | True | 1 (9.99 Mb) | 0.0035 | — |

### Why the existing guard does not catch it

`detect_roh` refuses when `scanned_mb <= 0`, i.e. when **no** autosome
carries `min_snps` markers. That is not this case. A variant-only WGS callset
has *plenty* of rows — 1,333 here, far above `min_snps=50` — so the detector
opens windows, scans, and finds no runs.

It finds none because **a variant-only file contains only non-reference
positions by construction.** The homozygous-reference stretches that a run of
homozygosity is made of are precisely the rows such a file omits. The scan is
structurally incapable of finding a run, and then reports `none_detected`,
which downstream reads as a measured negative and feeds reproductive
counselling as "no evidence of recent parental relatedness".

So the failure is not low sensitivity. It is a **confident false negative
whose confidence comes from the file format**, and it is worse than the empty
frame the existing guard was written for, because that one at least refused.

### What closes it

`core/roh_genotypes.genotype_backbone()` (added 2026-09-22) resolves every
backbone position against evidence: a variant row is MEASURED, absence inside
a callable mask is DERIVED hom-ref, absence outside one is MISSING and enters
neither numerator nor denominator. On the data above it recovers the planted
run at 9.99 of 10.00 Mb.

**Progress.**

1. ~~`detect_roh` must refuse a frame with no homozygous-reference
   evidence.~~ **DONE 2026-09-22.** `VARIANT_ONLY_HOM_FRACTION = 0.40`, a
   *derived* threshold rather than a tuned one: under Hardy-Weinberg a
   genotyped frame is `1 - 2p(1-p) >= 0.50`, while a variant-only file --
   which drops every hom-ref site -- is `p/(2-p) <= 0.33`. Measured on this
   repository: genotyped fixtures 0.650-0.655, variant-only with a realistic
   hom-alt share 0.329, all-het 0.000, backbone-densified 0.698. The same
   variant-only frame that previously returned `none_detected` now returns
   `context_tier="unavailable"`, `reason="variant_only_callset"`, and names
   the remedy.

   **The guard is per-chromosome, not genome-wide**, and that distinction is
   load-bearing. A frame assembled from mixed sources averages out: measured
   2026-09-22, chr1 at 0.667 hom and chr7 from a variant-only merge at 0.285
   give a whole-frame 0.476, which clears a genome-wide 0.40 threshold while
   chr7 remains structurally unable to show a run. Each chromosome now earns
   its own place in the denominator, exactly as it already did for
   `min_snps`, and the result reports `scanned_autosomal_mb`,
   `denominator_complete` and `skipped_variant_only` so a shrunken
   denominator is visible rather than silent.

**Still open — this blocker does not close until:**

2. The production WGS entry point (`pipeline.py:1087`) routes through
   `genotype_backbone` rather than passing the raw frame. Today it will get
   an honest refusal rather than a false negative, which is a strict
   improvement but is not a working ROH capability.
3. Backbone shards exist for **chr22 only**, so a genome-wide F_ROH is not
   yet available. 21 autosomes remain, ~3-4 h of one-time extraction.
4. No callable mask is wired for a real WGS callset, so even with a full
   backbone every absent position would resolve MISSING and the frame would
   be refused. The mask is the evidence that licenses a hom-ref call, and
   `core/callable_regions.py` already provides the channel.

`ROH_WGS_PRODUCTION` therefore remains **NOT PASS**, but the failure mode has
changed from *silently wrong* to *honestly unavailable*.

## ANCHORED_CARRIER_DISEASES_NOT_OWNED_BY_THE_CARRIER_PATHWAY

**Status:** open, INERT today
**Found:** 2026-09-22, while checking whether unanchored carrier diseases
were an unrealised economic opportunity. They were not — the opposite.

`CARRIER_COI_KEY` anchors four diseases. `carrier_clinical.CLINICAL_CONTEXTS`
separately declares which pathway OWNS each disease, and ownership is the
mechanism that stops two sections pricing one genotype. They disagree:

| disease | anchor | owner |
|---|---|---|
| Hereditary Hemochromatosis (HH, type 1) | `IronOverload` | `CARRIER` ✓ |
| Celiac Disease Susceptibility | `Celiac` | `GUT` |
| Broad Autoimmunity Susceptibility | `Autoimmune` | `IMMUNOGENETICS` |
| Hereditary Breast/Colon/Prostate/Kidney Cancer Susceptibility | `Pathogenic` | `NONE` |

**No money moves today.** A synthetic carrier for all three was run through
`analyze_health_economics`: zero booked value, because the carrier economics
refuse them for other reasons. This is a LATENT double-count.

**Why it is worth recording anyway.** The anchors look active. Any future
change that lets anchored carrier rows book — which is a plausible,
well-intentioned change — would price three genotypes twice, once in the
carrier section and once in the section that owns them, with nothing in the
diff to show it.

**Ratchet:** `tests/unit/test_carrier_anchor_ownership.py` allowlists exactly
these three, fails on a fourth, and asserts the three still book nothing. If
a resolved mismatch is left in the allowlist, a further test fails — a stale
exemption hides the next real one.

**Decision needed:** either drop the anchors for diseases another pathway
owns, or move ownership to `CARRIER`. Both are one-line changes; which is
right depends on where the value belongs, which is a project call.

### A correction to my own reasoning

I initially read "36 of 40 carrier diseases have no economic anchor" as a
large unrealised opportunity and was about to promote Familial
Hypercholesterolemia → `CAD` and Lynch Syndrome → `Colorectal`, both of
which have anchors sitting unused and are textbook actionable conditions.
Both are owned by `CLINICAL_VARIANTS`. Promoting them would have **created**
the exact double-count described above rather than unlocking value. The
absent anchors are the architecture working.

## VALIDATION_HARNESS_REIMPLEMENTS_MARKER_PROVENANCE

**Status:** open, VALIDATION-ONLY (not production-reachable)
**Found:** 2026-09-23, during the single-ingest-boundary census.

`tools/bloodwork_from_pdf.py` was a second production PDF parser and is now
an adapter over `core.bloodwork_ingest`. One duplicate remains, on the
validation side:

`validation/real_data_parity.py::_markers` reads a PDF through
`extract_pdf_lab_tables`, resolves labels with its own `resolve_marker`, and
constructs every `MarkerValue` with **`provenance=Provenance.MEASURED`
hardcoded**. A document declaring `SYNTHETIC_TEST_INPUT` would be recorded
as measured there.

**Why it is not urgent:** `validation/` is excluded from the production
import boundary by the repository's own classification, and nothing in a
user-facing run reaches it. No reported figure is affected.

**Why it is still wrong:** a parity harness that re-implements the semantics
it is meant to be checking cannot detect a divergence in them — it would
agree with itself. That is the same failure that let the
`lymphocytes`/`lymphocyte_pct` split survive, discovered only when the two
parsers happened to be compared by hand.

**To close:** have `_markers` call `core.bloodwork_ingest.ingest_bloodwork`
and compare its output, rather than building markers itself.

## BLOODWORK_TEXT_INGEST_LACKS_A_WHITESPACE_LAYOUT

**Status:** open, gap is visible (rows counted in `unresolved`)
**Found:** 2026-09-23, porting invariants off the retired second PDF parser.

`core/bloodwork_ingest._markers_from_pages` documented **three** text
layouts and implements **two**: label and value on separate lines, and
`label = value unit`. The third — label and value on one line separated by
whitespace — has no matcher. `"Albumin   5.1 g/dL"` is not read.

The claim survived because nothing tested it. It was found by aiming the
retired parser's invariants at the boundary that inherited them.

**Not fixed here, deliberately.** A whitespace matcher is easy to write and
easy to get wrong: every prose line containing a number becomes a candidate
measurement, and this boundary exists so that an unread marker never
presents as a measured one. A false positive there is worse than the gap.
Closing it needs the false-positive analysis, not a regex.

**Meanwhile:** unreadable rows increment `unresolved`, so the gap is visible.
`tests/unit/test_bloodwork_label_invariants.py` pins it as a gap — if it
starts working, that test fails and forces a deliberate update.

## HLA_ECONOMICS_BOOKS_PER_EVENT_VALUES_AS_PER_CARRIER

**Status:** CLOSED 2026-09-23. **Determination:** HLA_EVENT_VALUE_MISAPPLIED =
PARTIALLY_CONFIRMED. Full evidence table: `validation/hla_source_audit.md`.

- **Confirmed.** The rows booked an unconditional per-carrier value.
- **Confirmed.** No citation states the figures, and two of the cited
  analyses do not exist.
- **Inferred, not confirmed.** That the figures are per-event SJS/TEN
  consequences.

The three rows are now ACTIONABLE_BUT_UNVALUED: value `None`, typed state,
missing inputs named. That removed $53,698,000 of modeled payer savings from a
synthetic three-carrier profile. The personal headline was already $0.

## HLA_ACTIONABLE_ROWS_UNVALUED

```
pathway = HLA-B*58:01/allopurinol; HLA-A*31:01/carbamazepine; HLA-B*15:02/carbamazepine
parameter = per-carrier expected value (outcome_value, qaly_gain, cost)
current production use = none; rows are ACTIONABLE_BUT_UNVALUED (value None, econ_missing_parameter)
why current interpretation is uncertain = the published analyses are ICERs per patient tested or initiating, stratified by ancestry; none states a per-carrier value
source checked = PMIDs 27916277, 25047754, 29272508, 21790926 (B*58:01); 26046144 (A*31:01); 31158306, 21428768 (B*15:02)
exact missing fact = P(drug started over the horizon) for an unselected person; P(reaction | carrier, started) by ancestry; reaction event cost in USD with a price year; QALY loss per event; incremental cost of the alternative drug
what evidence would resolve it = the full-text model inputs of Jutkowitz 2017 and Choi 2019 (event risk by ancestry, event costs, utilities), plus a sourced exposure probability; and an ancestry stratum wired into _hla_findings
current safe production state = visible with its clinical action, not bookable, not headline-eligible, value None
```

## HLA_STRATUM_GATE_NOT_ENFORCEABLE

```
pathway = all HLA_ECONOMICS rows
parameter = ancestry stratum
current production use = none; econ/producer_attribution.py declares every HLA row not chargeable without a stratum, and scope_enforceability() reports _hla_findings receives only hla_result
why current interpretation is uncertain = n/a; the gap is structural
source checked = econ/producer_attribution.py, econ/health_economics.py
exact missing fact = the person's ancestry, passed to _hla_findings
what evidence would resolve it = wiring the ancestry result into analyze_health_economics -> _hla_findings
current safe production state = moot while the rows carry no value; tests/unit/test_hla_actionable_unvalued.py fails if a value is restored before the gate is enforceable
```

## HLA_B5701_ABACAVIR_PARAMETERS_UNSOURCED

```
pathway = HLA-B*57:01/abacavir (PGX_ECONOMICS and value_of_information.PGX_CEA)
parameter = p_rx 0.02; p_adr 0.55; adr_cost 20,000 USD; VOI qaly 0.30
current production use = curated path shows $209 and 0.0013 QALY per carrier as UNRESOLVED (visible, not bookable); VOI refuses PARAMETERS_UNSOURCED
why current interpretation is uncertain = p_rx is a model default (exposure_semantics: general-population abacavir exposure NOT_FOUND); p_adr 0.55 does not match PREDICT-1's 47.9% PPV for immunologically confirmed reactions; adr_cost carries no source; PGX_CEA still carries qaly 0.30 and the inverted "cost-saving" citation that PGX_ECONOMICS corrected to 0.123 and "cost-effective conditionally"
source checked = Schackman 2008 (PMID 18784465), PREDICT-1 PPV as recorded in econ/external_cea.py
exact missing fact = a sourced exposure probability; a sourced reaction event cost with a price year
what evidence would resolve it = a published abacavir-use share for the relevant population, and a costed hypersensitivity event
current safe production state = visible, not bookable. PGX_CEA was deliberately not edited: pgx_cea_resolution declares its provenance, so correcting the QALY would not unlock it, but the table should be reconciled when its sourcing is done
```

## ZERO_WRITTEN_FOR_UNVALUED_ROWS

```
pathway = several refusal routes in econ/health_economics.py
parameter = outcome_value, qaly_gain
current production use = the source-genre-mismatch, signal-only, eligibility-refused, not-valued-by-policy, no-declared-anchor, hypothetical and reproductive-planning routes write 0 / 0.0 over the refused value. Carrier rows that the producer emits with None are coerced to 0 by the eligibility-refused branch. Payload FindingEconomics float fields default to 0.0 for unvalued rows, and the cohort dicts keep numeric 0 fields when nothing is valued
why current interpretation is uncertain = n/a; 0 claims a modeled zero where the state is "not valued"
source checked = econ/health_economics.py registry-basis loop; report/payload.py
exact missing fact = none; a code change
what evidence would resolve it = the zero-semantics step of the long-haul brief (UNVALUED_RENDERED_AS_ZERO = 0)
current safe production state = those rows are refused by economic_refusal and never booked; the risk is display and payload semantics, not the headline
```

## PGX_TREE_SILENT_PARAMETER_DEFAULTS

```
pathway = every PGX_ECONOMICS row
parameter = p_rx, p_adr, rrr, adr_cost
current production use = _pgx_findings reads econ.get("p_rx", 0.10), ("p_adr", 0.15), ("rrr", 0.50), ("adr_cost", 10_000); a row missing a key is priced off an invented default
why current interpretation is uncertain = every current row declares all four, so the defaults are latent, not live
source checked = econ/health_economics.py::_pgx_findings
exact missing fact = none; a code change
what evidence would resolve it = the probability-chain audit (§57): refuse a row with a missing tree parameter instead of defaulting it
current safe production state = latent
```

## EXTERNAL_CEA_KEYED_BY_DRUG_NOT_DECISION

```
pathway = econ/external_cea.py, econ/monetization.py
parameter = ExternalCEA.pathway
current production use = the pathway is a drug name, so HLA-A*31:01 and HLA-B*15:02 evaluations share "carbamazepine". monetization.evaluate() now combines evaluations of one pathway fail-closed instead of letting the second overwrite the first
why current interpretation is uncertain = one drug can carry two allele decisions with different populations
source checked = econ/external_cea.py, econ/monetization.py, econ/health_economics.py::_registered_comparator
exact missing fact = none; a registry-keying decision
what evidence would resolve it = keying evaluations on the decision (allele + drug) when a consumer needs the distinction; today no HLA allele maps to a pathway, so no comparator lookup is affected
current safe production state = safe: both carbamazepine evaluations fail COMPONENTS_PRESENT
```

## PERSONAL_SHEET_SURVIVORS_REST_ON_UNSOURCED_CONSTANTS

```
pathway = prediabetes -> intensive lifestyle (DPP); biological age (measured, older)
parameter = _PREDIAB_PROGRESSION_10YR 0.35, _T2D_COST 85,000, _T2D_QALY 2.0, _DPP_COST_10YR 3,000, _DPP_RRR 0.58; biological age: 15 remaining QALYs, 40,000 USD multiplier, full reversibility
current production use = the only two items left in total_net after the second-path collapse (validation/personal_second_path_collapse.md)
why current interpretation is uncertain = none of these constants carries a source; _DPP_RRR 0.58 is the 2.8-year DPP trial effect (PMID 11832527) applied over a 10-year window, where the 10-year DPPOS effect is 34% (PMID 19878986)
source checked = PMIDs 11832527, 19878986
exact missing fact = a sourced 10-year progression probability for this glucose band; a sourced lifetime T2D cost with a price year; a sourced QALY loss; for biological age, any evidence that the excess risk is reversible and at what cost
what evidence would resolve it = registry parameters with PMIDs for each constant
current safe production state = visible, qualified ASSUMPTION/UNRESOLVED on the canonical surface, never headline-eligible
```

## UPSTREAM_ROWS_WITHOUT_CANONICAL_IDENTITY

```
pathway = compound interactions, expanded PGS, Mendelian randomization, PheWAS (upstream producers)
parameter = economic_pathway_id / canonical_benefit_id
current production use = these producers pass no identity components to _econ_record, so their ids are legacy slugs of the display text
why current interpretation is uncertain = n/a; a structural gap
source checked = econ/health_economics.py producers
exact missing fact = none; each producer needs kind/gene/condition components
what evidence would resolve it = passing identity components, as the HLA, carrier and APOE producers do
current safe production state = not booked; counted by identity_assertion_coverage
```

## CROSS_ITEM_TOTALS_UNWIRED_FROM_THE_PERSONAL_SHEET

```
pathway = personal sheet (economic_analysis.html)
parameter = cost-consequence table; adherence counterfactual total; "Modeled 10-yr net value" card
current production use = removed from the sheet; the per-item table remains, each row with its state. build_cost_consequence_analysis and _render_cca_html are retained and tested but no longer rendered
why current interpretation is uncertain = n/a; every row of those blocks was a total across unqualified items, which §33 forbids
source checked = econ/health_economics.py::render_economic_analysis_html
exact missing fact = none; a canonical cost-consequence representation would be needed to bring it back
what evidence would resolve it = qualified items to total, or a CCA built from canonical results with states
current safe production state = items shown individually with states; no cross-item total printed; the payload withholds every personal-sheet total and ratio with `totals_withheld_reason`, and the run log prints none
```

## UNKEYED_WELLNESS_ROWS_IN_THE_CANONICAL_LEDGER

```
pathway = wellness trait rows (e.g. vitamin D synthesis)
parameter = benefit_id
current production use = refused rows with an empty benefit id; visible in the ledger as "—"
why current interpretation is uncertain = n/a; the wellness producer passes no gene, so no provisional key is formed
source checked = econ/qualified_surface.py::from_pgx_rows, econ/health_economics.py::_wellness_findings
exact missing fact = none; a canonical wellness benefit id
what evidence would resolve it = keying wellness rows on their trait category
current safe production state = refused, value None, never booked
```

## FLAT_PER_CARRIER_CONSTANTS_LABELED_AS_EXPECTED_VALUES

```
pathway = expanded PGS panels without a condition anchor (IBD, RA, depression, obesity, asthma); MTHFR 677TT and 1298CC; HbS trait; Mendelian-randomization rows
parameter = outcome_value / qaly_gain in the curated tables
current production use = visible as EXPECTED_COST_OFFSET, UNRESOLVED, never bookable or additive (validation/large_value_audit.md)
why current interpretation is uncertain = each is a flat constant applied to every carrier of a common state, with no exposure probability or effect size; the canonical label describes an exposure-weighted expectation it is not
source checked = none yet for these rows; the same class was adjudicated for HLA, NAT2, PON1, GSTT1, IL28B, exercise response and chronotype
exact missing fact = for each row: whether its cited source estimates the intervention it prices, and in what estimand
what evidence would resolve it = the per-row source audit applied to HLA and NAT2: resolve the citation, read the estimand, refuse or restructure
current safe production state = polygenic panels, MTHFR 677TT/1298CC, MR rows and HbS refused at their producers (2026-09-23); DRD2, BDNF and G6PD flat constants remain visible, UNRESOLVED and never booked; the cohort projection now counts qualified credited rows only, so no flat constant reaches it
```

## DRD2_BDNF_G6PD_FLAT_CONSTANTS_UNADJUDICATED

```
pathway = addiction (DRD2 rs1800497 TT), neurochemistry (BDNF rs6265 TT), G6PD carrier
parameter = outcome_value in the curated tables ($18,000, $10,000, $20,000 per carrier)
current production use = visible as UNRESOLVED canonical rows, never bookable; excluded from the cohort projection, which counts qualified rows only
why current interpretation is uncertain = each is a flat constant applied to every carrier, with no exposure probability or effect size
source checked = none yet; the per-row source audit applied to MTHFR, HLA and NAT2 has not been run on these rows
exact missing fact = whether each cited source estimates the action it prices
what evidence would resolve it = the per-row source audit: resolve the citation, read the estimand, refuse or restructure
current safe production state = visible with its state, not bookable, not headline-eligible, not in any cohort figure
```

## UNREACHABLE_FLAT_TABLES_WITHOUT_A_PRODUCER_GUARD

```
pathway = UROLOGIC (category names do not match the producer), PheWAS (three disjoint tier vocabularies)
parameter = flat per-carrier outcome values (e.g. Testicular $25,000 / 0.80 QALY)
current production use = none; no production result reaches either table
why current interpretation is uncertain = n/a; each is one alias away from pricing a flat constant
source checked = econ/health_economics.py category and tier filters; risk/phewas.py tier labels
exact missing fact = none; a producer-level refusal or source audit before any alias is added
what evidence would resolve it = the same producer-level guard installed for the expanded PGS and MR rows
current safe production state = UNREACHABLE_CURRENTLY
```

## COST_OF_INACTION_BLOCK_UNREACHABLE

```
pathway = main report "Cost of inaction" block
parameter = pooled_economics["findings"]
current production use = none; no producer writes the key, so the block never renders
why current interpretation is uncertain = n/a
source checked = econ/value_of_information.py pooled block keys; report/renderers.py
exact missing fact = none
what evidence would resolve it = a producer for per-finding loss framing, gated per finding on its own qualification
current safe production state = UNREACHABLE_CURRENTLY; also gated on a qualified pooled result (tests/unit/test_every_economic_surface_is_triggered.py)
```

## STRUCTURAL_LIFE_YEARS_NOT_GENOME_ATTRIBUTABLE

```
pathway = benefit:pooled:incremental_life_years
parameter = ΔLY 0.3218 from econ/markov.py
current production use = visible, UNRESOLVED, not bookable, with the legacy caveat
why current interpretation is uncertain = the structural cross-check's inputs are age and willingness to pay only; the same 0.3218 appears for every genome
source checked = econ/markov.py markov_cost_effectiveness; LEGACY_LY_CAVEAT
exact missing fact = a genome-attributable mortality effect and registered mortality constants
what evidence would resolve it = the canonical run_markov against the vendored life table, driven by qualified findings
current safe production state = visible with its caveat; qualified ΔLY is NOT AVAILABLE
```

## VOI_DERIVED_PAYLOAD_BLOCKS_CARRY_FIGURES_WITHOUT_STATE

```
pathway = value-of-information framings in the payload JSON
parameter = real_option, risk_adjusted, utility, behavioral, welfare, information_economics
current production use = computed from the ex-post VOI and carried in the payload; no artifact renders them while the VOI is not established
why current interpretation is uncertain = with nothing priced they restate the test cost against nothing
source checked = econ/value_of_information.py; report/renderers.py build_voi_html (gated on voi_state)
exact missing fact = none; a per-block state, or computing them only once the VOI is established
what evidence would resolve it = gate the producers on voi_state as the renderers already are
current safe production state = not rendered; present in the machine-readable payload only
```

## POOLED_INTERNALS_READ_ZERO_WITHOUT_A_POOL

```
pathway = payload corrections block and observed WGS-only value
parameter = corrections.* (naive/pooled/efficacy cost averted) and testing_decision.observed_wgs_only_value
current production use = 0.0 in the payload when no finding enters the pool; the reference case and uncertainty carry None and `available` False
why current interpretation is uncertain = a zero here means "nothing to correct", which a machine reader can take for a measured zero
source checked = report/payload.py build_report_payload
exact missing fact = none
what evidence would resolve it = None with the pool's unavailable_reason, as the reference case already does
current safe production state = not rendered as a result: findings-first page 5 states that no pooled result exists, and the WGS-only line explains its zero
```

