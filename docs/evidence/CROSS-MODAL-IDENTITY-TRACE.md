# Cross-modal identity trace — Blocker 3

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Status: **EVIDENCE COMPLETE, REPAIR NOT STARTED.** Preserved here because
the trace cost a full forensic pass and its conclusions are not
reconstructible from the code without repeating it. Every line number
below was verified against the production tree with
`.claude/worktrees/` excluded. Where this repository's own docs
disagree, §7 records the disagreement and the source wins.

Reachability method: AST import BFS from `cli` over all `.py` excluding
`.claude/worktrees/`, `tests/`, `tools/`, `benchmarks/`, `scripts/`,
`build/` → 161 modules. Because `ast.walk` counts a function-local
import as a module edge, every verdict was re-checked at **function**
level: a function-local import counts only if its enclosing function
has a traced caller. That distinction changes the headline answer for
`econ/cross_modal.py`.

Entry chain: `pyproject.toml [project.scripts]` → `cli.py:326`
`analyze.main` → `analyze.py:1942 main` → `analyze.py:1951-1952`
`from pipeline import run_pipeline; rc = run_pipeline(args)` →
`pipeline.py:429 run_pipeline`.

---

## 1. The finding that reframes the blocker

**The canonical observation layer exists as a type and is never
populated on the CLI path.**

`core/genomic_finding.py:277 ResolvedGenomicFinding` is the intended
layer — `finding_id` (:284), `modality: Modality` (:285, enum :36-53,
10 members), `identity_status` (:290), `evidence_status` (:291),
`clinical_contexts: tuple` (:292 — a tuple precisely so one event can
carry several meanings), `provenance: Provenance` (:293, class :266).
Its docstring (:25-28) states the purpose: the interface the one
economic engine consumes, which is what lets a BRCA1 SNV and a BRCA1
exon deletion arrive at the same clinical pathway and therefore the
same single benefit.

Two structural facts defeat that purpose:

1. `modality` is a **field on the object**, so identity is
   modality-*tagged*, not modality-independent.
2. There is **no merge or equivalence operation** anywhere on it — no
   `merge`, no `same_observation`, no derived key that omits
   `modality`. The nearest thing is `superseded_by` (:298), set within
   one modality by `risk/carrier_clinical.py:1481`.

Seven construction sites exist in production files. **None is reachable
from `cli`:** `core/hla_state.py:382`, `pgx/state.py:308`,
`core/finding_adapters.py:70,110`, `core/modality_resolvers.py:116,
210, 307, 372`, `core/sv_identity.py:402`,
`econ/pgx_medication_context.py:110`.

What the production path carries instead: **plain dicts, per producer**,
with three different spellings of a canonical key, enumerated by
`interpret/candidates.py:87-89` — `canonical_variant_id`
(`risk/carrier.py:795, 813`), `canonical_key` (`core/cftr_panel.py`),
`canonical_id`.

`core/variant_identity.py:149 VariantIdentity` is the correct primary
key — `normalized_variant_key` (:207) = `(assembly, chrom, pos, ref,
alt)`, with `rsid` explicitly demoted to annotation (:152-155, :176).
It is **constructed nowhere outside
`tests/unit/test_variant_identity_contract.py`**. Both
`core.variant_identity` and `core.identity_verify` are unreachable from
`cli`.

---

## 2. Input modalities, and the absence of detectors for most of them

Only **two** detection functions exist, plus one stamp:

| Function | File:line | Basis |
|---|---|---|
| `looks_like_vcf(path)` | `core/genome_input.py:64` | extension, else sniff `##fileformat=VCF` / `#CHROM` in first 5 lines |
| `looks_like_bam(path)` | `core/reads.py:106` | magic bytes: `CRAM`, or BGZF + `BAM\x01` |
| `stamp_from_path(df, path)` | `core/assay.py:94` | wraps `looks_like_vcf`; `WGS` if true else `ARRAY` (`core/assay.py:98`) |

- **No gVCF / exome / variant-only detector.** `looks_like_vcf` returns
  one boolean for 30x WGS, gVCF, exome and a variant-only truth set.
  gVCF semantics are handled inline inside `enrich_and_profile_vcf` by
  testing `alt in (".","","<*>","<NON_REF>")` and `END=`
  (`core/genome_input.py:627-643, 658`), never by a named detector.
- **No array/chip detector.** Chip is the `else` branch of
  `looks_like_vcf` (`core/assay.py:98`).
- `core/assay.py:30-37` collapses everything to 3 values; `normalize`
  (:75-82) folds `vcf`, `gvcf`, `wes`, `exome`, `genome`, `sequencing`
  → `WGS`.
- **No "combined"/"multi-source" mode exists.** Downstream, every
  modality distinction collapses to a 2-value string at
  `pipeline.py:1512`, `:1720`, `:2090`
  (`"wgs" if looks_like_vcf(...) else "chip"`).

Detection is re-derived **12 times** in `pipeline.py`, each with its own
locally-scoped import, with no stamped modality variable threaded
through `run_pipeline`: `:498 :518 :632 :675 :695 :834 :931 :1341 :1360
:1512 :1720 :2090`, plus `analyze.py:508`.

Four genotype origins share one frame: `"chip"`
(`core/provenance.py:39,61`), `"imputed"`/`"imp_high_r2"`/`"imp_low_r2"`
(`core/imputation.py:261,315,378,388`, `core/provenance.py:65-94`),
`"wgs"` (`core/genome_input.py:766`), `"wgs_refblock"` (:695),
`"wgs_unreconciled"` (:803, :814). Imputation is a fourth origin not
called a modality anywhere.

BAM/CRAM (`cli.py:78 --bam`) **produces zero findings**: the only
consumers are `substitution_value(has_reads=...)` (`pipeline.py:1517`)
and `assess_carrier_callability` (`pipeline.py:1534`), whose output is
only logged (`:1538-1545`). The alignment therefore cannot currently
duplicate anything.

---

## 3. The live duplication path

### BRCA1 185delAG — documented in-repo, dormant only on chip

`risk/carrier_clinical.py:1062-1066`, inside
`ClinicalContext("ctx:BRCA1-185delAG", ...)` at :1051, states that the
double count is real but dormant because `deduplicate_by_target` takes
`pool_hint` before text extraction, so a carrier record hinting
`reproductive:<disease>` and a clinical-variant record hinting `BRCA1`
land in different pools — and that it has never shipped a wrong number
only because chip data cannot call the indel.

**The dormancy condition fails on a VCF.** Curated indels *are*
recovered from a VCF by reference-aware back-fill:
`core/genome_input.py:376 _registry_indel_index`, `:302
_carrier_canonical_targets`, `:361 _carrier_position_index` (built at
:598-604), with the log line at :860-864 confirming it. So on
`dna-analyze sample.vcf.gz` the carrier panel can call the indel and the
documented double count becomes live.

Exact key divergence:

- carrier route: `risk/carrier.py:819` → `risk/carrier_clinical.py:1666`
  `f"benefit:{finding.context_id}:{finding.clinical_state.value}"` →
  `benefit:ctx:BRCA1-185delAG:carrier`
- ClinVar-VCF route: `econ/health_economics.py:2214` declares **no**
  `canonical_benefit_id`; the dedup loop auto-assigns one at
  `econ/health_economics.py:3256-3260`:
  `bid = f"benefit:monogenic:{str(f['gene']).lower()}"` →
  `benefit:monogenic:brca1`

The two keys never collide, so `econ/health_economics.py:3305
if key in seen_conditions:` never fires and both rows reach
`findings_with_economics` (:3330). Both producers are concatenated
unconditionally (`:3181`, `:3188`).

Ownership was measured, not assumed — `risk/carrier_clinical.py:571-573`
— and five contexts carry `O.CLINICAL_VARIANTS` (:1053, 1069, 1077,
1086, 1103). `risk/clinical_variants.py` contains **no** cross-check
against the carrier panel or `tier1_results`.

### HLA-B*57:01 — two routes, two rsIDs, one decision

`risk/carrier.py:266-286` carries it as a small-variant carrier row on
`rs763035`; `pgx/hla.py:83` uses `rs2395029`.
`core/hla_state.py:233-237` records that both are proxies for one allele
and must resolve to ONE benefit. `interpret/ownership.py:3-8` records
that two different finding ids for one clinical decision — do not
prescribe abacavir — meant an ownership check comparing finding ids
could never fire. `interpret/candidates.py:41-46` adds that `rs763035`
is not a tag for that allele at all (~1 Mb from HLA-B). Both reach
economics as separate producers (`econ/health_economics.py:3180`,
`:3181`); the fix at `interpret/ownership.py` is flag-gated and never
reaches economics.

### Per-source append, three sites

1. `econ/health_economics.py:3175-3195` — 21 consecutive
   `econ_findings += _<producer>_findings(...)`. No producer knows what
   any other produced.
2. `interpret/candidates.py:956-958` — per-producer extraction over
   `EXTRACTORS` (:897-907, 7 producers).
3. `econ/value_of_information.py:1795-1801` — splits one finding list
   into two **arms** by the per-row `wgs_only` flag and prices both;
   `:1829-1834` feeds `n_wgs_only_findings` into `econ/decision.py:550`.
   `wgs_only` is **hardcoded per catalog entry**
   (`econ/value_of_information.py:278, 352, 410, 508, 544, 585`), not
   derived from the input file.

### Merges keyed on a display label or an rsID

1. `econ/health_economics.py:3256`
   `key = bid or ("display:" + f["finding"].lower().split("—")[0].strip())`
   — the file's own comment (:3216-3231) calls this the only dedup that
   runs in a report build and the weakest of the six in the repository,
   and names the display-string fallback as the mechanism
   `econ/cross_modal.py` records costing $1,560. Uses are counted
   (:3277-3283) and surfaced as `"dedup_keyed_on_display_string"`
   (:3337) — reported, not prevented.
2. `econ/engine.py:441 deduplicate_by_target` — target is `pool_hint`
   or a gene symbol **scraped from the display string** (:474-476;
   `_extract_target` :406, `DEFAULT_GENE_VOCABULARY` :382). It does
   **not suppress**: `:485 keep = (pen ** rank) if shared else 1.0`, so
   a duplicate still contributes a fraction of a second benefit.
   REACHABLE.
3. `report/payload.py:952-960` and `:1076-1085` — merges on a
   lowercased display name, self-described at :944-951 as explicitly a
   migration measure, not an identity scheme.
4. Two fallbacks that **mint** a pathway id from display text:
   `report/payload.py:835`, `:973`; same shape at
   `econ/identity.py:147-156 legacy_pathway_id` →
   `econ/health_economics.py:923-926` (`pathway_id_is_legacy=True`).
5. `econ/health_economics.py:2708 coi_key_for_finding` routes a finding
   to a cost-of-illness anchor by substring-scanning the display string
   (:2715-2719). `:3385-3392` records that this is how a reasoned
   policy refusal got repriced to $3,900 on the words "cystic
   fibrosis".

rsID-keyed merge at `core/genome_input.py:668` is asymmetric in both
directions, both documented in-repo: two *different* variants sharing
one rsID collapse (rs80357906 = BRCA1 185delAG **and** 5382insC,
`risk/carrier_clinical.py:420, 432`; `core/variant_identity.py:6-10`),
while one variant written with two rsIDs gets two rows (F508del as
rs113993960 + rs121909001, `interpret/candidates.py:152-162`).

---

## 4. Where the dedup would have to live

**There is no single chokepoint. There are two at the finding layer,
their input sets are disjoint, and neither is upstream of the other.**

- **Chokepoint 1 — `interpret/candidates.py:935 extract_all(**results)`.**
  Inputs today: 6 kwargs from `pipeline.py:1843-1849`. Already runs a
  cross-route action dedup at :986. **Cannot see the VCF-native
  routes** — `clinical_variants_result` and `novel_variants_result` are
  absent from its signature and its call site. Output feeds
  interpretation and the narrative only; nothing in `econ/` reads it.
- **Chokepoint 2 — `econ/health_economics.py:3149
  analyze_health_economics(...)`.** Inputs today: `tier1_summary`,
  `snps_df`, plus 18 producer dicts (`pipeline.py:1676-1695`),
  including `clinical_variants_result`. Its
  `findings_with_economics` (:3330) is what every economic artifact
  reads. Does **not** receive `novel_variants_result`.
- **Upstream of both — `core/genome_input.py:540
  enrich_and_profile_vcf`**, called once at `pipeline.py:677`. The only
  place array-derived and VCF-derived *rows* physically merge, and its
  rsID-membership guard (:668) is the only structural
  anti-duplication in the run. It sees **genotypes, not findings**, so
  it cannot express "one clinical benefit, two routes".

The only scope holding everything simultaneously is the local variable
scope of `pipeline.py:429 run_pipeline` — producer locals assigned
across :793-1450, consumed at :1676 and :1843. That is not a function
with a signature anything can inherit from.

**This is the finding that sets the repair shape:** a canonical
observation identity does not exist, and the two candidate homes for it
each lack half the inputs. Blocker 3 cannot be closed by adding a guard
at either chokepoint.

---

## 5. Provenance — nothing records "both modalities supported this"

Per-observation, reachable: **one field**, `snps_df["source"]`, and it
is **overwritten, not accumulated** — a locus already present is
skipped by the back-fill (`core/genome_input.py:668`), so the frame can
never say "chip and VCF both saw this."

Per-finding, reachable: `detection_route` is set by **two** of 21
producers (`econ/health_economics.py:1383`, `:1881`).
`econ/health_economics.py:3311-3316` `duplicate_routes_collapsed` is the
one place today that preserves "another route also claimed this" — and
it only fires when the dedup key collides, which per §3 is almost never
across modalities.

Declared fields a merge could use, **all on unreachable paths**:
`econ/cross_modal.py:44-53` (`modality`, `detection_route`,
`supporting_findings`, `suppressed_as_duplicate_of`;
`deduplicate_benefits` accumulates losers' ids into the winner at
:120-123 and emits a `collisions` record naming both modalities at
:136-147 — exactly the structure required, never constructed in
production); `econ/gateway.py:192, 206, 276, 296`;
`core/genomic_finding.py:266 Provenance` + `:285 modality`;
`econ/value_ledger.py:124 "sources"`; `core/hla_state.py:207-208
typing_method` + `tag_rsids` (both B*57:01 tags listed at :229 —
precisely the data a merge would need).

No `evidence_sources` or `supported_by` field exists anywhere.

---

## 6. Guards, by reachability

### Unreachable from `cli`

1. **`econ/cross_modal.py` — the module has no production importer.**
   `deduplicate_benefits` (:101), `BenefitClaim` (:34), `dedup_key`
   (:64), `audit_arm_separation` (:151). Constructed only in
   `tests/unit/test_whole_genome_modalities.py` and
   `tests/unit/test_benefit_identity.py:132`. The only production
   import is `econ/gateway.py:760 from econ.cross_modal import
   _IDENTITY_RANK`, inside the body of `resolve_all` (:739), whose only
   non-test caller is `econ/cohort_pilot.py:155` — and
   `econ.cohort_pilot` has no importer on the CLI path.
2. `econ/gateway.py:325 resolve_economic_pathway` — the declared single
   eligibility gate (:333 "One order, every modality, no exceptions").
3. `econ/gateway.py:739 resolve_all` — the claim-set threading
   (:771-773).
4. `econ/gateway.py:778 _sum_over_distinct_benefits` (:781-786).
5. `econ/value_mechanism.py:271 resolve_overlaps` (:281).
6. `econ/value_ledger.py:134 ValueLedger` — reached only via
   `econ/report_payload.py:108-111` inside `build_payload` (:77), which
   has no production caller. **The sharpest trap in the trace:**
   `pipeline.py:2076` imports `build_report_payload` from
   **`report/payload.py`** (:716) — a different module.
7. `econ/benefit_identity.py:184 assert_consistent` — both call sites
   are in `__post_init__` of objects never constructed in production.
   **Zero reachable callers.**
8. `core/variant_identity.py:149` + `core/identity_verify.py`.
9. `core/sv_identity.py:384-417`, `core/finding_adapters.py:69-129`,
   `core/modality_resolvers.py`, `core/repeat_calls.py`.
10. **`econ/portfolio_closure.py:719-720`** — the string asserting
    `"CROSS-MODAL DEDUP UNREACHABLE (severe)"`. Its only production
    importer is `econ/numeric_coverage.py:41, 230`, whose importers are
    `tools/` and tests. **The audit that reports the unreachability is
    itself unreachable.**
11. `econ/double_counting.py:647 assert_unique_credit` /
    `:636 DuplicateEconomicCredit` — appears nowhere outside its own
    def and tests. Distinct from `aggregate_results`, which **is**
    reachable.
12. Also unreachable: `econ/eligibility_surfaces.py`,
    `econ/attribution_v2.py`, `econ/dual_run.py`,
    `econ/reproductive_state.py`, `econ/expression_state.py`,
    `econ/cohort_pilot.py`, `econ/pgx_medication_context.py`,
    `core/allele_audit.py`, `core/benchmarks.py`,
    `pgx/state.py:338 resolve_pgx_value`.

### Reachable from `cli`

13. **`econ/health_economics.py:3216-3320`** — the dedup loop. Keys on
    `canonical_benefit_id` **alone** — no arm, no beneficiary, no
    mechanism — with the display-string fallback at :3256.
14. **`econ/engine.py:441 deduplicate_by_target`** — reached via
    `pipeline.py:2055 analyze_personal_economics` →
    `econ/health_economics.py:4358`, and at `:2841` inside
    `_corrected_cohort_items` (:2722). **Down-weights rather than
    suppressing.**
15. **`econ/double_counting.py:1046 aggregate_results` → `:819
    aggregate_credits`** — reachable via `pipeline.py:2083
    build_report_payload` → `report/payload.py:1262` →
    `econ/qualified_surface.py:727, 739`, and via
    `report/renderers.py:7252`. This **is** action-keyed and
    modality-independent. Two limits: `credit_records_from_results`
    (:1026) **excludes** any result whose producer authored no identity
    (:1038-1043) rather than deduplicating it; and it is the final
    aggregation step, far downstream of where two modalities became two
    findings.
16. **`interpret/ownership.py:129 resolve_cross_route_duplicates`** —
    the only genuine cross-modal, action-keyed guard on a reachable
    path. Keys on `core/hla_state.py:323 canonical_hla_benefit_id`; at
    :168-186 the winner **inherits the loser's constraints**. Three
    limits, all of which must be stated or this reads as the fix:
    (a) **flag-gated, default OFF** — `pipeline.py:1834` plus
    `interpret/run.py:37-40` requiring env
    `GENOMELENS_BATCHED_INTERPRETATION`; `interpret/run.py:8` says
    "Default is LEGACY until parity is demonstrated"; there is **no CLI
    flag** for it. (b) **Coverage is 10 HLA alleles** — `:87-90` says
    most findings have no cross-route decision identity in this
    repository. (c) Its output reaches interpretation units only;
    `econ/health_economics.py` never sees it.
17. `interpret/candidates.py:136 _dedupe` + `:914 DuplicateFindingId`
    (raised :999-1005). Same flag-gated chain. Scope: **within one
    section only** (:993).
18. `core/genome_input.py:668, 787, 811` — rsID-membership guard.
19. `core/artifact_consistency.py:140 enforce` — reachable
    (`pipeline.py:1707-1713`). Fails closed on contradictory claims
    about one canonical key. Scope today: **one key**, `APOE_KEY`
    (:161). A contradiction guard rather than a duplication guard, but
    the only reachable cross-artifact identity enforcement in the run.
20. `risk/novel_variants.py:697, 733` — excludes variants already in
    the ClinVar screen on `norm_key` (chrom:pos:ref:alt, imported
    :53). Scope: VCF-native vs VCF-native only.
21. `econ/health_economics.py:1943, 1982, 2020, 2077, 2107, 2142, 2267,
    2294, 2325, 2357, 2471, 4129` — `seen_*` sets, each scoped to one
    producer function.
22. `report/payload.py:846-857, 955-956, 973-975, 1041, 1076-1085`.
23. `econ/identity.py` — reachable via `econ/health_economics.py:46`.
    Identity infrastructure, not a guard, and its legacy branch is a
    display-string id generator.

---

## 7. Where this repository's own documents are wrong

`docs/evidence/IDENTITY-DRIFT-AUDIT.md:54`,
`docs/evidence/D15-AGGREGATION-SPEC.md:903`,
`docs/evidence/D15-36-PATHWAY-LEDGER.json:19` and
`econ/health_economics.py:3219-3221` all say
`cross_modal.deduplicate_benefits` has "no production caller". That is
directionally right and **understates it**: once
`econ/gateway.py:760`'s enclosing function is traced, the module has no
production *importer* either.

`IDENTITY-DRIFT-AUDIT.md:42` itself notes its line numbers drifted
mid-audit (`dedup_key` :57→:64), which the current file confirms
(`econ/cross_modal.py:64`). **Cite this trace, not those docs.**

---

## 8. Consequences for the repair

1. Blocker 3 is **not** "wire up `econ/cross_modal.py`". That module
   takes `BenefitClaim`s, which requires a canonical observation
   identity that does not exist on the production path.
2. The identity must originate at the producer, as D15 established for
   economic identity. There are 21 producers
   (`econ/health_economics.py:3175-3195`) and three spellings of a
   canonical key already in use.
3. `core/artifact_consistency.py` is the one reachable fail-closed
   cross-artifact identity enforcement, and its scope is one key. It is
   the natural place to widen, not a new module.
4. Any claim that `interpret/ownership.py` fixes this must state all
   three of its limits: default-off, 10 alleles, and invisible to
   economics.
