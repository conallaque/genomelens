# Release-safety tranche — resume state

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Written to survive a context reset. Read this first; it says what is
closed, what is open, and which claims are verified versus assumed.

Last updated: 2026-09-15. Private `main` at `d2a4540`.
Public repo (`~/genomelens-public`) untouched at `d2bc803`/`d2c...` —
**do not touch it as part of this tranche.**

---

## Standing constraints (still in force)

- (process note removed for the public release)
- **Never** read, run or inspect the personal genome (its file name is not recorded here).
  Synthetic/public fixtures only.
- Do not commit: genomes, personal bloodwork, BAM/CRAM, generated
  reports containing personal information, credentials, caches.
- Max 4 subagents at once. Use `Explore` (read-only), never
  `general-purpose`.
- Exclude `.claude/worktrees/` from every search — it is a stale copy
  and gives wrong line numbers.

## Standing directional mandate

Do not rescue unsupported pathways. Do not reintroduce round effect
assumptions. Do not convert missing evidence into zero. Do not let
comparator existence imply attribution. Do not let publication imply
transportability. Do not let a point estimate hide its interval. Do not
count only benefits when interventions have harms. Make each surviving
numeric result something a hostile HEOR reviewer could trace, reproduce
and defend.

A guard that survives its own deletion with zero test failures proves
nothing. A check that greps source text can be satisfied by a comment.

---

## CLOSED

### D15 — canonical economic-credit aggregation
One ledger, one aggregation path, one semantic contract. Spec:
`docs/evidence/D15-AGGREGATION-SPEC.md` (§§2–5, §7 frozen). Authority:
`econ/double_counting.py`. 36/36 pathways classified
(`docs/evidence/D15-36-PATHWAY-LEDGER.{md,json}`, audit tool
`tools/d15_ledger_audit.py` — counts distinct pathways, not rows).
Verified figures: naive $1,190,000, deduplicated $260,000. The
advisor's $610,000 was wrong. $260,000 is the more dangerous number
because it arrives wearing the word *deduplicated*.

### Blocker 7 — artifact-emission privacy boundary
`core/artifact_emission.py`. See
`docs/evidence/FULL-SYSTEM-RELEASE-SAFETY-SPEC.md` §11 for the full
record. **51 writers discovered / 51 governed / 0 bypasses / 0
swallowed denials / 0 unknown-allow paths.** 25 permanent tests in
`tests/unit/test_artifact_emission_boundary.py`; 8 mutations, 8 caught.

Two things a future reader will want to know immediately:
- The classification step is `core/input_provenance.py`, which already
  existed and already failed closed. The boundary gates on it rather
  than inventing a parallel vocabulary.
- `establishment() is None` (never consulted) is deliberately
  distinguishable from `UNKNOWN` (declared, not known). The autouse
  fixture in `tests/conftest.py` establishes `SYNTHETIC_PUBLIC` for the
  whole suite, so **any test that needs the unestablished path must
  call `artifact_emission.reset()` itself.**

---

## OPEN — in this order

**Blockers 1, 2 and 6 now have a complete forensic trace:
`docs/evidence/BLOCKERS-1-2-6-TRACE.md`** — verified defect, call chain,
a dollar figure computed from constants in the tree, the minimal
invariant, and an acceptance test plus the mutation that must break it,
for each. Three things in it change the plan:

1. **Blocker 1 cannot be repaired by pooling on `credit_key`.** `add()`
   (`he:3815-3875`) never emits `intervention_id` or
   `clinical_outcome_id`, and no mapping exists. The implementable
   invariant is "never derive a pooling key from a display string";
   `pool_hint` is the vehicle that already works, used by `he:2242` and
   `he:2418`.
2. **Blocker 1 has a second failure mode** now named in the register:
   `he:4345-4369` wraps the import *and* the vocabulary build in one
   `except Exception` that silently disables pooling, so the report
   prints the **higher** total.
3. **Blocker 6 is worse than filed.** The `or` also converts a
   *measured* `0.0` into `0.5`, `voi.py:344` then stamps
   `qaly_explicit=True`, and `voi.py:1715` promotes it to
   `qaly_override` — corrupting the pooled path as well.
   `resolve_tier` takes no QALY argument, so it cannot detect this in
   principle. And `"qaly"` in `_REQUIRED_COI_FIELDS` (`voi.py:1215`) is
   a **dead guard**: deleting it breaks zero tests today.

Existing tests to rewrite rather than keep green:
`tests/unit/test_econ_engine.py:381`, `:373-374`, and `:420-425`
(`test_pooling_only_ever_reduces_a_total` passes under both the correct
and the incorrect behavior, because false pooling also reduces a
total).

### Blocker 1 — personal-sheet gene-regex pooling
`econ/engine.py:441 deduplicate_by_target`; target is `pool_hint` else a
gene symbol scraped from the display string (`:474-476`,
`_extract_target` `:406`, `DEFAULT_GENE_VOCABULARY` `:382`). It
**down-weights** rather than suppressing: `:485 keep = (pen ** rank)`,
so a duplicate still contributes a fraction of a second benefit.
Reachable via `pipeline.py:2055` → `econ/health_economics.py:4358`, and
`:2841` inside `_corrected_cohort_items` (`:2722`).

### Blocker 2 — VOI flat per-finding sum
`econ/value_of_information.py` (catalog `:278, 352, 410, 508, 544,
585`; arm split `:1795-1834`) and `econ/decision.py:550`. `wgs_only` is
**hardcoded per catalog entry**, not derived from the input file, so a
chip run and a WGS run produce the same partition.

### Blocker 3 — cross-modal dedup unreachable
**Evidence complete, repair not started.** Full trace preserved at
`docs/evidence/CROSS-MODAL-IDENTITY-TRACE.md`. The four conclusions
that set the repair shape:
1. Not "wire up `econ/cross_modal.py`" — that module has **no
   production importer at all**, and takes `BenefitClaim`s requiring a
   canonical observation identity that does not exist on the production
   path.
2. `core/genomic_finding.py:277 ResolvedGenomicFinding` is the intended
   layer; it is modality-**tagged** rather than modality-independent,
   has no merge operation, and is constructed at 7 sites, **none
   reachable from `cli`**.
3. There is no single chokepoint. `interpret/candidates.py:935
   extract_all` and `econ/health_economics.py:3149
   analyze_health_economics` are siblings with **disjoint** input sets —
   each holds producers the other never sees.
4. `core/artifact_consistency.py:140 enforce` is the one reachable
   fail-closed cross-artifact identity enforcement, scoped today to one
   key (`APOE_KEY`). It is the natural thing to widen, not a new module.

The live duplication: BRCA1 185delAG reaches economics twice with keys
`benefit:ctx:BRCA1-185delAG:carrier` and `benefit:monogenic:brca1`,
which never collide. Dormant on chip only because chip cannot call the
indel — and `core/genome_input.py:376` recovers curated indels from a
VCF by reference-aware back-fill, so on a VCF run it is live.

**Do not cite `IDENTITY-DRIFT-AUDIT.md`, `D15-AGGREGATION-SPEC.md:903`
or `econ/health_economics.py:3219-3221` on this** — all four say "no
production caller", which understates it, and the first admits its own
line numbers drifted. Cite the trace.

### Blockers 4, 5, 6, 8
4. Markov renderer bypasses validation.
5. Contradictory tie-breaks.
6. `or 0.5` QALY fabrication — converts missing evidence into a number.
8. Countervailing-harm `outcome_components[]` representation. Note
   `EconomicIdentity` has one `clinical_outcome_id`, and `COMPONENT`
   shares its parent's credit key, so a component is a *part of* the
   parent, not an opposing outcome. The producing formula is
   structurally non-negative (four non-negative factors).

The blockers 1/2/6 trace has **returned and been folded in** — see
`docs/evidence/BLOCKERS-1-2-6-TRACE.md` and the corrected
`NON_D15_RELEASE_BLOCKERS` register. The repairs themselves are not
started.

### Then
Cross-cutting no-fake-zeroes and provenance phases;
`docs/evidence/FULL-SYSTEM-PRODUCTION-CALL-GRAPH.md`; typed release
registry; 5 hostile reviews; full mutation battery; full suite at 10
known reds / 0 unexpected; the final release gate and portfolio-state
printouts.

---

## Deferred, explicitly not now

BRCA1 survival submodel; DPYD; FH; public-repo methodology update; D9
(three constructs named `nmb`); D11; D12.

---

## Traps already paid for — do not re-learn these

- **`release_ready` must not flip green by accident.** When D15's
  reachability flipped, `econ/portfolio_closure.py` gained
  `NON_D15_RELEASE_BLOCKERS` (7 named items) and
  `economic_aggregation_ready` so `release_ready` stays False for a
  *stated* reason. Do not widen `economic_aggregation_ready` into a
  release claim.
- **`*_total` means a summed money figure.** A list under a `*_total`
  key caused `TypeError: float + list`. A guard test asserts every
  `*_total` is numeric-or-None.
- **Substring checks on enum names are wrong.** `"NA" in
  "ROLE_IS_BENCHMARK_ALTERNATE"` matched. Use token-split comparison.
- **Do not rebaseline a test that asserts `== 0`.** Investigate: five
  encoded a fake zero (→ `is None`); one was a real fail-closed effect
  and was fixed by migrating the fixture to author an identity.
- **`sys.path` collision:** running `tests/unit/test_econ_engine.py` in
  isolation picks up `<heor-model-replication checkout>/report.py`
  and produces 4 pre-existing failures. They do not appear in the full
  suite run. Proved by stashing.
- **macOS `/var` is a symlink to `/private/var`.** Resolve both sides
  before comparing paths, or a private-root check silently fails and
  denies.
