# GenomeLens — Full-System Release Safety Spec

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-15. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

**Status:** §§1–9 FROZEN. No production code in this tranche may change
before this document exists, and the acceptance criteria below are fixed
now rather than after seeing how inconvenient they are.

**Scope:** the seven severe blockers outside D15, plus the one accepted
D15-adjacent limitation. D15 itself is closed and is not reopened unless
this tranche finds a genuine production bypass.

---

## 0. The question this tranche answers

D15 answered: *can economic credit be deduplicated?* Yes.

This tranche answers a different question:

> **Can any other part of GenomeLens create, alter, duplicate, or leak a
> result after the correct economic architecture has done its job?**

Seven routes currently answer yes.

### 0.1 The target architecture

```
genomic evidence
      ↓
clinical interpretation
      ↓
typed causal result
      ↓
validation gate            ← nothing numeric passes unvalidated
      ↓
economic model
      ↓
canonical identity         ← D15, closed
      ↓
quantity contract
      ↓
canonical D15 ledger
      ↓
privacy-approved payload   ← nothing personal emits ungated
      ↓
renderer                   ← renders; decides nothing
```

### 0.2 Seven prohibitions

No production output may:

- invent a missing biological or economic value
- skip validation
- sum by gene when the decision is pathway-level
- re-sum per finding after the ledger has aggregated
- render personal content without privacy approval
- let iteration order decide a scientific result
- cite an unreachable guard as evidence of safety

### 0.3 The absence rule, applied system-wide

D15 established `headline_total = None` when nothing qualifies. The same
distinction now applies everywhere in scope:

| Value | Means |
|---|---|
| `0` | a **validated zero** — measured, and found to be nothing |
| `None` | not available, not estimable, or not qualified |

Any code in a blocker path that collapses the two is a defect in that
path, whether or not it was listed as a blocker.

---

## 1. BLOCKER 1 — the personal sheet pools economic value by gene regex

| | |
|---|---|
| **id** | `REL-1-GENE-REGEX-POOLING` |
| **domain** | HEOR / causal identity |
| **file:line** | `econ/engine.py:406-439` (`_extract_target`), `:473-475` (the key), `:482-484` (the penalty); consumed at `econ/health_economics.py:2841`, `:4358`; totaled at `:4373-4379` |
| **production path** | `pipeline.py:2055` → `analyze_personal_economics` → `render_economic_analysis_html` → `economic_analysis.html`, `economics.html`, `PersonalView.total_health_economic_value` |

**Current behavior.** Items are grouped by a target string resolved as
`it["pool_hint"] or _extract_target(display_text, vocabulary) or
f"unique:{i}"`. `_extract_target` scans **prose** for uppercase tokens
matching a ~90-symbol gene vocabulary, plus three substring topic rules.
Unmatched items fall back to their **list index**.

**Why unsafe.** A gene is genomic evidence, not an economic identity.
It is not necessarily one intervention, one outcome, one decision or one
pathway. The repository's own routing table contradicts the pooling:
`_COI_ROUTES` (`econ/health_economics.py:2634-2636`) sends both
`ischemic-stroke` and `hypertension polygenic` to **one** CAD anchor,
while this path pools neither — so two polygenic panels book two averted
events on one cardiovascular system. Neither colliding label contains a
gene symbol, so the regex cannot see the collision. The index fallback
additionally makes grouping depend on input order.

Known convergences a gene key gets wrong: `CYP2C9 + VKORC1` → one
warfarin decision; `CYP2D6 + CYP2C19` → one tricyclic decision;
`LDLR + APOB + PCSK9` → one lipid-lowering decision.

**Intended invariant.** The personal sheet consumes
`economic_pathway_id`, the canonical identity and the aggregation role
from the validated ledger output. It **may** group genes visually. It
**may not** decide credit by gene, by display text, or by list index.

**Acceptance test.** Synthetic fixture with a `CYP2C9` finding and a
`VKORC1` finding: two genomic findings remain visible, they resolve to
one economic decision representation, and total credited value does not
double. No personal genome is used.

---

## 2. BLOCKER 2 — VOI flat per-finding summation

| | |
|---|---|
| **id** | `REL-2-VOI-FLAT-SUM` |
| **domain** | HEOR / decision science |
| **file:line** | `econ/value_of_information.py:1481-1483`, `:1486`, `:1964-1969`, `:2232`, `:2240` |
| **production path** | `pipeline.py:1717` → `analyze_value_of_information` → `report/renderers.py:3318` (`voi_expost_point`) |

**Current behavior.** `total_expost = sum(r["nmb"] for r in nmb_rows) -
test_cost`, where `nmb_rows` is one row per finding **label**, with no
decision key.

**Why unsafe.** Several findings can inform one intervention, one
outcome and one pathway. Summing their individual values recreates
duplicate credit downstream of the ledger. Concretely: `BRCA1 + PALB2`
share one `coi_key` and one management pathway; any two of
`MLH1/MSH2/MSH6/PMS2` likewise; any two of `LDLR/APOB/PCSK9` likewise.
Each pair is priced twice and summed.

**Required distinction — these are five different quantities and must
not be conflated.**

| Quantity | What it values |
|---|---|
| parameter-level EVPI | resolving all uncertainty in the decision |
| parameter-level EVPPI | resolving uncertainty in one parameter |
| pathway-level VOI | knowing the genotype for one decision |
| genome-level informational value | the testing decision as a whole |
| legacy per-finding value | a historical per-row figure |

**Intended invariant.** A VOI quantity carries the same
causal-economic identity discipline as any other economic result. Where
several genomic findings inform one decision the result is **one
decision-level VOI**, unless evidence supports separable information
increments. `VOI(finding 1) + VOI(finding 2)` is forbidden when both
refer to the same downstream uncertainty reduction.

**Acceptance test.** Two synthetic findings mapping to one pathway yield
**one** VOI credit opportunity, not two.

---

## 3. BLOCKER 3 — cross-modal dedup exists and is unreachable

| | |
|---|---|
| **id** | `REL-3-CROSS-MODAL-UNREACHABLE` |
| **domain** | clinical genetics / software verification |
| **file:line** | `econ/cross_modal.py:101` (`deduplicate_benefits`), key at `:64-66`; zero production callers |

**Current behavior.** A correct deduplicator keyed on
`(economic_benefit_id, analysis_arm, beneficiary)` exists and nothing on
the CLI path calls it.

**Why unsafe.** An unreachable guard is not a guard — this is the same
architectural error D15 exposed, and citing it as evidence of safety is
the specific failure mode §0.2 forbids. The same biological observation
reached through an array, a VCF, a BAM/CRAM or a specialized caller must
not become several independent findings.

**Intended invariant.** Cross-modal identity is established at the
**canonical genomic observation layer**, not at the input-file layer.
One biological fact observed through two modalities yields one canonical
observation, one clinical path and one economic path — **while
preserving provenance that both modalities supported it.** Deduplication
must not erase which modalities agreed.

**Acceptance test.** A synthetic finding observed through two modalities
produces one canonical observation, one downstream clinical path, one
economic path, and a provenance record naming both modalities.

---

## 4. BLOCKER 4 — the Markov renderer bypasses validation

| | |
|---|---|
| **id** | `REL-4-MARKOV-UNVALIDATED-RENDER` |
| **domain** | survival analysis / software verification |
| **file:line** | `report/renderers.py:3302` (`build_voi_html(voi: dict)`), `:3598-3625` (renders `voi.get("markov")`); the validator it bypasses is `report/validate.py:897-909` |
| **production path** | `pipeline.py:1717` → `econ/value_of_information.py:1558-1561` → `result["markov"]` → `pipeline.py:1932` → `renderers.py:3318` |

**Current behavior.** The renderer takes the **raw** `voi_result` dict
and prints incremental cost, QALYs, life-years, ICER and NMB from
`voi.get("markov") or {}`, with `.get(k, 0)` defaults. The validator
that exists to make an unqualified life-year figure an ERROR is on a
parallel path (`pipeline.py:2107-2119`) and gates only the PDF.

**Why unsafe.** A mathematically computed result renders despite failing
its evidence and model gates. `econ/markov.py`'s quarantine is enforced
by a label (`life_years_evidence_qualified = False`) that the renderer
never reads. Two consumption paths, one validated.

**Intended invariant.** The renderer accepts only a validated payload —
a `ValidatedLifetimeResult` or equivalent — and **never** the raw Markov
result as an alternative path. If validation fails, rendering a numeric
quantity is **impossible**; the renderer may show `WITHHELD`, `REFUSED`
or `VALIDATION_FAILED`, and no number.

**Acceptance test.** A mutation that feeds the renderer an unvalidated
Markov result causes a test failure. A validated result renders its
numbers; an unvalidated one renders a refusal token and no digits.

---

## 5. BLOCKER 5 — contradictory tie-breaks in one file

| | |
|---|---|
| **id** | `REL-5-CONTRADICTORY-TIEBREAK` |
| **domain** | software verification / HEOR |
| **file:line** | `econ/health_economics.py:3304-3310` and `:4322-4332` |

**Current behavior.** Two selection loops in one file resolve a
collision differently:

- `:3304` — on a repeat key, the record carrying `econ_status` wins
  "regardless of which arrived first".
- `:4326` — on a repeat key, `if item["net"] > deduped_items[idx]["net"]`
  the **higher value** wins.

Keys differ too: `:3271` uses `bid or ("display:" + em-dash-split
label)`; `:4325` uses the em-dash-split label with **no** canonical-id
branch.

**Why unsafe.** The selected result depends on which code path is
exercised, and `:3210-3212` names the second rule as "precisely how a
duplicate wins". Selection by value is selection by outcome — it
systematically favors the larger number.

**Intended invariant.** Before changing either loop, both are documented
with: identity key, candidate set, ranking dimensions, tie behavior,
callers, production reachability. Then each is classified as **economic
credit selection**, **qualification selection**, **display selection**
or **evidence selection**. Same conceptual operation ⇒ one
implementation. Different operations ⇒ renamed so the distinction is
explicit in the code.

The same input set must not yield different selected results because of
JSON vs HTML, a different helper, or iteration order.

**Acceptance test.** Any permutation of the same candidate set produces
the same selected result, on both loops.

---

## 6. BLOCKER 6 — `or 0.5` fabricates a QALY

| | |
|---|---|
| **id** | `REL-6-FABRICATED-QALY` |
| **domain** | HEOR / biostatistics |
| **file:line** | `econ/value_of_information.py:334` |
| **production path** | `_collect` → `_finding_nmb` → `nmb_rows` → `total_expost` (Blocker 2) and `report/payload.py:826` |

**Current behavior.**

```python
"qaly": float(f.get("qaly_gain") or 0.5),
```

**Why unsafe.** It converts *missing*, *unknown* and *zero* alike into
**0.5 QALY** — a fabricated health outcome, roughly $50,000 at the base
willingness-to-pay. `qaly_explicit` records that the fallback fired, but
the 0.5 is already inside every downstream total. `or` also catches a
legitimate measured `0.0`, so a finding with no QALY effect is credited
half a quality-adjusted life-year.

**Intended invariant.** Typed missingness. States: `OBSERVED`,
`DERIVED`, `INFERRED`, `MODEL_DEFAULT`, `UNKNOWN`. No material economic
result may silently use a `MODEL_DEFAULT` 0.5 unless the model
specification explicitly permits it and labels the result scenario-only.

Base case, when required QALY evidence is absent:

```
QALY result              = unavailable
NMB requiring that QALY  = unavailable
```

Not `0`, and not `0.5`.

**Audit scope.** Search for `or 0.`, `or 0.5`, `or 1.0`,
`get(..., <numeric>)` and equivalent — **only** where they feed material
health or economic quantities. Harmless UI defaults are out of scope and
rewriting them indiscriminately is itself a defect.

**Acceptance test.** Remove the QALY input: no QALY, no QALY-based NMB,
and a visible reason. Separately, a measured `0.0` QALY stays `0.0` and
is not replaced.

---

## 7. BLOCKER 7 — economic HTML has no privacy gate

| | |
|---|---|
| **id** | `REL-7-UNGATED-PERSONAL-ARTIFACT` |
| **domain** | privacy / security |
| **file:line** | `pipeline.py:2383-2390` writes `economic_analysis.html` guarded only by `if personal_econ.get("available")` |

**Current behavior.** The artifact is written with no execution-mode
check. `core/privacy_mode.py` exists and its callers are `tools/` and
`core/personal_readiness.py`; the pipeline's report-write sites do not
consult it. `report/renderers.py` suppresses four *surfaces* in
`PERSONAL_LOCAL`, which omits sections from one HTML string and prevents
no file from being written.

**Why unsafe.** GenomeLens processes personal genomic data. An artifact
containing gene symbols, genotypes, carrier status, PGx phenotypes,
disease-risk estimates and per-finding economic values can be emitted
with the privacy state unknown.

**Intended invariant.** No personal economic report is emitted unless
the privacy gate returns **PASS**. The default for an **unknown**
privacy state is **REFUSE TO EMIT** — not emit-and-warn.

Three explicit provenance contexts:

| Context | Emission |
|---|---|
| `SYNTHETIC_PUBLIC` | allowed under the public path |
| `PUBLIC_REFERENCE` | allowed under the public path |
| `PRIVATE_PERSONAL` | requires the private/offline approved path |

**Acceptance test.** `PRIVATE_PERSONAL` with the privacy gate missing ⇒
hard refusal, nothing written. `SYNTHETIC_PUBLIC` ⇒ allowed. Tests use
synthetic fixtures only and never inspect the operator's genome.

---

## 8. BLOCKER 8 — countervailing harms are not representable

| | |
|---|---|
| **id** | `REL-8-HARM-REPRESENTATION` |
| **domain** | HEOR / clinical genetics / biostatistics |
| **status entering this tranche** | `ACCEPTED_LIMITATION`, valid only while no pathway is `PRIMARY` |

**Current limitation.** `EconomicIdentity` carries exactly one
`clinical_outcome_id`, so one intervention cannot express a benefit and
a countervailing harm. `AggregationRole.COMPONENT` is not a home for a
harm: a component shares its parent's credit key, making it a *part of*
the parent rather than an opposing outcome.

Six of nine PGx decisions declare a harm in `econ/multi_outcome.py` that
the identity drops — clopidogrel's bleeding, warfarin's VTE,
tacrolimus's nephrotoxicity, irinotecan's efficacy loss, thiopurine
under-dosing. `multi_outcome.Direction` exists and never reaches the
identity. The producing formula is additionally **structurally
non-negative** (`econ/health_economics.py:1362`: four non-negative
factors), so there is no harm term to carry even with a schema slot.

**Why it is safe today and why that is not enough.** Nothing is
`PRIMARY`, so no one-sided identity reaches a total. The day one
adjudication is edited to `PRIMARY`, a one-sided identity becomes a
published number.

**Intended invariant — generalized components, not a harm field.**

```
economic_pathway_id
intervention_id
outcome_components[]
```

Each component carries `clinical_outcome_id`, `direction`, `quantity`
and `aggregation_role`. A single `harm_outcome_id` is explicitly
rejected: the architecture may need more than one harm.

**Direction is declared, never inferred from a numeric sign**, because
sign semantics differ by construct (positive-is-a-saving versus
positive-is-costlier already coexist in this codebase):

```
BENEFIT | HARM | NEUTRAL_RESOURCE
```

**The parent is credited once.** Example — genotype-guided chemotherapy:

| Component | Direction |
|---|---|
| severe toxicity avoided | BENEFIT |
| dose intensity reduced | HARM |
| oncologic efficacy change | HARM or BENEFIT |
| monitoring change | NEUTRAL_RESOURCE |

The economic model combines them; the ledger credits the parent once.
Components never independently enter the genome-level total.

**Component validation.** Every material component requires its own
evidence source, effect measure, uncertainty and provenance. **A missing
harm does not become zero** — it is `UNKNOWN` or `NOT_ESTIMABLE`.

**Acceptance test.** A creditable parent with a harm component removed
causes a test failure. A parent whose harm is `UNKNOWN` cannot be
`PRIMARY`.

---

## 9. Acceptance criteria for `FULL_SYSTEM_RELEASE_READY`

1. No `OPEN` severe blocker in the typed release registry.
2. `ACCEPTED_LIMITATION` is permitted **only** where the affected
   capability is structurally unreachable. Blocker 8 qualifies only
   while no `PRIMARY` creditable pathway exists; before the first
   `PRIMARY` it becomes mandatory.
3. Zero fabricated QALYs; zero fake zeros in blocker paths.
4. Zero label-derived economic identities on production authority paths.
5. Zero ungated private-report paths.
6. Zero unreachable guards cited as safety.
7. Zero contradictory production selectors.
8. Every mutation in the battery causes at least one meaningful test
   failure — no vacuous safety tests.
9. Five hostile reviews pass: clinical genetics, HEOR, biostatistics,
   privacy, software verification.
10. The suite holds at **10 known reds, 0 unexpected**. A known red
    turning green is investigated and documented; a new red is fixed or
    explained, never absorbed into the baseline.

### 9.1 Provenance is not traded for safety

Every corrected output preserves source, model version, evidence
version, identity provenance and validation status. A fix that makes
output less auditable is not a fix.

---

## 10. Trace and findings

### 10.1 Privacy write-path audit — evidence, preserved as found

An adversarial privacy audit **materially reframed Blocker 7**. The
blocker was filed as "one economic HTML artifact has no privacy gate".
That is true and it is the smallest part of the finding.

**The existing privacy helpers are treated as NON-AUTHORITATIVE until
proven otherwise.** The three findings below are preserved verbatim as
the audit reported them, each independently re-verified before any code
was written.

**Finding A — the two fail-closed helpers have zero production
callers.**

`core/privacy_mode.require_personal_local()` and
`assert_private_read_allowed()` are referenced only by their own
definitions, the module docstring that describes them, and
`tests/unit/test_privacy_mode.py`. Re-verified by repository grep
excluding `tests/`: no production call site exists.

The module docstring claims *"FAIL CLOSED, AND BEFORE THE FILE IS
OPENED … `assert_private_read_allowed()` exists so a reader can prove
the ordering in a test rather than trusting a comment."* The ordering is
provable in a test and is not exercised in production. A guard with no
caller is not a guard — the same finding D15 made about an unreachable
deduplicator, in a different domain.

**Finding B — approximately twenty artifact-write sites consult no
privacy gate.**

Re-verified by systematic enumeration of `.write_text`, `.write_bytes`,
`open(..., "w"/"wb")`, `json.dump`, `pickle.dump`, `shutil.copy*`,
`to_csv`, `to_excel`, `savefig`, `mkdtemp`, `mkstemp` and
`NamedTemporaryFile` across `pipeline.py`, `analyze.py`, `cli.py`,
`core/`, `report/`, `econ/`, `interpret/`, `risk/`, `pgx/`, `wellness/`:

```
36 production write sites total
   20  pipeline.py
    5  interpret/runstore.py
    3  core/imputation.py
    3  analyze.py
    2  core/pdf_export.py
    1  report/narrative.py
    1  core/fhir_export.py
    1  core/snp_registry.py   (reference data, not personal)
```

The only privacy consult anywhere on the report path decides **HTML
string content**, never whether a file is written.

**Finding C — a gate at the obvious late write location would be
swallowed.**

`PrivacyViolation` derives from `RuntimeError`
(`core/privacy_mode.py:149`), and `RuntimeError` is an `Exception`
subclass, so `except Exception` catches it. Its docstring asserts
*"Never caught-and-continued internally"* — a claim, not an enforcement.

Quantified by AST analysis of `pipeline.py`: **15 of its 20 write sites
sit inside a `try` block with a broad `except Exception` handler**, each
of which logs a warning and continues. A refusal raised at any of those
fifteen becomes a log line and the pipeline proceeds to the next
artifact.

```
write 736  <- try 722      write 2321 <- try 2319
write 1468 <- try 1466     write 2365 <- try 2341
write 1469 <- try 1466     write 2369 <- try 2341
write 2199 <- try 2185     write 2374 <- try 2341
write 2288 <- try 2286     write 2387 <- try 2384   <- the named blocker
write 2299 <- try 2297     write 2396 <- try 2384
write 2310 <- try 2308     write 2426 <- try 2417
                           write 2442 <- try 2436
```

**This is why the fix must not be a patch at the named site.** Patching
`pipeline.py:2387` would place a refusal inside the `try` at `:2384`,
where `except Exception` at `:2389` converts it to
`log("WARNING: … failed")` and execution continues to the next write.
The patch would test green in isolation and do nothing in production.

**Finding D — a near-miss chokepoint, recorded because it is
instructive.** `pipeline.py::_stamp_html` documents itself as *"the
write chokepoint: one place, so a page added later cannot miss it."* It
is a pure string transformer: it returns
`html.replace("</body>", tag + "</body>", 1)` and writes nothing. It is
applied to most HTML companions and to no JSON, PDF, pickle or temporary
artifact. A comment naming something a chokepoint does not make it one.

### 10.2 Consequences for the architecture

Three requirements follow directly from the evidence and are binding:

1. **The refusal must not be an `Exception` subclass.** To be
   non-recoverable by the fifteen broad handlers above, the privacy
   denial derives from `BaseException` — the same mechanism that makes
   `KeyboardInterrupt` and `SystemExit` survive `except Exception`. A
   bare `except:` would still catch it, so the absence of bare handlers
   on emission paths is asserted separately.

2. **One shared emission boundary, not thirty-six patches.** The
   boundary must cover every production-reachable writer regardless of
   artifact type, and must not force synthetic or public-reference test
   artifacts down a private-only path.

3. **`UNKNOWN` fails closed for anything that could carry genomic or
   health information.** The current state is not "default permit" — it
   is **non-consultation**, which is worse, because the mode's value is
   irrelevant to emission. `active_mode()` already defaults to the
   protective `PERSONAL_LOCAL`; that default protects nothing while no
   writer reads it.

### 10.3 Cross-modal trace

*Pending.* Incorporated when it returns. It does not gate the privacy
boundary unless it reveals another release-critical bypass.

---

# §11 — Blocker 7 as built: the shared artifact-emission boundary

Status: **CLOSED.** Evidence in §10 stands as the diagnosis; this
section records what was built and what it is measured at.

## 11.1 The architecture, and why it composes rather than replaces

    result generation
      -> privacy classification          core/input_provenance.py
      -> artifact-emission authorization core/artifact_emission.py
      -> writer                          emit_* / authorize_external_write

**Classification was not reinvented.** `core/input_provenance.py`
already declared the four kinds the mandate names, was already
established on the production path (`pipeline.py:780` before this
change), and already failed closed — `treat_as_personal` returns True
for UNKNOWN. The mapping is stated once, in
`classification_for_provenance_kind`, and an unrecognized kind resolves
to UNKNOWN rather than raising, so a new provenance kind added upstream
cannot make the boundary permissive by accident:

| InputProvenance kind | DataClassification |
|---|---|
| `SYNTHETIC` | `SYNTHETIC_PUBLIC` |
| `PUBLIC_BENCHMARK` | `PUBLIC_REFERENCE` |
| `PERSONAL` | `PRIVATE_PERSONAL` |
| `UNKNOWN` | `UNKNOWN` |

A second vocabulary would have been a second thing to keep in sync, and
the two would have diverged silently.

## 11.2 Three decisions that could have hollowed this out

**Absence of a classification is not a classification.**
`establishment()` returns `None` when nothing in the process ever
established one. That is distinguishable from `UNKNOWN`, which is a
declared state: the first is a wiring defect, the second is a fact about
the data. A run that never establishes cannot emit at all. This is the
rule most likely to survive its own deletion, because every test
satisfies it from a fixture — so
`test_an_unestablished_run_cannot_emit` resets the autouse fixture by
hand.

**"UNKNOWN fails closed" is about destinations, not about refusing to
run.** Read as "deny every write", the boundary stops the pipeline on a
default run and the first operator action is to switch it off. Read as
"personal content may only land in a destination this run has accounted
for", it is enforceable, it matches what `treat_as_personal` already
means, and it catches the defect that actually mattered: a personal PDF
copied to a directory outside every private root, where `.gitignore`
has no reach at all.

Destination trust, in order: `DECLARED_PRIVATE_ROOT` (under a root the
run declared) → `REPO_GITIGNORED` (git confirms it, and a failure to
ask is not a yes) → `PROCESS_TEMPORARY` (under `tempfile.gettempdir()`,
mode 0700 by construction) → `OPERATOR_ATTESTED_EXPORT` → `UNPROVEN`,
which denies for anything that may contain genomic or health
information.

**A refusal cannot be downgraded to a log line.** `EmissionDenied`
derives from `BaseException`, so the 15 broad handlers around
`pipeline.py`'s write sites cannot catch it and did not need to be
unwrapped one at a time. A bare `except:` *would* catch it, so their
absence is asserted rather than assumed: `audit_handler_shapes` reports
**0 bare handlers, 0 `except BaseException`** across the production
tree, and the 5 `contextlib.suppress` sites are checked not to name
`BaseException`.

## 11.3 Ordering — the establishment moved, it did not just appear

The prior classification site was `pipeline.py:780`. Two production
emissions happen earlier:

- `pipeline.py:736` wrote `genome_comparison.html` — a **second
  person's** kinship, relationship degree and shared-SNP count — 44
  lines before classification, under a comment claiming a "gitignored
  filename" that is false whenever `--output` points outside the repo.
  The comment is gone; the destination is now authorized.
- `--retry-failed` exits from `run_pipeline` at :444 after writing two
  artifacts, so any establishment below that line left the whole path
  ungoverned.

Establishment therefore sits immediately after `output_path` is known
and above both. It is **not** wrapped in a `try`: an establishment that
can fail silently is the defect this replaces.

## 11.4 The audit recounts its own subject

`discover_write_sites` re-derives the writer set from the tree on every
call. Its first runs against this repository found **five defects in
itself**, which is the argument for the design:

1. A function-scoped exclusion for `chip_to_vcf` — added for a
   `DataFrame.copy()` at the head of the function — excused the **seven
   real disk writes** in the same function. Exclusions are now scoped to
   a specific call, and a test forbids `call="*"` outside the boundary
   module.
2. A declared external writer named `_run`, a function that does not
   exist; the real one is `_run_beagle_for_chrom`.
3. The boundary's own internal calls were credited as governed
   production writers, inflating `governed` by the size of the module.
4. A `json.dump` through a handle the boundary had opened was reported
   as a bypass; handles are now traced from where they are bound.
5. A resolved private root was compared against an unresolved
   destination. On this platform `/var` is a symlink to `/private/var`,
   which is where every process-temporary path lives — so the boundary
   denied its own imputation workspace.

The first enumeration also **missed two production PDF emissions**
entirely (`write_pdf` at `core/pdf_export.py:386` and Chrome's
`--print-to-pdf`), which is why `write_pdf` is in the detected call set
and why subprocess writers are a declared registry with a staleness
check rather than an assumption.

## 11.5 Writer inventory

| # | Writer (`writer_id`) | Site | Production reachable? | Artifact type | Possible personal content | Privacy check before | Enclosing handler | Migration action |
|---|---|---|---|---|---|---|---|---|
| 1 | `analyze.failed_categories` | `analyze.py:1797` | YES | JSON | YES — embeds the genome's full filesystem path | **none** | `none` | `emit_json` |
| 2 | `analyze.failed_categories_after_retry` | `analyze.py:1885` | YES | JSON | YES — same file | **none** | `none` | `emit_json` |
| 3 | `analyze.retry_patched_report` | `analyze.py:1877` | YES | HTML | YES — the whole report | **none** | `none` | `emit_text` |
| 4 | `fhir_export.bundle` | `core/fhir_export.py:573` | YES | JSON/FHIR | YES — IS the clinical record: diplotypes, carrier states, APOE under a patient reference | **none** | `none` | `emit_json` |
| 5 | `imputation.cache` | `core/imputation.py:303` | YES | parquet | YES — imputed genotypes, keyed by a hash of the input genome | **none** | `Exception` | `authorize_external_write` |
| 6 | `imputation.chip_vcf` | `core/imputation.py:110` | YES | VCF | YES — the person's genotypes | **none** | `none` | `open_for_write` |
| 7 | `imputation.per_chrom_vcf` | `core/imputation.py:160` | YES | VCF | YES — same, split | **none** | `none` | `authorized_open` |
| 8 | `narrative.report` | `report/narrative.py:316` | YES | HTML | YES — LLM narrative over findings | **none** | `none` | `emit_text` |
| 9 | `pdf_export.desktop_copy` | `core/pdf_export.py:520` | YES | PDF | YES — and it leaves every private root | **none** | `none` | `emit_copy (attested)` |
| 10 | `pdf_export.playwright` | `core/pdf_export.py:439` | YES | PDF | YES — the whole report | **none** | `Exception` | `authorize_external_write` |
| 11 | `pdf_export.playwright_intermediate` | `core/pdf_export.py:436` | YES | HTML | YES — the whole report, cover and TOC | **none** | `Exception` | `emit_text` |
| 12 | `pdf_export.weasyprint` | `core/pdf_export.py:389` | YES | PDF | YES — the whole report | **none** | `Exception` | `authorize_external_write` |
| 13 | `pipeline.bloodwork` | `pipeline.py:2355` | YES | HTML | YES — personal bloodwork against genotype | **none** | `Exception` | `emit_text` |
| 14 | `pipeline.carrier_report` | `pipeline.py:2199` | YES | HTML | YES — carrier states | **none** | `none` | `emit_text` |
| 15 | `pipeline.changelog` | `pipeline.py:2531` | YES | JSON | YES — diff of two runs' findings | **none** | `none` | `emit_json` |
| 16 | `pipeline.consolidated_economics` | `pipeline.py:2434` | YES | HTML | YES — re-reads and concatenates two reports | **none** | `Exception / Exception` | `emit_text` |
| 17 | `pipeline.econ_snapshot` | `pipeline.py:1499` | YES | pickle | YES — every producer result for the run | **none** | `Exception` | `open_for_write` |
| 18 | `pipeline.economic_analysis` | `pipeline.py:2424` | YES | HTML | YES — the named blocker site | **none** | `Exception` | `emit_text` |
| 19 | `pipeline.economics_payload` | `pipeline.py:2398` | YES | JSON | YES — per-pathway findings and money | **none** | `Exception` | `emit_json` |
| 20 | `pipeline.economics_reconciliation` | `pipeline.py:2409` | YES | TXT | YES — per-pathway reconciliation | **none** | `Exception` | `emit_text` |
| 21 | `pipeline.emergency_card` | `pipeline.py:2234` | YES | HTML | YES — APOE, carrier, PGx diplotypes | **none** | `Exception` | `emit_text` |
| 22 | `pipeline.exercise` | `pipeline.py:2335` | YES | HTML | YES — genotype-derived advice | **none** | `Exception` | `emit_text` |
| 23 | `pipeline.findings_first` | `pipeline.py:2403` | YES | HTML | YES — findings | **none** | `Exception` | `emit_text` |
| 24 | `pipeline.genome_comparison` | `pipeline.py:765` | YES | HTML | YES — a SECOND person's kinship, relationship degree and shared-SNP count | **none** | `Exception` | `emit_text` |
| 25 | `pipeline.longevity` | `pipeline.py:2483` | YES | HTML | YES | **none** | `Exception` | `emit_text` |
| 26 | `pipeline.main_report` | `pipeline.py:2057` | YES | HTML | YES — the whole report | **none** | `none` | `emit_text` |
| 27 | `pipeline.nutrition` | `pipeline.py:2345` | YES | HTML | YES — genotype-derived advice | **none** | `Exception` | `emit_text` |
| 28 | `pipeline.personalized_plan` | `pipeline.py:2466` | YES | HTML | YES | **none** | `Exception` | `emit_text` |
| 29 | `pipeline.supplements` | `pipeline.py:2325` | YES | HTML | YES — genotype-derived advice | **none** | `Exception` | `emit_text` |
| 30 | `pipeline.tier1_results` | `pipeline.py:1219` | YES | JSON | YES — raw variant rows | **none** | `none` | `emit_json` |
| 31 | `runstore.failure` | `interpret/runstore.py:279` | YES | JSON | YES — raw model response | **none** | `none` | `emit_json` |
| 32 | `runstore.manifest` | `interpret/runstore.py:300` | YES | JSON | YES — coverage over findings | **none** | `none` | `emit_json` |
| 33 | `runstore.reconciliation` | `interpret/runstore.py:306` | YES | JSON | YES | **none** | `none` | `emit_json` |
| 34 | `runstore.section_summary` | `interpret/runstore.py:293` | YES | JSON | YES | **none** | `none` | `emit_json` |

Governed writers: 34


The 34 named emissions above account for all 51 detected raw write
sites: the remainder are handle-derived writes inside them
(`f.write` within an `open_for_write` block, `json.dump` onto an
authorized handle).

**Excluded, with the reason, so the count reconciles honestly** — these
are recorded rather than migrated, because forcing a setup-time or
test-only writer to establish a privacy classification would push
public reference data down a private-only path, which the mandate rules
out:

| Site | Reachability | Reason |
|---|---|---|
| `ancestry/pca.py::_try_full_pca` (`savefig`) | reachable | target is an `io.BytesIO`, not a disk path; the figure reaches the report base64-encoded |
| `core/reads.py::extract_region` (`write`) | NOT reachable | only caller is `tests/unit/test_reads_layer.py:281` |
| `core/snp_registry.py::dump_json` | NOT reachable | zero non-test callers |
| `risk/clinical_variants.py::distill_clinvar_vcf` | setup-time only | `setup.py:376`; a derivative of the public ClinVar VCF with no personal content |

## 11.6 The counts the release gate requires

| Metric | Value |
|---|---|
| Production artifact writers discovered | **51** |
| Governed by the emission policy | **51** |
| Bypasses | **0** |
| Swallowed privacy denials | **0** |
| Unknown-classification allow paths | **0** |
| Named emissions (distinct `writer_id`) | **34** |
| Declared external writers, verified non-stale | **5 / 5** |

Every figure is recomputed by `emission_audit()` from the tree at the
moment it is asked. None is a checked-in constant.

## 11.7 Mutation battery — 8 mutations, 8 caught

Each guard was deleted and the battery re-run. A guard that survives its
own removal with zero failures proves nothing.

| Mutation | Caught by |
|---|---|
| M1 `establishment() is None` check removed | `test_an_unestablished_run_cannot_emit` (+2) |
| M2 `EmissionDenied` derives from `Exception` | `test_a_privacy_denial_cannot_be_swallowed_by_except_exception` |
| M3 `UNKNOWN` no longer treated as personal | `test_unknown_classification_is_handled_as_personal` (+2) |
| M4 `destination_trust` trusts everything | `test_an_unproven_destination_is_refused_without_attestation` (+3) |
| M5 unargued `NO_PERSONAL_CONTENT` allowed | `test_claiming_no_personal_content_requires_a_stated_rationale` (+3) |
| M6 one production writer reverted to a raw write | `test_no_production_artifact_writer_bypasses_the_boundary` (+4) |
| M7 establishment moved below the first write | `test_the_pipeline_establishes_before_its_first_write` (+4) |
| M8 establishment re-wrapped in `except Exception: pass` | `test_the_pipeline_establishment_is_not_wrapped_in_a_broad_handler` (+3) |

## 11.8 What this does NOT claim

- It does not inspect artifact content. Sensitivity is **declared** by
  the writer, defaulting to the protective value, because content
  inspection that guesses is worse than a declaration that is checked.
- It cannot physically wrap a writer that hands a path to a subprocess
  or a C library. `authorize_external_write` covers those, and
  `emission_audit` reconciles the authorized paths against the
  filesystem rather than trusting that the caller wrote where it said
  it would — because `governed` would otherwise be counting intent.
- The `--pdf-desktop` copy is **permitted**, not refused: the operator
  asked for it by name. What the boundary adds is that the ledger
  records the destination as outside every private root and
  cloud-synced, so the run can say a personal report left rather than
  being quiet about it.
