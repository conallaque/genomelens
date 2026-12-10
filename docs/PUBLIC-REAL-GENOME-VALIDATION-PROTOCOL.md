# Public Real-Genome Validation Protocol

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-12. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Status: **protocol — governs work not yet performed.** Written before any bulk
acquisition, so the inclusion rules cannot be retrofitted to whatever data
happened to download cleanly.

---

## 1. Research purpose

Establish whether GenomeLens produces **consistent, correctly qualified output on
real biological input**, measured against an external truth set rather than
against itself.

The validation objective, stated as the chain it actually tests:

```
real biological input
  + known benchmark truth
  + explicit callable regions
  + multiple assay types
  → reproducible GenomeLens behavior
```

What this is **not**: a demonstration that the analyzed individuals have
interesting genomes. The subject's findings are incidental. A validation run that
produces an unremarkable genome and a high concordance rate is a complete success.

### 1.1 What a real genome does and does not establish

A real genome strengthens exactly one of the five validation domains this project
distinguishes, and merely *integration-tests* the rest:

| Domain | What HG002 establishes |
|---|---|
| variant / genotype correctness | **Directly validated** against GIAB truth |
| callability correctness | **Directly validated** against the high-confidence BED |
| clinical interpretation correctness | Exercised end to end; not externally validated |
| counterfactual correctness | Exercised; not externally validated |
| HEOR correctness | Exercised; not externally validated |

> **HG002 proves technical behavior on real biological data. It does not by
> itself clinically validate GenomeLens's disease, treatment, or economic
> models.** Any artifact that blurs these is non-conforming under this protocol.

---

## 2. Inclusion criteria

A genome is eligible only if **all** hold:

1. **Open consent for public redistribution.** PGP-Harvard open consent, or an
   equivalent public-domain release. Controlled-access data (dbGaP, EGA) is
   excluded outright — not merely unused, but ineligible, because approved access
   is not redistribution and this protocol produces public artifacts.
2. **Publicly resolvable provenance.** A stable public identifier and a source URL
   that a third party can follow without credentials.
3. **Declared assembly.** The assembly must be recoverable from file content
   (`##contig` assembly tag, or a documented array build), not inferred from a
   filename.
4. **No re-identification amplification.** Eligibility is a property of the
   consent, not of the individual. Genomes are never selected for a personal
   characteristic — ancestry, ethnicity, reported disease, or notable findings.

### 2.1 The selection-rationale rule

Ancestry and ethnicity may appear as **incidental provenance** and must never
appear as **selection rationale** in any artifact. Writing "we selected a
participant of X ancestry in order to demonstrate Y" converts a consent-based
technical validation into population profiling, regardless of intent.

Directed founder-variant searching — hunting a specific disease or reproductive
variant *because* of a participant's reported ancestry — is prohibited under this
protocol. Whatever the pipeline reports on its standard panels is the result.

---

## 3. Assay requirements

| Requirement | Rule |
|---|---|
| Assembly | Recorded per file. Cross-assembly comparison requires an explicit, tested lift; an untested lift is a stop condition. |
| Truth set | A benchmark call set is required for concordance endpoints. Absent one, only technical endpoints may be reported. |
| Truth scope | A benchmark without an accompanying confident-region definition may **not** be used for concordance. Concordance without a scope mask silently scores unscoreable loci. |
| Second assay | Optional. When present, used only for same-person assay comparison. |

### 3.1 Terminology that must not drift

A benchmark call set is a **high-confidence benchmark truth set**, not a complete
representation of every variant in the individual's genome. Artifacts say:

- ✅ `HG002 GIAB benchmark truth VCF`
- ❌ `HG002 full WGS`

The second phrasing claims coverage the file does not have, and every downstream
denominator built on it would be wrong.

---

## 4. Truth scope and the confident-region mask

The high-confidence BED defines **where benchmark comparison is valid**. It
carries no biological assertion. The prohibited readings:

```
outside BED = reference          ✗ WRONG
outside BED = absent variant     ✗ WRONG
outside BED = no finding         ✗ WRONG
```

The correct mapping:

```
inside confident region   → eligible for truth comparison
outside confident region  → benchmark status unresolved / OUTSIDE_TRUTH_SCOPE
```

This is the same distinction the callability layer already enforces for reference
blocks — *absence of evidence is a state, not a genotype* — applied to a second
kind of evidence boundary. A locus outside truth scope is not a pipeline failure
and must not be scored as a mismatch.

---

## 5. Target sample size

Staged, with each stage gated on the previous.

| Stage | n | Purpose | Gate to proceed |
|---|---|---|---|
| **0 — single-genome validation** | 1 (HG002) | Genotype concordance, callability, fail-closed behavior, end-to-end run | All Stage 0 endpoints reported, including failures |
| **1 — small cohort** | 5–10 | Pipeline robustness across assays and uploaders | Stage 0 complete **and** explicit approval |
| **2 — reporting cohort** | 20–30 | Aggregate technical performance distributions | Stage 1 complete **and** explicit approval |

Bulk acquisition before its gate is a protocol violation. The single-genome
validation is a stronger public proof than an unvalidated 30-genome run, because
it is the only stage with external truth to check against.

---

## 6. Endpoint definitions

### 6.1 Per-locus classification

Every evaluated locus receives exactly one state. These are **not collapsible** —
merging any two destroys the distinction the endpoint exists to measure.

| State | Meaning |
|---|---|
| `TRUE_MATCH` | Inside truth scope; genotype agrees after normalization |
| `TRUE_MISMATCH` | Inside truth scope; genotype disagrees |
| `OUTSIDE_TRUTH_SCOPE` | Outside the confident region; not scoreable |
| `NOT_ASSAYED` | Locus absent from this assay's design |
| `UNRESOLVED` | Pipeline could not resolve the locus |
| `NORMALIZATION_FAILURE` | Representation could not be reconciled (indel padding, multiallelic decomposition, strand) |

`NORMALIZATION_FAILURE` is deliberately separate from `TRUE_MISMATCH`: the first
is a defect in this software, the second is a disagreement about biology. A
protocol that merges them reports its own bugs as biological discordance.

### 6.2 Reported quantities

Reported overall and broken out by **SNV / insertion / deletion / multiallelic**:

```
loci evaluated
loci inside confident region
exact genotype matches
normalized matches
mismatches
unresolved
outside truth scope
concordance rate (denominator stated explicitly)
```

**Denominator discipline.** Every rate names its denominator in the artifact. A
concordance rate over *loci found* and one over *loci requested* differ by exactly
the failure mode being measured, which is why the requested-locus denominator is
the default.

### 6.3 Fail-closed endpoints

Validation must demonstrate the system knows when **not** to answer. Captured
examples required for: locus outside truth scope, unsupported economics,
incomplete clinical context, missing clinical state, unqualified pathway —
each resolving to `UNRESOLVED`, `REFUSED`, `NOT_ASSAYED`, or
`OUTSIDE_TRUTH_SCOPE` rather than a fabricated value.

An absence of fail-closed examples is a **finding against the pipeline**, not a
clean result.

### 6.4 Cross-assay endpoints

Where a second assay exists, compared **only at mutually represented loci where
truth comparison is valid**:

```
overlapping loci
concordant / discordant genotype
strand-orientation normalizations applied
array-only loci
truth-set-only loci
unresolved loci
```

### 6.5 Chromosome-scope separation

Endpoints are reported per chromosome class. An autosomal benchmark cannot
validate chrY or chrM. Results on chromosomes outside the benchmark are labeled
**`technically produced`** and never **`externally truth-validated`**. These two
labels are kept lexically distinct throughout so no artifact can imply the second
while holding only the first.

---

## 7. Permitted and prohibited derived outputs

### 7.1 Permitted

- Aggregate technical and model-performance measures
- Per-locus concordance on **benchmark-designated** loci
- Callability and qualification distributions
- Runtime, coverage, refusal and unresolved rates
- Fail-closed exemplars, with the genomic content redacted to the locus

### 7.2 Prohibited in any public artifact

- Raw genotype lines, sequence fragments, or reconstructable call sets
- Participant personal names, or source filenames embedding them
- Individual-level disease risk, carrier status, reproductive findings,
  pharmacogenomic calls, or dollar values presented per participant
- Any claim of clinical, payer, or regulatory validation
- Ancestry or ethnicity as a stated selection rationale

For cohort stages, public artifacts are **aggregate only**. A public table of
per-participant clinical findings is prohibited even though the underlying consent
permits it — open consent makes redistribution lawful, not obligatory, and
GenomeLens has no purpose served by amplifying it.

---

## 8. Handling of public identifiers

Reference subjects by the **minimum identifier** the provenance claim requires:
`HG002`, `NA24385`, `huAA53E0`.

Personal names are not recorded even when public. Where an upstream filename
embeds a name, the file is renamed to its public identifier at acquisition and the
original filename is recorded nowhere — including provenance manifests, logs, and
commit messages.

Acquisition includes a name scan of file **contents**, since a header may carry a
name the filename does not.

---

## 9. Raw-data storage

| Rule | Detail |
|---|---|
| Location | `~/genomes-public/<SUBJECT>/`, outside every git working tree |
| In-repo copies | Prohibited, including fixtures and test data |
| Manifest | `source-manifest.json` per subject: URL, filename, measured size, SHA-256, assembly, sample id, benchmark version |
| Sizes | **Measured**, never transcribed from a listing |
| Integrity | Compare to upstream digests where published; where not, say so explicitly rather than implying verification |

Local checksums establish reproducibility of the local copy. They do **not**
establish upstream authenticity, and no artifact may imply otherwise.

---

## 10. Publication policy

A public artifact requires, in order:

1. All Stage endpoints reported, **including failures and unresolved counts**
2. Disclosure scan passing, with a **positive control** proving the scanner detects
   a planted violation in that same artifact type
3. No raw genomic data in the published tree
4. Explicit statement of what the validation does not establish

The public package layout:

```
examples/hg002-validation/
  README.md
  validation-manifest.json
  concordance-summary.json
  callability-summary.json
  qualification-summary.json
  validation-report.html / .pdf
```

Never committed: raw VCF, BED, array data, participant names, participant-level
sensitive findings.

### 10.1 Scanner positive control

A disclosure scan reporting zero findings is evidence only if the scanner is
known to detect something. Each scan run includes a planted-violation control in
the same artifact format; a control that passes clean **invalidates the run**.

---

## 11. Aggregate reporting rules (cohort stages)

Cohort artifacts measure the pipeline, not the people:

```
pipeline success rate        qualification distribution
model coverage               unresolved rate
callability coverage         refusal rate
interpretation coverage      runtime
assay differences            report validation success
```

Small-cell suppression: any aggregate cell with **n < 5** is suppressed rather
than published, because a sufficiently small bucket over identified public
genomes is an individual finding wearing a denominator.

---

## 12. Cleanup and deletion policy

| Item | Policy |
|---|---|
| Raw data | Retained under `~/genomes-public/` only while validation is active; deleted on request, no residency requirement |
| Derived intermediates | Deleted with the raw data |
| Manifests and aggregate results | Retained — they carry no genomic content |
| Public artifacts | Retracted on request of the source project even where consent permits retention |

Deletion is a first-class operation: re-acquisition from public URLs is cheap, so
there is never a reason to retain raw data defensively.

---

## 13. Stop conditions

Work halts and is **reported rather than improvised around** if:

- Array or benchmark provenance cannot be verified
- Downloaded content differs from the described assay
- Benchmark assembly or version is ambiguous
- A checksum comparison fails
- Truth scope cannot be established
- Identifying information reaches a generated artifact

Each stop is reported with what was attempted and what was observed. Proceeding
past a stop condition with a workaround is the specific failure this section
exists to prevent.

---

## 14. Conformance

An artifact conforms if it: names its denominators, separates *technically
produced* from *externally truth-validated*, keeps the five validation domains
distinct, reports failures alongside successes, and contains no prohibited output
from §7.2.

Non-conformance is a blocking defect, not a presentation preference.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
