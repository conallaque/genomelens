# HG002 Real-Genome Validation — Results

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-12. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Canonical private record. Every number here was measured; none is carried over
from an earlier run. This is the source document for any later public summary.

**Code:** `d7c13ec` · **Benchmark:** GIAB / NIST v4.2.1, GRCh38 · **Run date:** 2026-09-12

---

## Subject and provenance

| | |
|---|---|
| Identifiers | HG002 / NA24385 / huAA53E0 (GM24385, NIST RM 8391) |
| Consent | PGP-Harvard open consent; participant recorded agreement to public release without prior review |
| Selection rationale | Public reference genome with benchmarking infrastructure: published truth set, explicit high-confidence region definition, and a second independent assay of the same individual. **Ancestry is incidental provenance and was not a selection criterion.** |
| Identity policy | Artifacts reference the three public identifiers only. The participant's personal name and the name-bearing upstream filename are recorded nowhere. |

Raw data lives outside every git tree at `~/genomes-public/HG002/` with
`source-manifest.json` (URLs, measured sizes, SHA-256). **No upstream
checksums are published for this release**, so local hashes establish
reproducibility of this copy only — not upstream authenticity.

### Terminology

The benchmark VCF is a **high-confidence benchmark truth set**, not a complete
whole-genome variant representation. It is never described as "full WGS". It
covers **chr1–22 only** — independently corroborated by the tabix index
reporting exactly 22 sequences.

---

## Three levels of proof, kept apart

| Level | Claim | Status |
|---|---|---|
| **1 — Technical truth validation** | genotype, coordinate, callability, normalization | **Validated against GIAB** |
| **2 — Pipeline integration** | a real genome reaches findings, report and economics | **Completes end to end** |
| **3 — HEOR qualification** | economic results pass evidence gates | **Zero passed. By design.** |

Level 1 does not imply Level 3. A real genome strengthens genotype correctness
and integration-tests everything downstream; it validates no clinical or
economic claim.

---

## Level 1 — Truth-set validation (490 requested loci)

| Category | Count |
|---|---|
| Explicit variant matches | 169 |
| Confident-reference matches | 239 |
| — SNV | 229 |
| — deletion | 4 |
| — insertion | 4 |
| — multiallelic | 2 |
| **Mismatches (explicit records)** | **0** |
| Normalization failures | 0 |
| NO_CALL (record present, unreconcilable) | 1 |
| Outside truth scope | 9 |
| Not assayed (chrX/Y/M — outside benchmark) | 72 |

### Three measurements, not one rate

An earlier version of this document reported a single **100.00% over 408
scoreable loci**. That figure blended two things that are not equally strong
evidence, and it overstated the weaker one. Corrected:

| Measurement | Denominator | Result |
|---|---|---|
| Genotype concordance, explicit records | 169 | **100.00%**, 0 mismatches |
| Confident-reference resolution | 239 | callability result, **not** concordance |
| Independent cross-assay concordance | 316 | **99.68%**, 1 genuine discordance |

**Why the 239 are not concordance.** The engine emits CONFIDENT_REF when there
is no row at a position inside the mask. My truth definition asserted
REF/REF from the same two facts — no record, inside the confident region.
Measured directly: **0** of the 239 coincided with a truth record, and **239**
coincided with its absence. Both sides are decided by the same two facts, so
the agreement confirms the region logic fires correctly; it verifies no
genotype. Folding it into a rate inflates the rate.

The cross-assay comparison IS independent — a different technology measuring
the same person — and its scoreable loci are **exclusively SNV**, because every
insertion, deletion and multiallelic row resolved to no-probe, off-chromosome,
or an indel placeholder the array cannot express as sequence. 99.68% is an SNV
figure, not a whole-callset figure.

### What the confident-region mask changed

Before the mask, 239 in-scope loci resolved as UNRESOLVED because a variant-only
callset carries **0 reference blocks** — absence was not evidence of anything.
The high-confidence BED supplies that evidence and those 239 resolve as
confident reference. This is a **callability gain, not a concordance gain**; see
the correction above.

Callability semantics:

```
in VCF                          -> explicit genotype evidence
not in VCF + inside confident   -> confidently homozygous reference
not in VCF + outside confident  -> OUTSIDE_TRUTH_SCOPE (not reference, not absent)
outside benchmark chromosomes   -> NOT_ASSAYED
record present, unreconcilable  -> NO_CALL
```

This is the **opposite** of the gVCF rule. In a gVCF an absent row is silent
because reference blocks carry the hom-ref evidence. In a variant-only
benchmark there are no blocks, so absence carries no evidence on its own and
the region mask supplies it. The two cases look identical at the row level and
mean opposite things.

### Defects this validation exposed and fixed

Real-genome validation earned its keep by finding four defects that synthetic
fixtures had not:

1. **Fabricated genotype on a BRCA2 deletion.** `rs80359550` is stored
   `REF='T'`, `ALT=''` — a deletion whose REF is one base. Spelling a
   genotype from REF length alone produced `"TT"`, asserting two copies of T
   at a locus whose reference state is "the deletion is absent". Now gated on
   variant class, not REF length.
2. **Silent drop of matched records.** A VCF record at a curated position that
   could not be converted to a genotype was discarded with no row and no
   counter, making it indistinguishable from a locus the file never mentioned.
   With a region mask that silence became a confident **wrong** reference call.
   Now emits a counted `wgs_unreconciled` marker row resolving to NO_CALL.
   **This defect was live in every production run, mask or not.**
3. **Multiallelic substitutions withheld.** Registry entries whose ALT lists
   several alternates were routed through the indel guarantee, withholding 156
   ordinary substitutions from every consumer reading an allele string.
   Homozygous reference is REF/REF however many alternates exist.
4. **A falsy-REF guard that never fired.** `wellness/blood_type.py` tested
   `if coord.ref and len(coord.ref) != 1` — but an insertion's REF is the
   empty string, which is falsy, so the branch skipped the exact locus it was
   written for and reported a generic "cannot interpret" instead of the real
   reason.

### Individual loci of record

| Locus | Status | Note |
|---|---|---|
| `rs140803` (6:16753898) | **NO_CALL** | A record exists; registry stores REF `TTA`, callset spells the same event `T`. Representation difference, **not** a coordinate error — the registry agrees with benchmark REF at 169/170 co-located loci. Excluded from the scoreable denominator. Previously produced a false confident-reference call. |
| `rs80359550` (BRCA2) | dosage-only | Correct variant class (deletion); no fabricated allele string. |
| `rs8176719` (ABO O-determinant) | CONFIDENT_REF, dosage 0 | Coordinate confirmed against Ensembl REST: `-/C`, insertion, GRCh38 9:133257522-133257521. Promoted from `partial` to `validated` **as an insertion**; the coordinate-validation gate itself is unchanged and still rejects all 7 unresolved entries. |

---

## Level 2 — Pipeline integration

Full production pipeline, genome only, no AI tier, no clinical context supplied.

| | No mask | With mask |
|---|---|---|
| Runtime | 194.6 s | 190.4 s |
| Variants matched | 123 | 123 |
| Risk alleles | 77 | 77 |
| ClinVar P/LP | 1 | 1 |
| Actionable / carrier | 0 / 0 | 0 / 0 |
| Findings reaching economics | 21 | 21 |
| Reconciled pathways | 0 | 0 |
| Y-DNA / mtDNA | Unknown | Unknown |
| Report consistency | 0 errors, 4 warnings | 0 errors, 4 warnings |

**The mask changed no analytical output.** A line-by-line diff of the two runs
differs only in the two lines announcing that the mask was installed.

This is a real and somewhat uncomfortable finding, and it should not be
smoothed over: locus-level callability improved from 169 to 408 scoreable loci,
and **none of that reached a single downstream module**. Confirming that a
locus is homozygous reference removes a false "untested" state; it does not
create a finding. The economics is driven by variants present in the callset.

### ABO — still unresolved, and why

Four ABO discriminating loci now resolve (`rs8176746` GG, `rs8176747` CC,
`rs8176743` CC, `rs7853989` GG) and FUT2 `rs601338` is an explicit AA call
(non-secretor). ABO still does not type, for one specific reason:

`rs8176719`, the O-allele frameshift, is an **insertion**. Its evidence is
`dosage = 0` — zero copies of the inserted base — and no allele string,
because a two-character genotype cannot spell a length change and fabricating
one is what produced the BRCA2 defect above. `wellness/blood_type.py:88` reads
`resolve_locus(...).genotype`, so it cannot consume dosage-only evidence.

Without the O determinant, **O cannot be separated from A**, and refusing to
type is correct. The blocker is a consumer that reads only allele strings, not a
missing coordinate and not a validation gate. No gate was loosened.

### Y-DNA and mtDNA

Both **Unknown**, correctly: the benchmark covers chr1–22 only. These are
labeled *not assayed by this benchmark*, never *technically produced* and
never *truth-validated*.

### WGS-specific paths

**None exercised.** `metadata.input_type` is `wgs`, but 0 of 21 findings
carry `is_wgs_only`. "We ran a WGS benchmark end to end" is supportable;
"the WGS-specific value path was exercised" is **not**.

---

## Level 3 — Production qualification distribution

Read directly from `qualified_economics` in the run payload, not inferred.

| Status | Count | Share |
|---|---|---|
| UNRESOLVED | 33 | 91.7% |
| REFUSED | 3 | 8.3% |
| EVIDENCE_QUALIFIED | **0** | 0% |
| PARTIALLY_SUPPORTED | 0 | 0% |
| ASSUMPTION_DRIVEN | 0 | 0% |
| SYNTHETIC | 0 | 0% |
| LEGACY_UNQUALIFIED | 0 | 0% |
| **Bookable** | **0** | |
| **Headline-eligible** | **0** | |

**36 results. Zero valuations published.**

That is the result, and it stays the result. The engine processed a real
benchmark genome and declined to publish a single dollar figure because every
result failed at least one evidence gate. Weakening a gate to improve this
number would destroy the only thing it demonstrates.

### Fail-closed examples (verbatim reasons)

- *"comparator is unresolved — no usual-care arm is modeled for curated PGx
  rows; the entry prices an averted event, not the counterfactual"*
- *"no registered survival evidence on any pathway"* — the survival-evidence
  registry is empty in production, so ΔLY is unavailable rather than assumed
- *"clinical_state is unresolved"* — genome-only input, no clinical context
- **PREVENT refusal:** the risk equation is verified but its economic linkage
  is not; three chain links are unevidenced (no risk-reclassification analysis,
  an unregistered threshold, and relative-to-absolute composition assumed)

### Legacy / unqualified model output — reported separately

The run also emits `expected genome value ≈ $1,148`, `chip→WGS marginal ≈ $0`,
and a modeled net benefit of $5,937. **None of these is evidence-qualified.**
They come from the legacy value-of-information path, which predates the
qualification contract. They must never be presented as validated economics.

---

## Participant-default audit

Fields that look participant-specific but are engine fallbacks. HG002 supplied
none of them.

| Field | Displayed | True source | Public? |
|---|---|---|---|
| `current_age` | 35.0 | `value_of_information.py:1901` `_resolve_age(default=35.0)`; no `--age` passed | **No** |
| `wealth_base` | 60000 | `value_of_information.py:2409` `analyze_utility(wealth=60_000.0)` | **No** |
| `ancestry_used` | European | `reproductive_value.py:303` signature default | **No** |

These are excluded from public-safe outputs unless explicitly labeled
`MODEL_DEFAULT` in a separate assumptions section. They are never presented as
HG002 attributes. No clinical history, labs, medications, family history or
reproductive context was supplied; missing stayed missing.

---

## Limitations

- Truth validation covers **benchmark-defined regions only** (chr1–22, inside
  the high-confidence BED). 9 requested loci fall outside truth scope.
- **Technical validation is not clinical validation.** Nothing here establishes
  clinical efficacy, causal benefit, survival benefit, or economic effect.
- Model coverage is incomplete; not every pathway has survival evidence.
- Unresolved results are retained as unresolved by design.
- Upstream authenticity of the downloaded files is **unverified** — the release
  publishes no checksums.
- The single genuine array/benchmark discordance at CYP2D6 is **resolved against
  the array**: GIAB's assembly-derived Q100 v5.0q benchmark — independent of
  short-read mapping, and so not subject to the same failure mode — makes the
  same G/G call as v4.2.1. CYP2D7 homology is documented to produce spurious
  heterozygous array calls. It stays recorded as a discordance; the array is the
  side that is wrong.
- Truth lookup is exact-position, so a left-aligned indel record offset from the
  registry position would be read as hom-ref. This affects no number reported
  here — every cross-assay scoreable locus is an SNV — but it will matter as
  soon as indels become scoreable.

---

## Reproducibility

```bash
python3 cli.py <benchmark.vcf.gz> \
  --callable-regions <high-confidence.bed> \
  --callable-regions-assembly grch38 \
  --callable-regions-vouch-indels \
  --output report.html --no-ai
```

`--callable-regions` is opt-in. Without it, behavior is unchanged — proven by
regression test. `--callable-regions-vouch-indels` is off by default and is
appropriate only for a mask whose publisher asserts that any small variant not
called inside the region is absent.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
