# Structural variation, copy number, repeat expansions, and screening / cascade economics — opportunity analysis

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-16. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Scope: economic pathways available from 30x short-read WGS in two areas not
covered by `SCREENING-PREVENTION-SCAN.md`, `REPRODUCTIVE-SCAN.md` or the other
scans in this directory.

**Area A** — structural variation, copy number, repeat expansions, mitochondrial
heteroplasmy, pseudogene-confounded loci.
**Area B** — expanded carrier screening, cascade testing, population-vs-cascade
screening, reproductive value.

Two things about method, because they determine what this document is allowed to
say.

1. **Every PMID below was machine-verified** against PubMed `esummary`/`efetch`
   during the writing of this document; the audit block at the end lists all 23
   with journal and year as returned by NCBI. One PMID recalled from memory
   during drafting resolved to an unrelated paper on T-lymphocyte engineering
   and was discarded. Nothing here is cited from recall.
2. **Every quantity is labeled by how it was obtained**: `[PUB]` published and
   quoted from the source abstract, `[CODE]` measured or declared in this repo
   with a line reference, `[DERIVED]` computed in this document from stated
   inputs and shown so it can be checked, `[UNSOURCED]` not established, with
   the document that would settle it named.

**Price years.** Almost no abstract states a cost year. Publication year is not
a price year. Where the price year is in the Methods or an appendix I have not
read, the row says so and names the document. This is deliberate and it is not
laziness: guessing "2019 USD" from a 2019 paper is precisely the error this
project's audit history warns about.

---

## Three premises corrected before anything is ranked

### 1. The brief's prior on SMN1 does not survive this repo's own measurements

The brief calls SMN1 copy number "the strongest single candidate". On **economic
magnitude** that is right. On **analytic validity today** it is wrong, and
mandate 3 says a locus that cannot be called reliably has no economic pathway
regardless of clinical importance.

`core/reads.py` measured the locus on **GIAB HG002** (NIST novoalign, 300x,
GRCh38 — a public reference sample) `[CODE]` `core/reads.py:34-42`:

| locus | reads | mean MQ | MQ0F | %MQ>=50 | raw depth |
|---|---|---|---|---|---|
| CYP2D6 | 6,843 | 66.9 | 0.000 | 92.9% | 221.8 |
| SMN1 | 9,948 | 42.4 | 0.000 | 32.2% | 50.5 |

Now apply this repo's own usability gate, `verdict()`
`[CODE]` `core/reads.py:190-214`, whose first branch is at `:207`:

```
if self.mq50_frac < 0.50:
    return "unusable"
```

SMN1's `mq50_frac` is 0.322. **SMN1 returns `unusable` under the gate this
repository already wrote**, and the docstring states that this single condition
is depth-independent `[CODE]` `core/reads.py:196-198`: *"MAPPABILITY IS THE MQ
FRACTION; DEPTH IS A SEPARATE STATEMENT... Where the aligner cannot decide which
copy a read came from, the locus is unusable at any depth."*

So SMN1 does not fail at 30x because 30x is thin. It fails on mappability, and
it would fail identically at 300x — which is exactly what the 300x measurement
shows.

`risk/carrier.py:612-630` already reached this conclusion and is the in-repo
authority `[CODE]`: SMA carrier status *"is SMN1 exon 7 COPY NUMBER (1 copy vs
2), which no single-position genotype represents"*; the discriminating base
c.840C>T *"falls inside a hom-ref block carrying no allele depths"*; and *"the
SMN1/SMN2 depth ratio is not a partial substitute -- SMN2 copy number itself
varies 0-4 in the population, so the ratio is not identifiable."*

**A measurement discrepancy I am flagging rather than resolving.**
`core/reads.py:34-42` reports SMN1 mean MQ 42.4 with MQ0F 0.000.
`risk/carrier.py:617-619` reports *"mapping quality at the locus measures 21-22
with MQ0F 0.17-0.26"*. These are different alignments of different samples, and
`core/reads.py:47-53` warns that exactly this happens — *"BWA-MEM emits MQ 0 for
multi-mappers far more readily than novoalign"*. Separately,
`BAM-FIRST-AUDIT.md:90` summarizes the measurement as "15.8x effective in 300x
file" while the underlying raw depth at SMN1 is recorded as 50.5x in a file
described as 300x. I am not reconciling these by invention. Both are reported as
found; the file-level baseline used for SMN1 is `[UNSOURCED]` and the
`depth_profile` call site would settle it.

**Verdict on SMN1 as an economic pathway today: NONE.** Not "small" — none. The
gate refuses the locus, and the caller that would change that is not wired in:
`core/capabilities.py:176` declares Complex loci `UNSUPPORTED` with
`detection="SMN1/SMN2 and PMS2 have depth telemetry only"` `[CODE]`, and
`SMNCopyNumberCaller` appears in `core/caller_licensing.py:103` as a **licensing
dependency entry, not an integration** `[CODE]`.

This is a contingent pathway with two named preconditions, not a candidate.

### 2. The repo has already forbidden a structural-variant economic calculator

This is the single most important constraint on Area A, and it reframes the
whole area. `core/sv_identity.py:24-29` `[CODE]`:

> ECONOMICS DELIBERATELY ABSENT. There is no SV economic calculator here and
> there must not be one. Once an SV resolves to the same clinical consequence as
> an SNV -- a loss-of-function BRCA1 allele is a loss-of-function BRCA1 allele
> however it arose -- it goes to the same pathway and the same engine. Two
> genomic findings, one economic benefit.

Consequence: **the economic question for SV/CNV is not "what is a new pathway
worth" but "what fraction of people who should reach an existing priced pathway
are currently missed".** That is an *ascertainment yield* question on an
existing `coi_key`, not a new anchor.

This aligns with the discriminating test `SCREENING-PREVENTION-SCAN.md` §6 took
from `econ/double_counting.py:561-563` — a candidate is additional only if it
needs a **new `coi_key`**. Exon-level CNV in BRCA1 / LDLR / MSH2 needs **no new
`coi_key`**. It is therefore not an additional pathway; it is a correction to the
denominator of an existing one. Anything proposing otherwise would double-count
against `coi_breast_ovarian`, `coi_mace` or `coi_colorectal`.

`core/sv_identity.py:17-23` also supplies the rule that stops the cheap version
of this: *"Overlapping a gene is NOT identity... a deletion overlapping BRCA1 !=
a pathogenic BRCA1 deletion."*

**The SV path is built and unreachable, which is the precise state.** Not
"absent", and not "working":

- `core/sv_identity.py:371` defines `resolve_sv_finding(...) -> ResolvedGenomicFinding`,
  structurally parallel to the resolvers in `core/modality_resolvers.py` `[CODE]`.
  There is no SV entry point *in* `modality_resolvers.py` — the analogue lives in
  its own module.
- `StructuralVariantPayload(` is constructed at `core/sv_identity.py:414` — i.e.
  in non-test code — but **every caller of `resolve_sv_finding` / `SvIdentity(` /
  `parse_sv_vcf` is a test** `[CODE]`. Nothing in production reaches it.
- `interpret/sections.py:166-171` states this correctly and without illusion
  `[CODE]`: *"core/sv_identity.py exists and parses synthetic VCFs, but has no
  production importer: no SV callset is read, so no SV may be reported present
  OR absent"*. `core/capability_matrix.py:133-146` agrees
  (`detection=UNSUPPORTED`, `economic_modeling=UNSUPPORTED`).

One stale *string*, narrower than I first judged it: `core/capabilities.py`
carries `identity="no SV identity model exists yet"` `[CODE]`, which the
existence of `core/sv_identity.py` contradicts. But `core/capability_matrix.py`
and `interpret/sections.py` both describe the real state accurately, so this is a
single out-of-date sentence in one of two capability registries — **not** a
systemic confusion, and not a finding I want to inflate. It is a small
documentation defect.

**The named blocker for A1 and A3, which is worth more than the rest of this
premise.** `core/sv_identity.py:141` declares `DOSAGE_SENSITIVE_CNV` and
`:112-115` declares `VALIDATED_INTERVAL_MATCH` (*"a recurrent microdeletion
syndrome region, for instance"*) — but **neither is populated**. There is no
coordinate table, no interval registry, no dosage map `[CODE]`.
`core/capability_matrix.py:156-158` states the consequence exactly:

> limitation="dosage-sensitivity is a required declaration and is not
> populated, so a whole-gene duplication resolves to
> WHOLE_GENE_DUPLICATION rather than a consequence"

So the blocking artifact for both CNV candidates is nameable and specific: **a
populated dosage-sensitivity declaration (per gene) and a validated recurrent
interval registry (per syndrome).** ClinGen's dosage-sensitivity curations are the
obvious external source; no copy exists in this repo and I have not verified its
license or content, so it is `[UNSOURCED]` here.

### 3. Repeat-expansion and mitochondrial *economics* are already refused, by a test-pinned decision

`econ/eligibility_surfaces.py:92-103` `[CODE]` registers both
`core.modality_resolvers.MitoResolution.may_carry_value` and
`core.modality_resolvers.RepeatResolution.may_carry_value` as
`SurfaceDisposition.RETIRE`, `decides_economics=False`, each
`reinterpreted_as="clinical: ..."`, and each `pinned_by=`
**`test_modality_booleans_are_clinical_not_economic`**.

Independently verified: **no module under `econ/` mentions HTT, FMR1, DMPK,
C9orf72, Huntington, fragile X, FXTAS or FXPOI.** There is no COI anchor for any
repeat-expansion condition `[CODE]`, verified by grep over `econ/`.

So proposing repeat-expansion or mitochondrial *economics* is not filling a gap —
it is overturning a decision this repo made and pinned with a test. Any such
proposal must argue against that test by name. None of my recommendations do.

---

## The Area A discriminator: *detected* is not *sized*

The reusable test for every repeat locus, and the reason several of them have no
economic pathway even in principle.

Chintalaphani et al. 2021, Acta Neuropathol Commun (PMID 34034831) `[PUB]`:
*"established short-read NGS platforms (e.g., Illumina) are unable to genotype
large and/or complex repeat expansions"*, and established diagnostic technique
remains repeat-primed PCR and Southern blot. The operative qualifier is **"large
and/or complex"** — short reads are not uniformly blind, they are blind above a
size and blind to motif complexity.

Two distinct capabilities follow, and the economics needs the second:

- **Detection** — "there is an expansion here", from anchored in-repeat reads.
  Possible for many loci without knowing the size.
- **Sizing** — "the allele is N repeats, CI [lo, hi]", against a threshold.

`core/modality_resolvers.py:163-208` already encodes that the finding is *"a
COUNT with a confidence interval, against a threshold"* `[CODE]`, and
`resolve_repeat_locus` sets `expanded = None` when the CI straddles the
pathogenic threshold `[CODE]` `:199-208`. **The engine's own data model requires
a size, so detection alone cannot produce a finding, let alone value.**

**Read-length arithmetic** `[DERIVED]`. Inputs: motif and threshold from
`REPEAT_LOCI` `[CODE]` `core/modality_resolvers.py:136-152`; read length assumed
2x150 bp, the common Illumina WGS configuration — **this document does not source
the read length from the repo, and it is an assumption, not a measurement.** A
tract must fit within a read (with flanking anchor) to be spanned and sized.

| locus | motif | pathogenic threshold `[CODE]` | tract at threshold | spans a 150 bp read? |
|---|---|---|---|---|
| HTT | CAG (3) | 40 | 120 bp | yes, marginally |
| ATXN1 | CAG (3) | 39 | 117 bp | yes, marginally |
| DMPK | CTG (3) | 50 | 150 bp | at the limit |
| C9orf72 | GGGGCC (6) | 30 | 180 bp | no |
| FXN | GAA (3) | 66 | 198 bp | no |
| FMR1 | CGG (3) | 200 | 600 bp | no, by 4x |

The arithmetic is only a necessary condition. It says nothing about GC content
(C9orf72 GGGGCC and FMR1 CGG are both severely GC-rich and PCR/sequencing-biased),
somatic instability, or motif substitution. It is sufficient to establish the
*negative* cases, which is what it is used for here.

### Analytic-validity verdict per locus — Area A

"Declared" means the locus is in `REPEAT_LOCI` `[CODE]`. Note the distinction the
brief asked for: **declared-but-not-callable and not-declared-at-all are
different findings.**

| locus | declared in repo? | detection from 30x | **sizing** from 30x | analytic verdict | economic pathway |
|---|---|---|---|---|---|
| **HTT** (CAG) | yes `[CODE]` | plausible | plausible at threshold | **CALLABLE-MARGINAL** — threshold tract fits a read | **NONE, and correctly so.** Huntington is untreatable; predictive testing value is informational/reproductive, and the repo refuses repeat economics (premise 3) |
| **ATXN1** (CAG) | yes `[CODE]` | plausible | plausible **for size, but size is not sufficient here** | **CALLABLE-MARGINAL WITH A SEQUENCE CAVEAT** — `core/repeat_calls.py:243` already records *"CAG, with CAT interruptions that alter pathogenicity"* `[CODE]`, so a correct count can still carry the wrong interpretation | NONE — no therapy, no management change |
| **DMPK** (CTG) | yes `[CODE]` | plausible | **NO** for expanded alleles | **NOT SIZEABLE** — congenital DM1 runs to thousands of repeats | NONE. Cardiac-conduction surveillance in DM1 is genuinely actionable, but it requires a *size*, and the size is what short reads cannot give |
| **C9orf72** (GGGGCC) | yes `[CODE]` | plausible | **NO** — 180 bp at threshold, expansions run to hundreds–thousands | **NOT SIZEABLE** | NONE. No preventive therapy; disclosure harm is real and unquantified |
| **FXN** (GAA) | yes `[CODE]` | plausible | **NO** — 198 bp at threshold | **NOT SIZEABLE** | NONE |
| **FMR1** (CGG) | yes `[CODE]` | plausible | **NO** — full mutation >600 bp, 4x over a read | **NOT SIZEABLE** | **NONE — see the cross-scan contradiction below** |
| **RFC1** (AAGGG) | **NOT DECLARED** — one occurrence repo-wide, and it is *inside a string describing ExpansionHunter's catalog*, not this repo's `[CODE]` `core/capability_matrix.py:234-236`. "CANVAS" has **zero** occurrences repo-wide | **NO** | **NO** | **NOT ASSESSABLE.** Biallelic *intronic* expansion with a **motif substitution** (reference AAAAG → pathogenic AAGGG) — a size-**plus-sequence** problem, not a size problem (PMID 34034831, PMID 37621409) `[PUB]` | NONE |
| other ataxia loci (ATXN2/3/7/8OS/10, CACNA1A, TBP, ATN1) | **NOT DECLARED** — same single capability string; the engine cannot name them as its own `[CODE]` | — | — | **NOT ASSESSABLE.** (Two false positives to avoid: `CACNA1A` in `data/snp_database.json` is a *migraine GWAS SNP*, triaged `COMMON_GWAS`, not a repeat locus) | NONE |
| **SMN1 copy number** | n/a (dosage) | gate returns `unusable` `[CODE]` | n/a | **UNUSABLE under this repo's own gate** (`mq50_frac` 0.322 < 0.50), depth-independent. Published route exists (PMID 32066871) but is **not integrated** | **NONE today.** Contingent — see A1 |
| **Recurrent CNVs** (22q11.2, 1q21.1, 16p11.2) | no | **YES — strong** | n/a | **ANALYTICALLY THE STRONGEST ITEM IN AREA A.** 100% sensitivity/specificity vs CMA for previously characterized CNVs at **5x** low-pass WGS (PMID 32344035) `[PUB]`. Not depth-limited at 30x | Weak — see A3 |
| **Exon-level CNV** in BRCA1/2, LDLR, MSH2 | no | **YES** | n/a | **CALLABLE** (same depth logic; PMID 32344035, PMID 35085778) | **Yield correction on an existing `coi_key`, not a new pathway** — see A2 |
| **Mitochondrial heteroplasmy** | yes (resolver) | no calling chain `[CODE]` | n/a | **NOT ASSESSED.** Depth is *not* the binding constraint (~135,000x raw mtDNA `[CODE]` `BAM-FIRST-AUDIT.md:86`); the constraints are the absent NUMT-filtered calling chain and the 1000x floor in `resolve_mito_variant` `[CODE]` | **CLINICAL ONLY** — already the repo's pinned position (premise 3) |
| **CYP21A2** (CAH) | no — **and missing from the repo's paralog list** | poor | n/a | **NOT ASSESSABLE from 30x short read.** Pseudogene CYP21A1P plus recurrent gene conversions and chimeric alleles (PMID 42006261) `[PUB]`. **See the defect below — this row is worse than "absent"** | NONE |
| **PMS2** | no | poor | n/a | **NOT ASSESSABLE.** `PMS2CL` paralogy; `core/capabilities.py:176` declares depth telemetry only `[CODE]`. Correctly flagged in `_QC_PARALOG_GENES` | NONE as a distinct pathway — Lynch is already priced under `coi_colorectal` |
| **SMN2** modifier | no | gate `unusable` | n/a | **UNUSABLE**, same locus | NONE |

### A defect found while establishing the CYP21A2 verdict

This is not an opportunity and it should be routed as a defect, but it falls
inside Area A's remit so it is recorded here.

The repo's **only** paralog / segmental-duplication gene list is
`_QC_PARALOG_GENES` `[CODE]` `risk/novel_variants.py:857-863` — 17 genes:
RHD, RHCE, CYP2D6, CYP2A6, SMN1, SMN2, PMS2, NEB, GBA, IKBKG, STRC, NCF1, CFH,
CFHR1, CFHR3, HBA1, HBA2. It is consumed by `_technical_qc` `[CODE]` `:866-895`,
which appends an **advisory** warning — *"paralogue- or pseudogene-rich locus:
short reads mismap between near-identical copies, which produces false variant
calls"* — and **does not suppress, veto or re-grade the call**.

**CYP21A2 is not in that list.** Meanwhile it *is* present as a self-declared tag
SNP: `data/snp_database.json:4580-4586` carries `"gene": "CYP21A2"`,
`"name": "21-hydroxylase deficiency proxy"`, and the reconciliation data grades
rs6467 `STRAND_COMPLEMENT` — *"breaks the documented plus-strand REF contract and
misleads readers"* — with `data/multiallelic_intent.tsv:239` recording
`INTENT_UNKNOWN`, `LOW`, `IDENTITY_PARTIAL` `[CODE]`. `CYP21A1P`, the pseudogene
that causes the confounding, has **zero occurrences repo-wide** `[CODE]`.

So the one locus in Area A where pseudogene confounding is most severe is the one
locus carrying a "proxy" SNP for the disease and **no paralog flag at all**. The
two-line fix (add CYP21A2 to `_QC_PARALOG_GENES`) is not the interesting part;
the interesting part is that the advisory list is the only paralog control in the
repo and it is advisory. Note also that the repo **ships no segmental-duplication
mask** — `core/reads.py:522-526` says so explicitly and substitutes an empirical
`mq50_frac >= 0.90` window filter, *"an empirical proxy for a segdup mask, not a
mask"* `[CODE]`.

**The inversion worth stating plainly.** Analytic validity and economic magnitude
run in *opposite* directions across Area A. Recurrent CNVs are the most reliably
callable thing in the area and have the weakest economic case. SMN1 has the
largest and best-published downstream economics and is the least callable. Any
ranking by headline dollar value would invert the ranking by defensibility, which
is why mandate 5 exists.

### The cross-scan contradiction: FMR1

`REPRODUCTIVE-SCAN.md` ranks **"FMR1 premutation, dual-arm"** as its candidate 2,
classed **"READY (structure)"**. That scan applied no analytic-validity gate.

FMR1 premutation is 55–200 CGG `[CODE]` `core/modality_resolvers.py:142-143`;
full mutation is >=200, i.e. >600 bp of CGG. The reproductive arm needs the
**size**, because premutation-versus-full-mutation and the premutation's position
in the 55–200 window are what determine transmission risk and FXPOI/FXTAS risk.
That is precisely the quantity short reads cannot deliver (PMID 34034831) `[PUB]`,
and the repo's own resolver will return `expanded = None` whenever the CI
straddles the threshold `[CODE]`.

**FMR1 is not READY at any level from a 30x short-read callset, including
structurally.** The structure cannot be exercised because its required input does
not exist. The two scans should be reconciled; I am flagging the contradiction,
not editing that document.

Additional constraint the reproductive scan did not have: AGG interspersion,
which modulates transmission risk, is a *sequence* property inside a GC-rich
tract — strictly harder than sizing.

### Licensing: the constraint on Area A that is not about biology

Every tool that would unlock Area A is registered in
`core/caller_licensing.py` `[CODE]` with the same two-state pattern — permissive
at the pinned version, **restricted upstream**:

| tool | purpose | pinned license | upstream |
|---|---|---|---|
| `SMNCopyNumberCaller` v1.1.2 | SMN1/SMN2 copy number | Apache-2.0 `PERMISSIVE` | PolyForm `RESTRICTED` |
| `ExpansionHunter` v5.0.0 | repeat expansion calling | Apache-2.0 `PERMISSIVE` | PolyForm `RESTRICTED` |
| `Cyrius` v1.1.1 | CYP2D6 star/structural | Apache-2.0 `PERMISSIVE` | PolyForm `RESTRICTED` |
| `Manta` v1.6.0 | SV calling | GPL-3.0 `COPYLEFT_WITH_OBLIGATIONS` | PolyForm `RESTRICTED` |

The recorded PolyForm bar is: *"The grant excludes distributing the software or
making changes or new works based on it, for every user including noncommercial
ones."* `[CODE]` `core/caller_licensing.py:85-87`.

**The divergence is between a tag and a branch, which is the part that matters
operationally**: ExpansionHunter is Apache-2.0 at tag v5.0.0 and PolyForm Strict
on master `[CODE]` `core/capability_matrix.py:248-257`, also recorded in
`docs/evidence/RESEARCH-DECISION-LOG.json:140-141`.

**None of these tools is invoked.** ExpansionHunter has no `subprocess` call, no
binary invocation and no output parser wired; `core/capability_matrix.py:258`
records `implementation_status="not started"` `[CODE]`. What *does* exist is a
designed, unwired adapter: `core/repeat_calls.py` defines `RepeatCall`,
`RepeatCallStatus` and per-locus `RepeatLocusRule` bands, described at
`core/capability_matrix.py:240-243` as *"DESIGNED, not wired"* `[CODE]`. So the
integration cost for the repeat path is lower than a standing start — the
interface is specified — and the license question is the live one, not the design
question.

**Which bar actually bites here, stated precisely.** The PolyForm bar is on
*redistribution and derivative works*, not on *running the tool locally*. For a
local-first engine that shells out to a separately-installed binary and publishes
only its own code, the bar on **running** does not bite. What does bite:

1. **Bundling** a caller into a distributable artifact — barred upstream.
2. **Vendoring or patching** caller source — barred upstream ("new works").
3. **Version pinning becomes a license decision, not a maintenance one.** The
   permissive grant exists only at the pinned version. A routine dependency bump
   silently moves the project into the restricted bucket. `caller_licensing.py`
   already flags this for Manta: *"Relicensed only recently, so a routine bump is
   a live hazard."* `[CODE]`
4. Manta's GPL-3.0 at pin is usable but *"distributing a bundled binary triggers
   source disclosure on the combined work"* `[CODE]`.

This is a real constraint on the *deployment* of Area A and it is unaddressed
elsewhere in this directory. It is not a reason to abandon Area A; it is a reason
the integration work has a legal review attached to it.

---

## Table A — Area A ranked by defensibility

Ranked by defensibility, not headline value, per mandate 5. Note that the top
row is a *correction*, not a new pathway — which is the honest answer to Area A.

| # | Candidate | Analytic validity | Beneficiary | New `coi_key`? | Class | Countervailing harm | Ancestry / scope |
|---|---|---|---|---|---|---|---|
| **A1** | **Exon-level CNV yield on already-priced anchors** (BRCA1/2, PALB2, LDLR, MSH2/MLH1/MSH6) — raises the *count* of people reaching an existing pathway | **CALLABLE** at 30x `[PUB]` PMID 32344035, 35085778. **But no SV callset is ingested** `[CODE]` `interpret/sections.py:166-171` | individual | **NO** — reuses `coi_breast_ovarian`, `coi_mace`, `coi_colorectal` | **READY as a yield/ascertainment correction. NOT a new pathway** — `core/sv_identity.py:24-29` forbids that. Two named prerequisites: an SV **importer**, and a populated **dosage-sensitivity declaration** `[CODE]` `core/capability_matrix.py:156-158` | VUS burden: in the source clinical cohort, P/LP 17.2% and VUS 17.2% — **a 1:1 VUS-to-pathogenic ratio** `[PUB]` PMID 32344035. Every added CNV finding brings ~1 VUS | Large-rearrangement share of pathogenic alleles is **ancestry- and gene-dependent** and is `[UNSOURCED]` here. A gene-level, ancestry-stratified LGR fraction is required before any yield multiplier is registered |
| **A2** | **SMN1 copy number** — *contingent*, two named preconditions | **UNUSABLE today** under `core/reads.py:207` `[CODE]`. Published route PMID 32066871 `[PUB]`: 99.8% SMN1 CN concordance, **carrier recall 97.8%**, precision 100%, in 12,747 genomes; pan-ethnic carrier frequency 2% | **prospective child** (`ValueMechanism.REPRODUCTIVE` → `prospective_child`) — **never the individual** | reuses the reproductive arm; **no** new personal-health key | **BLOCKED → NEEDS INTEGRATION + LICENSE DECISION.** Not READY | The 2+0 silent-carrier ceiling is **irreducible and biological**: it caps *every* method including MLPA. False reassurance is the harm, and it is ancestry-patterned (below) | **The strongest equity finding in this document** — see the ancestry box |
| **A3** | **Recurrent CNVs** (22q11.2, 1q21.1, 16p11.2) | **STRONGEST in Area A** — 100% vs CMA at 5x `[PUB]` PMID 32344035. But **no named syndrome exists anywhere in the repo** `[CODE]`: `VALIDATED_INTERVAL_MATCH` (`core/sv_identity.py:112-115`) is an unpopulated enum rung with no interval registry behind it | individual | **YES** — would need one | **NOT_SUPPORTABLE as economics today.** Management recommendations exist and are current `[PUB]` PMID 36729053 (children), 36729052 (adults) — but no US CEA was established, and no COI anchor exists. **Scope precision:** the two guidelines I verified are **22q11.2-specific**. For **1q21.1 and 16p11.2 the clinical-actionability evidence is `NOT YET INVESTIGATED`** — they share 22q11.2's analytic validity and its missing-registry blocker, but they must not inherit its guideline | Variable and incomplete penetrance in *population*-ascertained carriers, versus the clinically-ascertained cohorts the guidelines describe. This is the same ascertainment trap `gene_anchors.py` documents for PALB2. Plus the 1:1 VUS ratio | An unselected adult reaching 30x WGS is, for severe 22q11.2, largely **already diagnosed** — so incremental yield in this engine's population is small and is `[UNSOURCED]` |
| **A4** | Repeat expansions, **all six declared loci** | HTT/ATXN1 marginal; DMPK/C9orf72/FXN/FMR1 **not sizeable** | — | — | **NOT_SUPPORTABLE.** Blocked twice: analytic (sizing) and institutional (`test_modality_booleans_are_clinical_not_economic`) | Predictive disclosure for untreatable adult-onset disease (HTT, C9orf72) is a plausible net *harm* and is `[UNSOURCED]` | — |
| **A5** | Mitochondrial heteroplasmy | **NOT ASSESSED** — no NUMT-filtered chain `[CODE]` | individual | — | **NOT_SUPPORTABLE — clinical only.** Already the repo's pinned position `[CODE]` `econ/eligibility_surfaces.py:92-97` | Blood heteroplasmy *"bounds neither the affected tissue nor the clinical severity"* `[CODE]` `core/modality_resolvers.py:68-74` — the tissue caveat is already written | Maternal inheritance makes the beneficiary set genuinely different (mother, siblings, all maternal relatives) — a fourth beneficiary the ledger has no member for |
| **A6** | CYP21A2 / CAH | **NOT ASSESSABLE** `[PUB]` PMID 42006261 | prospective child | — | **NOT_SUPPORTABLE** | — | CAH carrier frequency varies by order of magnitude by ancestry; moot while the locus is uncallable |
| **A7** | PMS2 as a distinct pathway | **NOT ASSESSABLE** `[CODE]` | individual | **NO** — `coi_colorectal` exists | **NOT_SUPPORTABLE and would double-count** | — | — |

### The ancestry box — SMA, and why one "negative" is not one negative

Sugarman et al. 2012, Eur J Hum Genet, n=72,453 (PMID 21811307) `[PUB]`:

| population | carrier frequency | **detection rate** |
|---|---|---|
| US pan-ethnic | 1/54 | **91.2%** |
| Caucasian | 1/47 | **94.8%** |
| African American | 1/72 | **70.5%** |

Pan-ethnic SMA incidence 1/11,000 `[PUB]`.

Cross-check, and a rare positive result for this repo: `_RECESSIVE_CARRIER_FREQ["SMN1"]`
`[CODE]` `risk/family_planning.py:540-543` carries European 0.021 (= 1/47.6) and
African American 0.014 (= 1/71.4). These match Sugarman's 1/47 and 1/72. **This
parameter is genuinely traceable**, unlike the 65%-invented baseline the prior
audit found. The Ashkenazi Jewish, East Asian and Hispanic entries are of the
right magnitude but their per-group published values are in the paper's tables,
not the abstract — `[UNSOURCED]` at this level of verification; the tables of
PMID 21811307 would settle them.

**Residual carrier risk after a negative SMN1 dosage result** `[DERIVED]` —
standard Bayesian post-test risk, inputs above, formula shown so it is checkable:

```
residual = prior x (1 - detection) / (1 - prior x detection)

Caucasian:         0.02128 x 0.052 / (1 - 0.02017) = 0.00113  ~= 1/886
African American:  0.01389 x 0.295 / (1 - 0.00979) = 0.00414  ~= 1/242
```

**A negative SMA carrier result carries ~3.7x more residual risk in an African
American patient than in a Caucasian patient.** The same report sentence means
materially different things. Any SMN1 pathway that reports a single
ancestry-agnostic "negative" is not merely imprecise — it is differentially
misleading, and the direction of the error falls on the group already worse
served. This is quantified, published, and it is the strongest reason to gate
SMN1 on ancestry-stratified residual risk rather than on a boolean.

Note the two ceilings are **separate and both real**: 97.8% analytic carrier
recall `[PUB]` PMID 32066871 is a *method* property; 70.5–94.8% detection
`[PUB]` PMID 21811307 is a *biological* ceiling from 2+0 silent carriers that no
method escapes. They multiply. Conflating them would overstate performance.

**The quantity that would settle A2, named.** PMID 32066871's abstract does not
state the sequencing depth of its 12,747 genomes. **The accuracy figures
therefore cannot be attributed to 30x on the strength of the abstract.** The
Methods of PMID 32066871 would settle it. Supporting but not substituting:
Halman et al. 2024, Clin Transl Sci (PMID 39123290) `[PUB]` found, for the
paralogous copy-number-bearing CYP2D6 locus, *"rather small differences between
the samples with 20x coverage depth and those with higher depth"* with
degradation *"more evident at lower depths, particularly at 5x"* — evidence that
at a segmental-duplication locus the binding constraint at 30x is the **caller
and the aligner**, not raw depth. That is an analogy across loci, not SMN1
evidence, and it is offered as such. Halman also found that aligner and reference
choice alone produced *"incorrect rare star alleles in several cases"*,
independently corroborating `core/reads.py:47-53` `[CODE]`.

---

## Area B — screening, carrier and cascade economics

### What this section adds that the existing scans do not

`SCREENING-PREVENTION-SCAN.md` and `REPRODUCTIVE-SCAN.md` are repo-forensic and
both close by declaring the external-evidence layer unestablished — the former:
*"a primary-record PMID for any candidate-gene US cost-effectiveness analysis
above"* is not established; the latter: the ACMG Tier 3 list *"No copy exists in
this repo. The ~113 figure is domain knowledge, not a file."*

**This section is that layer.** I do not repeat their repo forensics, and where
my evidence bears on their open items I say which item.

### Documents that close named open items in the other scans

| Open item | Where it is open | Document that would settle it |
|---|---|---|
| ACMG Tier 3 gene list; the ~113 figure has no file | `REPRODUCTIVE-SCAN.md` "Not established" #2 | **PMID 34285390** (Gregg et al. 2021, ACMG practice resource) + **PMID 38814327** (Guha et al. 2024, ACMG laboratory technical standard) `[PUB]`. The tier structure and the frequency threshold are in the body of 34285390, **not its abstract** — I have verified the documents exist and are the right ones; I have **not** verified the ≥1/200 threshold or the 113 count from primary text |
| `cascade_value.expected_reachable_relatives = None`; "assume 3 relatives" forbidden | `SCREENING-PREVENTION-SCAN.md` §3 | **PMID 34782441** (Salikhanov 2022). Its abstract states *"the cost of DNA testing and **the number of invited relatives per LS case** determine the cost-effectiveness ratio"* `[PUB]` — it parameterizes the exact quantity the repo refuses to invent. Swiss, CHF, index case is a CRC patient: **not transportable as-is**, but it is the document |
| LDLR / APOB / PCSK9 penetrance all UNSOURCED on an already-priced anchor | `SCREENING-PREVENTION-SCAN.md` §1 | **PMID 34788414** (Marquina 2022) derived *"Risk of CHD, treatment effects, prevalence, and healthcare costs... from published studies"* for exactly these three genes `[PUB]`. Its input table and supplement are the target |
| SMN1 analytic validity for carrier screening | this document, A2 | **PMID 38814327** — ACMG laboratory technical standard for preconception/prenatal carrier screening `[PUB]` |
| Panel detection rate registered nowhere, so false reassurance cannot be sized | `REPRODUCTIVE-SCAN.md` (ResidualRisk) | **PMID 21811307** supplies it for SMA (91.2% pan-ethnic, ancestry-stratified). **This closes the construct for one gene** and shows the shape the parameter must have: a rate *per ancestry*, not a scalar |

### Table B — screening and cascade pathways, ranked by defensibility

Every row: perspective, price year, comparator, harm, scope. **"Price year: not
in abstract"** means exactly that — the Methods of the named PMID would settle
it, and I decline to guess.

| # | Pathway | Key published result | Perspective | Price year | Usual-care comparator | Countervailing harm — quantified? | Beneficiary | Class |
|---|---|---|---|---|---|---|---|---|
| **B1** | **Population FH screening, young adults** (LDLR/APOB/PCSK9) | Cost-effective **iff per-test cost ≤ AU$250**, ICER **< AU$28,000/QALY**; **cost-saving** societally; 51,790 QALYs gained; discounted 5%/yr `[PUB]` PMID 34788414 | **healthcare AND societal**, both reported | **Not in abstract**; AUD. Methods of PMID 34788414 | Australian current standard of care for heterozygous FH diagnosis | **Not quantified in the abstract.** Statin-era harms are modest but the *labeling* harm in never-expressing carriers is unaddressed | **individual** | **STRONGEST IN AREA B.** Genes already priced in `GENE_ANCHORS`; result is stated as an explicit, falsifiable **cost threshold** |
| **B2** | **Population HBOC screening, unselected women** | **Age drives everything**: age 30 ICER **$87,700**/QALY (78% CE at $100k); age 45 ICER **$268,200** (**0%** CE at $100k). 288 vs 97 QALYs/100,000 `[PUB]` PMID 33119106 | direct medical costs (US) | **Not in abstract**; USD. Methods of PMID 33119106 | **family-history-based testing** — *not* "no screening" | **YES, QUANTIFIED, AND IT FLIPS THE SIGN**: a 5% absolute fall in mammography among non-carriers → **−90 QALYs per 100,000** (95% CR −180 to +10) `[PUB]` | **individual**, with relatives in a **separate cascade module** | **READY as a conditional structure.** US, QALY-denominated, explicit comparator |
| **B3** | **Cascade testing for ACMG SF conditions** | Removing cascade moved the HBOC ICER $87,700 → **$92,600** (age 30) and $268,200 → **$354,500** (age 45): cascade is *"a modest improvement"* `[PUB]` PMID 33119106. Swiss Lynch universal+cascade ICER **CHF 65,058**/QALY, CE in ~80% of scenarios `[PUB]` PMID 34782441 | US direct medical (33119106); **Swiss healthcare system** (34782441) | **Not in abstract** (both); USD / CHF | 33119106: family-history testing. 34782441: CRC tumor-based testing then sequencing | Family-disclosure harm; relatives' own autonomy. **Not quantified** | **`relative`** — `ValueMechanism.FAMILY_CASCADE.beneficiary == "relative"` `[CODE]` | **NEEDS_PARAMETER_WORK, and BLOCKED on a live defect** — see the blocker below |
| **B4** | **Expanded carrier screening** | Australia, 300 genes: **cost-saving** vs no screening; **AUD 6,287/QALY** vs 3-condition screening; averts ~1/3 of affected births; AUD 595/couple `[PUB]` PMID 36789890. US, 176 conditions: CE at **<$50,000 per life-year** `[PUB]` PMID 30760891 | 36789890: **health service AND societal**. 30760891: not stated in abstract | **Not in abstract** (both); AUD / USD | 36789890: (1) no screening, (2) **3-condition CF+SMA+fragile X**. 30760891: **minimal screening (CF+SMA)** — neither is "no screening" | **Not quantified.** VUS burden and false reassurance both unaddressed | **`prospective_child`** `[CODE]` | **NEEDS_PARAMETER_WORK.** Two hard caveats below |
| **B5** | Population **Lynch** screening | **Universal germline testing of CRC probands: $996,878 per life-year.** IHC+BRAF→germline $144,117. Best strategy (predictive model→IHC→germline) $35,143 `[PUB]` PMID 25794514 | US; not further stated in abstract | **Not in abstract**; USD | 21 strategies compared head-to-head | — | individual + relative | **NOT_SUPPORTABLE as population screening** — see "recommend against" |

### Two hard caveats on B4 that change how it may be used

**1. Both headline ECS results are measured against a *screened* comparator, not
against nothing.** Schofield's AUD 6,287/QALY is versus **3-condition screening
(CF, SMA, fragile X)** `[PUB]`; Beauchamp's is versus **minimal screening (CF,
SMA)** `[PUB]`. An engine that credits a 30x WGS with the full ECS benefit is
implicitly comparing against *no screening at all* — which is not the published
comparator and which overstates the increment. Two of the three conditions in
Schofield's comparator arm (**SMA and fragile X**) are, per Area A, the two this
engine **cannot call**. The comparator is partly unreachable by this modality:
the increment is neither the published number nor zero, and it is `[UNSOURCED]`.

**2. Beauchamp (PMID 30760891) has two defensibility problems the number does not
show.** Both authors' affiliation is **Myriad Women's Health (formerly Counsyl)**
`[PUB]` — a commercial vendor of the screen being evaluated. And the result is
**cost per life-year, not per QALY** `[PUB]`, so it is not comparable to a
QALY-denominated threshold and must not be placed beside one. Schofield (PMID
36789890) declares no conflicts and reports QALYs; **prefer it.**

**3. Schofield's ICER is conditional on value-laden uptake parameters that are
stated in the abstract**: 50% RCS uptake, 59% IVF/PGT, 90% prenatal diagnosis,
and **50% elective termination of affected pregnancies** `[PUB]`. The "averted
affected birth" benefit is a direct function of that last figure. This is not a
technical parameter and it cannot be imported silently.

### Reproductive value, and the guideline that constrains it

The engine treats the reproductive arm as accruing to a **prospective child** and
reports it separately `[CODE]` `econ/value_mechanism.py`. Area B evidence
independently supports that separation:

Gregg et al. 2021, ACMG (PMID 34285390) `[PUB]`: **"Reproductive decision making
is the established metric for clinical utility of population-based carrier
screening."**

The guideline's own utility metric is *informed reproductive decision-making* —
not averted cost and not averted births. An engine that prices the reproductive
arm as averted lifetime cost is measuring something the governing guideline does
not name as the utility. That does not make averted cost wrong, but it means the
reproductive arm's headline cannot be presented as the guideline-endorsed benefit.
It is a strong argument for keeping the arm separate and labeled, which the
engine already does.

### The blocker on B3, stated explicitly as required

`SCREENING-PREVENTION-SCAN.md` §3 found that `econ/value_of_information.py:1872-1900`
computes relative-accruing cascade value by multiplying **individual-arm NMB**,
with `_n_relatives = 3` hard-coded and two of five links silently set to 1.0 —
while `econ/cascade_value.py:15-24` forbids exactly that.

**B3 is conditioned on that being reconciled first.** Registering any new cascade
pathway on top of the live violation would compound it, and mandate 4 — the
separation of individual, relative and prospective-child value — is the thing the
violation breaks. Sequence: reconcile `value_of_information.py` against
`cascade_value.py`, *then* parameterize `expected_reachable_relatives` from PMID
34782441, *then* consider B3.

Guzauskas's cascade module `[PUB]` PMID 33119106 also supplies a **ceiling** that
should discipline expectations: cascade moved the ICER by roughly 5% at age 30
($87,700 → $92,600 when removed). Cascade value is real, separately
beneficiary-attributed, and **small**. Any implementation that makes it large is
wrong.

---

## What I recommend AGAINST pursuing

Bluntly, and with the reason each one fails.

1. **Do not pursue an SMN1 economic pathway as a parameter task.** It is an
   *integration and licensing* task wearing a parameter task's clothes. The gate
   returns `unusable` on mappability `[CODE]` `core/reads.py:207`, which no amount of depth fixes.
   Writing carrier economics for SMN1 before the caller is wired in would price a
   finding the pipeline cannot produce — the failure mode this repo's audit
   history is full of. **And do not soften the existing text**:
   `risk/family_planning.py:547-549` says *"consumer chips do not detect it
   reliably"*, which is true and should stay. The tempting edit — "but your WGS
   does" — is **not currently true of this pipeline** and would be the single
   most damaging sentence in the report.

2. **Do not build a structural-variant or CNV economic calculator.**
   `core/sv_identity.py:24-29` forbids it, and the reasoning is correct: an SV
   causing BRCA1 loss-of-function is the same economic event as an SNV doing so.
   A separate calculator double-counts against `coi_breast_ovarian` by
   construction. A1 is a **yield correction**, and must be built as one.

3. **Do not price any repeat expansion.** Blocked twice over: not sizeable from
   short reads for four of six declared loci `[PUB]` PMID 34034831, and
   `decides_economics=False` pinned by
   `test_modality_booleans_are_clinical_not_economic` `[CODE]`. HTT and ATXN1 are
   marginally sizeable and still have **no** economic pathway, because neither has
   a management change to price.

4. **Do not promote FMR1 to READY on the reproductive scan's recommendation.**
   It requires a repeat *size* from a modality that cannot produce one. This is a
   live contradiction between two documents in this directory and it should be
   resolved before either is acted on.

5. **Do not pursue population screening for Lynch syndrome.** This is the
   clearest negative result in the literature I verified: universal germline
   testing of CRC **probands** costs **$996,878 per life-year**, and Barzi et al.
   conclude *"Universal tumor testing and general population screening strategies
   are not cost-effective"* `[PUB]` PMID 25794514. An unselected person reaching
   30x WGS is in a *weaker* position than those probands, not a stronger one —
   the prevalence of Lynch in them is far below 3%. Value at MLH1/MSH2/MSH6/PMS2
   in this engine comes from **cascade from an ascertained proband**, not from
   population ascertainment. Note also this result is cost-per-life-year, so it
   is not directly comparable to the QALY thresholds in B1/B2.

6. **Do not present the HBOC pathway without age-conditioning.** The same genes,
   the same test, and the same guideline give **$87,700/QALY at 30 and
   $268,200/QALY at 45** `[PUB]` PMID 33119106. A single ancestry- and
   age-agnostic BRCA figure is wrong by a factor of ~3 in a direction that depends
   on the user. If the engine cannot condition on age at sequencing, it should not
   report a point estimate here.

7. **Do not pursue 22q11.2 / recurrent-CNV economics yet**, despite it being the
   most *callable* thing in Area A. It needs a new `coi_key`, has no US CEA I
   could establish, carries population-versus-clinic penetrance uncertainty, and
   its incremental yield in already-diagnosed adults is `[UNSOURCED]`. High
   analytic validity is necessary, not sufficient — this row is the cleanest
   demonstration of that in the document.

8. **Do not pursue mitochondrial or CYP21A2 economics.** Mito is pinned
   clinical-only `[CODE]` and its binding constraint is a missing calling chain,
   not depth. CYP21A2 is not assessable from 30x short reads `[PUB]` PMID 42006261.

9. **Do not import Beauchamp's ECS figure as a QALY-denominated result.** It is
   per **life-year** and it is **vendor-authored** `[PUB]`. Use Schofield (PMID
   36789890) instead, and carry its uptake assumptions explicitly.

10. **Do not add cascade value while `value_of_information.py:1872-1900` stands.**
    See B3. Adding to a live violation of the beneficiary separation is worse than
    leaving the gap visible.

---

## Citation audit — all 23 PMIDs machine-verified

Verified via NCBI `esummary` during the writing of this document; journal and year
as returned by NCBI.

| PMID | Year | Journal | Short title |
|---|---|---|---|
| 32066871 | 2020 | Genet Med | SMA diagnosis and carrier screening from genome sequencing data |
| 21811307 | 2012 | Eur J Hum Genet | Pan-ethnic carrier screening / prenatal dx for SMA, >72,400 specimens |
| 31134279 | 2019 | Bioinformatics | ExpansionHunter: sequence-graph-based STR analysis |
| 34034831 | 2021 | Acta Neuropathol Commun | Neurological STR expansion disorders; long-read diagnostics |
| 37621409 | 2023 | Brain Commun | RFC1 in an Australasian neurological disease cohort |
| 33462347 | 2021 | Pharmacogenomics J | Cyrius: CYP2D6 genotyping from WGS |
| 39123290 | 2024 | Clin Transl Sci | Benchmarking PGx genotyping tools; depth-dependent evaluation |
| 32344035 | 2020 | J Mol Diagn | Low-pass genome sequencing vs microarray for CNVs, 409 cases |
| 35085778 | 2022 | Genomics Proteomics Bioinformatics | JAX-CNV: clinical-grade CNV from WGS |
| 36729053 | 2023 | Genet Med | 22q11.2 deletion syndrome — children, updated recommendations |
| 36729052 | 2023 | Genet Med | 22q11.2 deletion syndrome — adults, updated recommendations |
| 42006261 | 2026 | Front Endocrinol | 21-hydroxylase deficiency molecular diagnostic strategies |
| 34285390 | 2021 | Genet Med | ACMG practice resource — AR/X-linked screening, pregnancy/preconception |
| 38814327 | 2024 | Genet Med | ACMG technical standard — preconception/prenatal carrier screening |
| 30760891 | 2019 | Genet Med | 176-condition expanded carrier screen (vendor-authored) |
| 36789890 | 2023 | Genet Med | Population-based expanded RCS, Australia |
| 40240435 | 2025 | Eur J Hum Genet | Population-based expanded RCS, Australia — microsimulation |
| 37489580 | 2023 | Genet Med | Preconception ECS in a universal health care system |
| 25794514 | 2015 | J Natl Cancer Inst | Comparative effectiveness of Lynch screening strategies |
| 34782441 | 2022 | J Med Genet | Swiss universal Lynch screening + cascade testing |
| 33119106 | 2020 | JAMA Netw Open | Population-wide genomic screening for HBOC, US |
| 34788414 | 2022 | Eur Heart J | Population genomic screening of young adults for FH |
| 28391894 | 2017 | J Clin Lipidol | Cascade screening program for FH |
| 31580391 | 2019 | JAMA Oncol | Multigene testing for all patients with breast cancer |
| 37347242 | 2023 | Genet Med | ACMG SF v3.2 (recorded in-repo as `SUPERSEDED_CITATION`) |

Verified-and-listed but **not load-bearing** in any claim above: 40240435,
37489580, 28391894, 31580391, 35085778 (supporting only), 37347242 (context only).

---

## Not established — read this before acting on anything above

1. **The price year of every single Table B row.** No abstract stated one. Each
   row names the PMID whose Methods would settle it. Until then no row may be
   inflated to a common year, and rows in different currencies (USD, AUD, CHF)
   may not be compared.
2. **The sequencing depth behind PMID 32066871's accuracy figures.** The central
   quantity for A2 and it is not in the abstract. Until read, **"SMNCopyNumberCaller
   is validated at 30x" must not be written.**
3. **The ACMG Tier 3 threshold (≥1/200) and the ~113 gene count.** The documents
   are identified (34285390, 38814327); the specific figures are in body text I
   have not read.
4. **The large-rearrangement fraction of pathogenic alleles, per gene and per
   ancestry.** A1 cannot be quantified without it. This is the highest-value
   single parameter in Area A.
5. **Incremental recurrent-CNV yield in already-diagnosed adults.** Blocks A3
   independently of the missing CEA.
6. **Whether the 17.2% P/LP and 17.2% VUS rates transport.** PMID 32344035's
   cohort is a clinical referral population; an unselected adult genome is not.
   The **ratio** is more transportable than the absolute rates — but even that is
   cohort-dependent and should be treated as illustrative of *shape*, not
   magnitude.
7. **The SMN1 baseline-depth discrepancy** between `core/reads.py:34-42` (raw
   50.5x), `risk/carrier.py:617-619` (MQ 21-22, MQ0F 0.17-0.26) and
   `BAM-FIRST-AUDIT.md:90` ("15.8x effective in 300x file"). Different alignments
   and possibly different files. Not reconciled here, by choice.
8. **The read length assumed in the sizing arithmetic** (2x150 bp) is an
   assumption of this document, not a repo or source measurement. It is used only
   to establish negative cases, where it is conservative.
9. **Whether the PolyForm bar has been reviewed by anyone qualified.** The
   licensing analysis above is read from `core/caller_licensing.py`'s own recorded
   terms and reasoned about; it is **not legal advice** and the distinction
   between running, bundling and vendoring should be confirmed before integration
   work starts.
10. **The source, license and content of a dosage-sensitivity map.** A1 and A3
    both block on `core/capability_matrix.py:156-158`'s unpopulated declaration.
    ClinGen's dosage-sensitivity curations are the obvious candidate; **no copy
    exists in this repo**, and I have verified neither its license nor its
    coverage. Until that is done, "populate the dosage declaration" is a task of
    unknown size.
11. **Whether `_QC_PARALOG_GENES` being advisory rather than blocking is
    deliberate.** `risk/novel_variants.py:866-895` appends a warning and does not
    re-grade the call. For the Area A loci this is the difference between a
    flagged false positive and a suppressed one. The module docstring does not say
    which behavior was intended, and I did not establish it.
