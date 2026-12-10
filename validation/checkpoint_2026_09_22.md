# Checkpoint — 2026-09-22

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-22. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../docs/reference/PROGRAM_INDEX.md).

Branch `decision-economics`, private remote only. `public` push URL remains
`DISABLED-use-genomelens-public-clone`. Nothing in this checkpoint has been
pushed to a public remote.

---

## BRCA1 185delAG — READY

**Status:** restored under its correct verified identity, with a ratchet.

Previously both BRCA1 founder alleles were registered under `rs80357906`, so a
single dosage at that rsID emitted **two** carrier records for what the
repository's own reconciliation ledger classes `DUPLICATE_BIOLOGICAL_TARGET`
(severity 6). The two variants sit 66,965 bp apart and are different events.

Identity established by three independent sources that agree:

| source | result |
|---|---|
| dbSNP esummary `rs80357914` | chr17:43124028; SPDI `NC_000017.11:43124027:CTCT:CT` |
| left-alignment vs `reference/genome/GRCh38.fa` | context `GGGACACTCTAAGATT` → 1-based 43124027 `ACT`>`A` after trimming shared `CT` |
| repo's own `tests/unit/test_variant_identity_contract.py:61-63` | declared `17:43124027 ACT>A rs80357914 "185delAG"` *before* the panel carried it |

Strand: BRCA1 is minus-strand, so the clinical name's deleted `AG` is a
plus-strand `CT` deletion — `revcomp(AG) = CT`. Consistent with the SPDI.

Changes: `data/carrier_coordinates.tsv` +1 row (`rs80357914 17 43124027 ACT A
del BRCA1 BRCA1`); `risk/carrier.py` panel row restored under the new rsID
sharing one disease string with 5382insC; `risk/carrier_clinical.py` rebound
`BRCA1:185delAG` to `rs80357914` and moved both BRCA1 declarations from
`identity_conflict` to `identity_verified`, since the sole stated basis for
`CONFLICT` was the shared rsID.

Panel is now 49 entries with **no duplicate rsIDs**.

### Economic honesty note

The restoration is **clinically correct but economically inert today.**
`coi_key_for_disease("Hereditary Breast/Ovarian Cancer")` returns `None`. Of
49 panel rows, 45 route to no live anchor; only 4 are anchored
(`IronOverload`, `Celiac`, `Autoimmune`, `Pathogenic`). So this fix changes
what is *reported*, not what is *priced*. No dollar figure moves.

### Ratchet — `tests/unit/test_carrier_panel_identity.py`, 11 tests

Covers the full three-link chain *one canonical variant identity → at most one
carrier finding → at most one economic routing identity*, including an
**end-to-end** test that runs a synthetic genome carrying both founder alleles
through `analyze_carriers` and asserts two clinical findings but one anchor.

Mutation-verified, each mutation confirmed to have landed before judging:

| mutation | result |
|---|---|
| 185delAG back under `rs80357906` | CAUGHT (4 failed) |
| disease-string drift (`+ Syndrome`) | CAUGHT (3 failed) |
| coordinate off-by-one | CAUGHT (2 failed) |
| new collision in live routing dict | CAUGHT (1 failed) |
| new collision in candidate dict | CAUGHT (1 failed) |
| REF/ALT inverted (`ACT>A` → `A>ACT`) | CAUGHT (1 failed) |

**Harness defect found and fixed:** same-byte-length mutations followed by a
sub-second restore left a stale `__pycache__` whose mtime+size still matched,
so Python kept executing mutated bytecode after the file was restored. This
produced a phantom 4-failure baseline. All mutation runs now use
`PYTHONDONTWRITEBYTECODE=1` and assert the mutation landed via `cmp`.

### Five downstream failures the restoration exposed, and what each was

A new rsID is not a one-line change. The full suite surfaced five failures;
none was a regression, and one was a real pre-existing defect in the audit.

| failure | cause | resolution |
|---|---|---|
| `test_the_cached_map_covers_every_claimed_rsid` | `rs80357914` absent from `data/rsid_gene_map.tsv` | added `rs80357914 BRCA1` |
| `test_every_clinically_claiming_assertion_has_ground_truth` | no dbSNP ground truth cached | added a row to `data/dbsnp_alleles.tsv`, fetched through `tools/refresh_dbsnp_alleles.resolve()` rather than hand-written |
| `UNRESOLVED_IN_DBSNP` rose 14→16 | same missing ground truth | resolved by the row above |
| `test_one_rsid_two_biological_events` | **the test asserted the defect** — it pinned `len(RSID_TO_CANONICAL["rs80357906"]) == 2` as proof the model could express one rsID naming two variants | rewritten to assert the container stays one-to-many-capable *and* that nothing currently needs it. Keeping a live instance would mean keeping a known defect alive to satisfy a test. |
| `test_reads_separate_a_real_negative_from_an_unsequenced_position` | the read slice predates this position | added to the declared `FIXTURE_GAP`, as with the three CFTR variants added after the slice was cut |

**dbSNP fetch also corrected a wrong assumption of mine:** `rs80357914` is
**multiallelic** — `CTCT` > `CT` *and* `CTCTCT`. I had assumed a single ALT.

### Audit defect found: indels were judged by their spelling

`core/allele_audit.py` routed on `len(alt) == 1` to decide substitution vs
indel. That is not a property of the variant, it is a property of the
spelling:

* a **left-aligned deletion**'s ALT is a single character — the anchor base.
  `ACT>A` therefore entered the substitution path, was compared against
  dbSNP's base alleles, and a **correct** row was reported
  `NOT_A_REGISTERED_ALLELE`.
* a **multi-base** indel allele (`T>TG`, the 5382insC coordinate row) fell
  through the same branch and was **silently skipped** — no finding at all,
  which reads as "passed".

Both are the same bug. Routing now keys on the row (`len(ref) != len(alt)`),
and emits an explicit `INDEL_REPRESENTATION_NOT_COMPARED` rather than
continuing silently, because an audit that cannot adjudicate a row should say
so instead of letting a reader assume it passed.

Effect on the committed ceilings — every one fell or held:

| class | before | after |
|---|---|---|
| `NOT_A_REGISTERED_ALLELE` | 244 | **240** |
| `SIBLING_ALT` | 9 | **8** |
| `MULTIALLELIC_UNVERIFIED` | 366 | **365** |
| `UNRESOLVED_IN_DBSNP` | 14 | 14 |
| `ALLELE_EQUALS_REF` | 195 | 195 |
| `WRONG_ORIENTATION` | 115 | 115 |
| `SOURCE_DISAGREEMENT` | 26 | 26 |
| `INDEL_REPRESENTATION_NOT_COMPARED` | — | **8** (new, ratcheted) |
| **critical** | 204 | **203** |

So eight indel rows were being judged by spelling, six of them wrongly
classed. The new class is **not** critical: an unverified indel is a gap to
close, not an allele known to be wrong. Closing it properly needs
trim-and-left-align equivalence against the assembly, which this audit does
not do — recorded rather than silently assumed.

---

## PLINK — READY (build-time only)

`/opt/homebrew/opt/plink2/bin/plink`, **v1.90p** — not on `PATH`. Full
`--homozyg` family present.

**Correction to an earlier claim:** plink2 (2.0.0-a.7.8) has **no**
`--homozyg`. The 11 matches in its `--help` are `homref`/`homalt` field names,
not the ROH command. plink2 cannot do ROH; PLINK 1.9 is required.

---

## bcftools — READY, but the MIT claim was WRONG

**Correction.** An earlier note here claimed pysam ships an MIT-licensed
bcftools binary that we prefer over homebrew's GPL build. That is false for
pysam 0.24.0, verified 2026-09-22:

* `pysam.bcftools` does not exist (`AttributeError`).
* `pysam.py_bcftools` is a Cython function that **takes no arguments** — not
  a dispatchable subcommand API.
* The package ships `libcbcftools…so`, a shared library, and **no standalone
  executable**.

So the resolver silently fell through to `bcftools` on `PATH`, which is:

| | measured |
|---|---|
| path | `/opt/homebrew/bin/bcftools` |
| version | 1.24 (htslib 1.24) |
| links | `/opt/homebrew/opt/gsl/lib/libgsl.28.dylib` |
| undefined `gsl_` symbols | **13** |
| licence | **GPL-3.0** (built `--enable-libgsl`) |

**There is no usable MIT `bcftools roh` in this environment.** Every ROH
number in this checkpoint was produced by the GPL build.

**This does not change the repository's licence.** Invoking an external
executable as a subprocess is not derivative work; vendoring its source or
linking against it would be, and
`validation/third_party_manifest.json` records `copied_third_party_source:
0`. That distinction is precisely why this is a subprocess call. But the
manifest's *claim about which binary runs* was wrong and is now corrected,
and `tools/build_roh_backbone.bcftools_provenance()` reports the real
answer at runtime instead of asserting it in a comment.

---

## Backbone chr22 — BUILT AND VALIDATED

`data/roh_backbone/chr22.tsv`, committed.

| | |
|---|---|
| markers | **2,251** (from 71,159 candidate common SNVs) |
| span | 10.6–50.8 Mb (chr22's acrocentric short arm carries no common variation) |
| REF mismatches vs GRCh38 | **0** |
| build wall time | 929 s (15m29s) |
| AF | present on every marker, emitted in the same pass |

### Install gates — a truncated stream was the real risk

`build_shard` originally checked only `kept == 0`. A stream dying at 66% —
which was observed mid-build — would have renamed to a complete-looking
shard, been committed, and had every downstream F_ROH computed on two-thirds
of a chromosome with nothing saying so. That is the placeholder-zero defect
again: a partial answer presented as a whole one.

`shard_problems()` now refuses installation on (1) last marker below 90% of
chromosome length, (2) marker count outside the calibrated range, (3) REF
mismatch rate above 5% (which means a contig-naming error, not bad data). It
is a pure function so the gates are tested without a network, and a test
asserts the gate runs *before* the rename.

## ROH end-to-end validation — PASS

`tools/validate_roh_backbone.py` plants homozygous runs of known position and
length, then calls them back with two independent callers.

| scenario | PLINK 1.9 `--homozyg` | `bcftools roh` (HMM) |
|---|---|---|
| clean runs (10 / 5 / 1 Mb) | 100% / 100% / 100% | 99.9% / 99.6% / 98.3% |
| 0.5% genotyping error | 100% / 100% / 100% | 99.9% / 99.6% / 98.3% |
| **negative control, no runs planted** | **0 false positives** | **0 false positives** |

The negative control matters most: without it, a caller that painted the
genome homozygous would have scored a perfect recovery on every planted
region.

### A finding I got wrong first, then measured

At `--homozyg-window-het 1` and 2% simulated error, PLINK recovered
49.1% / 99.2% / 0.0% while bcftools held 96.1% / 94.9% / 98.3%. The obvious
reading — *the HMM beats the window rule* — is **wrong**. Varying only that
one parameter:

| `--homozyg-window-het` | recovery of the three planted runs |
|---|---|
| 1 | 49.1% / 99.2% / 0.0% |
| 2 | 94.6% / 99.5% / 0.0% |
| **3** | **99.6% / 100.0% / 97.6%** |
| 5 | 100% / 100% / 100% |

The real finding: **the window rule has no error model, so its het tolerance
must be set by hand to match the expected genotyping error rate, while
`bcftools roh` infers it.** At a tolerance matched to the data the two agree
closely. Most published F_ROH figures come from PLINK's window rule, so this
parameter is a live source of between-study incomparability, not a detail.
`PLINK_WINDOW_HET = 3` is the committed default, with the measurements above
recorded beside it.

## The defect the backbone exists to fix — MEASURED, and worse than expected

I expected the variant-only problem to be *low sensitivity*. Measured, it is
a **confident false negative**. Same synthetic sample, one planted 10 Mb
homozygous run, two ways into `risk.roh.detect_roh`:

| input | rows | `was_assessed` | `n_runs` | `f_roh` | tier |
|---|---|---|---|---|---|
| variant-only frame | 729 | **True** | **0** | **0.0000** | **`none_detected`** |
| backbone-densified | 2,000 | True | 1 (10.02 Mb) | 0.0035 | — |

The existing `scanned_mb <= 0` guard never fired, because the frame was not
too *small* — it had ample rows. A variant-only file lists only positions
differing from the reference, so the homozygous stretches a run is made of
are exactly the rows it omits. The scan was structurally incapable of finding
the run and then reported `none_detected`, which downstream reads as a
measured negative and feeds reproductive counselling as "no evidence of
recent parental relatedness".

### Two things now close it

**`core/roh_genotypes.genotype_backbone()`** resolves every backbone position
against evidence rather than assumption:

| situation | result |
|---|---|
| variant row present | that genotype, `MEASURED` |
| absent, inside a callable mask | hom-ref, `DERIVED` — the mask is the producer asserting confident calls, so absence is a positive assertion |
| absent, outside any mask | `MISSING` — enters neither numerator nor denominator |

The third row is what keeps F_ROH honest. The tempting shortcut — treat every
absent position as hom-ref — is worse than the original bug: it manufactures
homozygosity preferentially in low-coverage regions, so F_ROH would come out
**highest for the worst-sequenced samples**.

**A refusal in `detect_roh`**, on a threshold that is derived rather than
tuned. Under Hardy-Weinberg at allele frequency *p*:

    genotyped frame    hom fraction = 1 - 2p(1-p)  >= 0.50
    variant-only file  hom fraction = p / (2 - p)  <= 0.33

because dropping hom-ref sites leaves only hets and hom-alts. Measured in
this repository: genotyped fixtures **0.650–0.655**, variant-only with a
realistic hom-alt share **0.329**, all-het **0.000**, backbone-densified
**0.698**. `VARIANT_ONLY_HOM_FRACTION = 0.40` sits in the gap with margin on
both sides. The frame that previously returned `none_detected` now returns
`unavailable` / `variant_only_callset` and names the remedy.

**The guard had to be per-chromosome.** Applied genome-wide it is defeated by
a mixed-provenance frame: chr1 genotyped at 0.667 and chr7 from a
variant-only merge at 0.285 average to 0.476, clearing a 0.40 threshold while
chr7 stays structurally unable to show a run. It now runs inside the scan
loop where the `min_snps` skip already lives, and the result carries
`scanned_autosomal_mb`, `denominator_complete` and `skipped_variant_only` —
because F_ROH divides by the whole autosome, so a chromosome dropped from the
numerator while remaining in the denominator is a silent downward bias.

**This changed my own test, not just production.** My first end-to-end
fixture used an all-het background; the new guard refused it, correctly — a
frame that het is indistinguishable from a variant list. The fixture now
follows Hardy-Weinberg.

## Backbone derivation cost — MEASURED

Measured against 1000G GRCh38 (contigs named `22`, **not** `chr22`):

| quantity | measured |
|---|---|
| common SNVs (AF 0.10–0.90) | **1,930 per Mb** |
| full chr22 stream | **7m16s** at ~425 KB/s |
| chr22 thinned to 15 kb spacing | **2,264 markers** |

Extrapolated whole-genome one-time build ≈ 3–4 h of network. Acceptable only
with per-chromosome shards and idempotent skip-if-exists, so a failure at hour
three resumes rather than restarts.

**A ~10 GB blind 1000G download was started earlier and vetoed by the author.**
All streams were killed; 0 remain. Only an 84 KB derived TSV was retained.

**Correction to an earlier claim:** the chip fixture was reported at 14.4 kb
mean spacing. It is actually 200,004/200,023 markers on chr1 with het fraction
0.0001 — a degenerate fixture. The spacing figure used a meaningless
denominator.

---

## IP / data provenance — READY

No third-party source copied. External tools invoked as executables only.
1000G is open-access; HapMap3 would add a new provenance entry and a new
per-marker REF/ALT verification burden, which is the main argument against it.

---

## GIAB validation — NOT STARTED

Blocks `ROH_WGS_PRODUCTION = PASS`.

---

## READY flags

| item | flag |
|---|---|
| BRCA1 185delAG identity | **READY** |
| PLINK 1.9 | **READY** (build-time only) |
| bcftools (GPL-3.0, subprocess) | **READY** (MIT claim corrected) |
| Backbone derivation cost | **MEASURED** |
| Backbone chr22 build | **DONE, gated, validated** |
| Backbone chr1-21,X | **NOT RUN** (chr22 first, deliberately) |
| ROH two-caller validation | **PASS** |
| IP / provenance | **READY** |
| GIAB validation | **NOT STARTED** |
| Variant-only false negative | **CLOSED** (now refuses) |
| Backbone genotype service | **BUILT + TESTED** |
| Production wiring (`pipeline.py:1087`) | **NOT DONE** |
| `ROH_WGS_PRODUCTION` | **NOT PASS** — but the failure mode moved from *silently wrong* to *honestly unavailable* |

## Privacy

No personal VCF/BAM/CRAM/genome file was accessed, read, parsed, hashed,
copied, grepped, indexed, or run against at any point in this work.

---

# Economic engine — second pass, 2026-09-22

The instruction was to optimise the economic engine. The honest summary is
that it now books **less** money than before, and every dollar it does book
is traceable. Two of the three largest changes were **corrections downward**.

## Where the value actually was

`tools/coverage_frontier_v5.py` reports total genome-attributable value of
**$112.28**, with **9 of 12 ledger rows blocked**. Each blocker names a
specific missing parameter. I worked the largest ones:

| blocked row | missing parameter | outcome |
|---|---|---|
| `benefit:hfe_hh1_management` (PSA mean **$20,862**) | Medicare PFS price for CPT 99195 | **NOT RESOLVED** — no primary CMS figure obtainable; the one aggregator value could not be verified on the page it came from |
| `benefit:pgx:tpmt_nudt15_thiopurine` | P(active thiopurine \| prevalent IBD) | **NOT RESOLVED** — every available figure is ever-use or single-centre, which is exactly the evidence class the code already rejected |
| `benefit:cascade:fh_relative_identification` | P(actionable \| carrier); value per relative | **SHARPENED, not resolved** — see below |

**Two blockers survived contact with the literature.** That is a finding: the
remaining gaps are not sloppiness. The code had already characterised both
precisely, and I could not do better than its existing description.

## Corrections that reduced booked value

**SERPINA1, $100,000/yr → $22,975/yr.** PMID:30775420 (Chronic Obstr Pulm
Dis 2018) is a claims study of 9,117 AATD patients over 53,872 person-years.
The old figure was the cost of a patient **on augmentation therapy**
($127,537/yr total, $82,002 of it drug). Only **1,142 of 9,117 patients —
12.5% — are on augmentation.** Pricing every averted case as a therapy user
assumed a treatment rate eight times the observed one. The cohort average,
$22,975, is the matching denominator for "a case averted". This removes
about **$10,321** of gross benefit that was not supported.

**FH cascade: the counterfactual points down.** PMID:39327612 synthesises 19
evaluations and reports cascade screening at **$49,630/QALY** — against *no
screening*. This engine measures the genomic increment over care that would
have happened anyway, and for FH that care is lipid-based cascade screening.
Against **that** comparator the same review records **$519,813/QALY**. The
attractive citable number answers the wrong question.

Also recorded, from PMID:34485965: cascade value is confined to first-degree
relatives under 40 and second-degree under 10, and is *"not beneficial or
cost-effective"* in more distant relatives. The registered 1.33 reachable
relatives is a bare count, so multiplying it by a flat per-relative value
would price relatives the literature says are worth nothing.

## Corrections that increased or firmed value

**GBA, unverified → derived.** PMID:19265747 prices imiglucerase at $5.50/unit
with an annual range of $43,000–$642,900 across 5–75 U/kg. At a standard
30 U/kg q2w dose for a 60 kg adult that is $257,400/yr — so the previous
$250,000 was approximately right but had no derivation, which is why it sat
at tier `unverified`. Now `derived_from_published`, with the arithmetic in
the record. **Zero unverified tiers remain in `AVERTED_OUTCOMES`.**

**HBB gains a sourced health term.** PMID:37719105 (F&S Reports 2023) is a
Markov CUA of IVF+PGT-M against standard care for sickle cell: 1.96 QALYs
gained, incremental saving $137,594, optimal in 93.17% of iterations. The
HBB record's QALY term was a declared gap; it now rests on a published CUA.
Entered as an already-discounted total, because the paper applied its own 3%
discount and re-annuitising it here would discount a sourced number twice.

**Reproductive arm: 1 canonical record → 4.** CFTR only, before. Now CFTR,
SMN1, HBB and PAH, each with per-component evidence tiers, explicit MISSING
markers and PMIDs. `scenarios()` was hardcoded to CFTR's component labels —
a second record would silently have produced an empty conservative arm — and
now derives the arm from the tiers each component already declares. CFTR's
four scenario figures are byte-identical after the refactor.

**Carrier frequency is now ancestry-resolved.** It is the most
ancestry-dependent term in the tree: HBB is 0.083 in African-American
ancestry against 0.008 European, a ten-fold spread. Every record evaluated
against its written-in default reported the wrong expected value for
everyone it was not written for. Unresolved ancestry now takes the **lowest**
registered frequency, not the record default — the defaults are the figures
each record was written around, and falling back to them would hand the
maximum expected value to every unresolved sample.

| ancestry | reproductive scenario range |
|---|---|
| European | $5,862 – $64,345 |
| African American | $10,779 – $34,172 |
| *(before: any ancestry)* | *$2,464 – $60,948* |

## An estimand distinction worth keeping

PAH is priced as **treatment cost averted, not health loss averted**. US
newborn screening plus early dietary treatment very largely prevents the
intellectual disability that defines untreated PKU, so averting a PKU birth
averts a lifetime of treatment and not the historical disease burden. Its
missing QALY term is therefore **correct**, where the same gap in SMN1 is a
real understatement. Same structure, opposite meaning; a reader who cannot
tell them apart will "correct" for a gap that is not there.

## Ratchets added

- every priced component cites a source **or** declares ASSUMPTION tier
- no component may claim a published tier without a PMID
- list prices can never enter the conservative arm
- transferred parameters must say they are transferred
- ancestry tables must match `_RECESSIVE_CARRIER_FREQ` exactly
- an already-discounted total cannot be paired with per-year/years
- `AVERTED_OUTCOMES` may contain no `unverified` tier
- the SERPINA1 cohort-average correction is pinned **by value**, because the
  augmentation-user figure is the intuitive one and reverting would restore a
  four-fold overstatement that looks entirely reasonable
- a carrier disease anchored in `CARRIER_COI_KEY` must be carrier-OWNED or
  book nothing; the three current mismatches are allowlisted and asserted to
  stay inert, and a resolved one must leave the allowlist

## Citation format convention (applies to every econ module)

**Figures quoted from other papers are written `N USD`. The dollar sign is
reserved for money THIS engine computed and put in the payload.**

`test_econ_report::test_every_displayed_dollar_exists_in_the_payload` scrapes
rendered HTML for `$N` and requires each to trace to a payload value — a
figure matching neither was computed in the renderer, which the architecture
forbids. Adding `$137,594` and `$1.65M` to explanatory notes broke it: both
are cited results, neither is a payload value, and in `$` form they are
indistinguishable from engine money. Reformatting them fixed the test and is
the right distinction to hold anyway.

## A near-miss worth more than the numbers

I read "36 of 40 carrier diseases have no economic anchor" as a large
unrealised opportunity, and was one edit from promoting Familial
Hypercholesterolemia → `CAD` and Lynch Syndrome → `Colorectal`. Both anchors
exist and sit unused; both conditions are textbook actionable. Both diseases
are owned by `CLINICAL_VARIANTS`, which already prices them.

Promoting them would have **created** a double-count, not unlocked value.
The absent anchors are the architecture working. `PathwayOwner` is what stops
two sections pricing one genotype, and an unused anchor beside an owned
disease is a deliberate refusal, not an oversight.

## Three probes, three different answers

| probe | result |
|---|---|
| HFE phlebotomy unit price | genuine evidence gap — no primary CMS figure obtainable |
| TPMT thiopurine utilisation | genuine evidence gap — every available figure was the ever-use, single-centre class the code had already examined and rejected |
| carrier anchor coverage | not a gap — the architecture was right and I was wrong |

The remaining `UNSOURCED` markers (`pgx_triggers.py`, `pgx_cea_resolution.py`,
`gene_anchors.py`) are very likely the same shape. They are not sloppiness;
each is a precisely characterised gap with a stated "what would settle it".

---

# ROH backbone — complete, 2026-09-22

All **22 autosomes** built, gated and committed: **168,832 markers**, every
chromosome reaching 100% of its length, AF band 0.11–0.89 throughout, **zero
REF mismatches** against GRCh38. Total on disk ~3 MB.

## chrX was REJECTED by the install gate, and that is correct

`chrX.rejected`, not `chrX.tsv`. It returned only **176 markers** across a
full-length span — the count gate caught it. The cause is ploidy: chrX AF in
1000G is computed over a partly hemizygous population, so the 0.10–0.90
common band selects almost nothing.

**It costs nothing.** `risk.roh.CHROM_LENGTHS_MB` scans autosomes only
(2,881 Mb); ROH on a hemizygous chromosome is not a meaningful measure.
The gate refused a shard the detector would never have read.

This is the first time the install gate fired on real data, and it fired on
the one chromosome that genuinely should not be built.

## Genome-wide two-caller validation — PASS

Runs planted on chr22 only, so **the other 21 chromosomes are a negative
control inside the same sample**: 166,581 of 168,832 markers must produce no
call at all.

| scenario | PLINK 1.9 | `bcftools roh` |
|---|---|---|
| clean (10 / 5 / 1 Mb runs) | 100% / 100% / 100%, **0 spurious** | 100% / 99.6% / 100%, 1 spurious |
| 0.5% genotyping error | 100% / 100% / 100%, **0 spurious** | 100% / 99.6% / 100%, 1 spurious |
| no runs planted anywhere | **0 false positives** | 2 false positives |

Homozygous fraction 63.2%, against the 0.650–0.655 this repository's real
genotyped fixtures measure — the synthetic sample is realistic, not a
degenerate all-het frame.

`bcftools roh` makes 1–2 spurious calls per genome where PLINK makes none.
Recorded rather than tuned away.

## The production path, end to end

Same synthetic variant-only WGS callset (92,851 variant rows), one 25 Mb run
planted on chr4:

| path | result |
|---|---|
| variant-only frame → `detect_roh` | **REFUSED** — `was_assessed=False`, `reason=variant_only_callset`, F_ROH unavailable |
| densified through `genotype_backbone` + callable mask | 168,832 genotyped (92,851 measured + 75,981 derived), `callable_fraction=1.0`, **scanned 2,881 of 2,881 Mb**, `denominator_complete=True`, F_ROH **0.00800** |

### The planted run came back split, and that is the right answer

25 Mb planted on chr4; two segments reported, 13.27 Mb and 9.78 Mb.

chr4's centromere leaves a **2.10 Mb gap** in the backbone at 49.7–51.8 Mb —
the region carries no common SNVs — and `MAX_GAP_MB = 1.0` splits there.
13.27 + 9.78 + 2.10 = 25.15 Mb, the whole run accounted for.

Reporting one contiguous 25 Mb segment would assert homozygosity across
2 Mb where nothing was genotyped. That is the same claim the variant-only
guard exists to refuse, so the split is the detector being consistent with
itself. Pinned by a test, because it looks like a bug.

## `ROH_WGS_PRODUCTION` — still NOT PASS, and why

Everything above runs on synthetic genotypes against the committed backbone.
Two things stand between that and production, and **both are owner
decisions, not remaining engineering**:

1. **`pipeline.py:1087` passes the raw frame to `detect_roh`.** Today that
   yields an honest refusal rather than a false negative, which is a strict
   improvement — but it is not a working capability. Routing it through
   `genotype_backbone` changes what every WGS run reports.
2. **No callable mask is configured for a real callset.** Without one every
   absent position resolves MISSING and the frame is refused. The mask is
   the evidence that licenses a hom-ref call; `core/callable_regions.py`
   already provides the channel, but which mask to trust — and what its
   publisher actually asserts — is a provenance judgment.

| flag | state |
|---|---|
| Backbone, 22 autosomes | **BUILT, GATED, COMMITTED** |
| chrX | **REJECTED by the gate** (correct — not scanned) |
| Two-caller validation, genome-wide | **PASS** |
| Variant-only false negative | **CLOSED** (refuses) |
| Production wiring | **NOT DONE** — project decision |
| Callable mask | **NOT CONFIGURED** — project decision |
| `ROH_WGS_PRODUCTION` | **NOT PASS** |
