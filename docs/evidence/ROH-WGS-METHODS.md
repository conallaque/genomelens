# ROH from sequence data — methods findings

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

<!-- historical-record -->
> **Historical record**, written 2026-09-13. It describes the program as it was then: paths, line numbers, counts and test results may no longer match the code. For the current program read [`ARCHITECTURE.md`](../../ARCHITECTURE.md) and [`docs/reference/PROGRAM_INDEX.md`](../../docs/reference/PROGRAM_INDEX.md).

Research backing the decision to decline ROH on sequence input rather than
report a zero. Recorded because the obvious remedy is wrong in both
directions, and a future contributor will otherwise reach for it.

---

## Why a variant-only callset yields zero, confirmed at source

PLINK's author states the mechanism directly: a zero-ROH result is *"usually
due to importing a VCF that has no 0/0 genotypes."* That is exactly what this
repository produced — and worse, a whole-genome VCF without rsIDs parses to an
empty frame here, so no scan executed at all.

## The trap: an all-sites VCF is NOT the fix

Both reference tools reject it, in opposite ways.

**BCFtools/RoH discards reference-only rows by default.** In `vcfroh.c`:

```c
if ( !nalt ) { args->nno_alt++; if ( !args->include_noalt_sites ) return; }
```

`--include-noalt` exists in the binary and appears nowhere in the
documentation. The maintainer's rationale: *"the default remains the same,
because that's the desired behavior when working with WGS… The vast majority
of these are not polymorphic, therefore the program skips them as
uninformative."*

The emission probabilities are the reason: `oAZ = (1−f)·P(D|RR) + f·P(D|AA)`.
A `0/0` call is informative only where the site is polymorphic **in the
population** — f > 0 — not where it is merely homozygous in this sample.

**Feeding PLINK a true all-sites callset fails the other way.** A user
reported *"the sum of the ROH lengths is close to the chromosome size."*
PLINK's author again: *"With genotyping array data… if you see 50 homozygous
genotypes in a row, that actually tells you something. In contrast, if you
have a file with genotypes for all ~3 billion human genome positions, 50
homozygous genotypes in a row is totally ordinary and tells you practically
nothing."*

**So the requirement is a genotype at a defined polymorphic marker set** — a
joint-called multi-sample callset, or a single sample subset to sites with
known allele frequencies — consumed by an HMM rather than a sliding window.

## Why a window detector is the wrong shape at sequence density

Sequence data carries **1 heterozygous SNP per 1.1 kb against 1 per 7.1 kb on
an array** (Ceballos, Hazelhurst & Ramsay 2018, *BMC Genomics* 19:106). A
fixed 50-SNP window is therefore a different physical object on each platform:
hundreds of kb on an array, tens of kb in sequence. Since `--homozyg-window-het`
is a per-window **count**, the same value encodes wildly different het rates
per Mb.

The error budget compounds it: concordance 99.6%, with *"0.3% of the SNPs
called heterozygous by WGS but homozygous by array"* — about **2.4 spurious
hets per Mb**, against array error below 0.1%.

Narasimhan 2016 measured the consequence: *"Plink, due to its windowing
approach, consistently overestimates the size of a region and has an FPR of
>10% on all simulations,"* versus BCFtools/RoH at FPR 0.04% / FNR 0.83%.

## The het allowance should scale, not be a constant

Ferenčaković, Sölkner & Curik 2013 scale the allowance to SNPs-in-ROH ×
error rate. On a 777K array at 0.25% error: 1 het allowed for a 1–2 Mb run,
rising to 16 for >16 Mb. F_ROH>16Mb differed **~1.7-fold** between 16 and 0
hets allowed. At sequence density an 8 Mb run contains tens of thousands of
SNPs, so the correct allowance is far above any array-tuned value.

Published WGS values: 3 (Ceballos 2018), 4 (Minn 2025), 5 (Wu 2025) — against
the `max_hets=1` this repository inherits from array practice.

## Length classes in this module are an array artifact

Pemberton 2012 fitted class boundaries on array data at means of ~510 kb
(A/B) and ~1,548 kb (B/C). Szpiech 2019 ran the **same algorithm on WGS** and
obtained boundaries roughly **ten times smaller** (38–51 kb and 143–230 kb).
The short/medium/long cut points here encode array density, not biology.

## The F_ROH denominator

`AUTOSOMAL_LENGTH_MB = 2881.0` is assembled autosomal length. The canonical
denominators are both *marker-covered length excluding centromeres*:
McQuillan 2008 at 2,673,768 kb and Kirin 2010 at 2,682.410 Mb. Against those
this understates F_ROH by roughly 7%.

Neither 2881 nor 2877 is attributable to the ROH literature — a full-text
search actively disconfirmed both. Meyermans 2020 names the split as
F_ROH,aut versus F_ROH,cov and recommends the covered form. For sequence
input the coherent analogue is **callable** autosomal length, which
`core/callable_regions.py` already computes and this module does not consult.

Left unchanged deliberately: moving it would shift every historical F_ROH
without fixing the detector, which is the real defect.

## What the literature does not settle

LD pruning, MAF filtering, minimum length (100 kb to 1.5 Mb, no convergence),
fixed versus model-based length classes, and whether F_ROH should count only
long runs — all genuinely contested, with Ceballos 2018 *NRG* declining to
give sequence recommendations at all: *"more research is required before
recommendations can be drafted for ROH calling with these data."*

Silva 2024's recommendation is to use **two callers plus sensitivity
analysis**, and to avoid comparing F_ROH across data types or parameter sets.

## Also worth knowing

**No published sequence ROH workflow prescribes a callable-region mask.** This
is a finding, not a gap in the search: the papers use joint-called cohort
VCFs where hom-ref rows exist by construction, so the problem cannot arise.
ROHan is the sole exception, carrying an optional mappability track.

`--homozyg-snp 50` is **not** a PLINK default (PLINK 1.9 uses 100 SNPs /
1000 kb); 50/1500 kb is the ROHgen consortium convention.
