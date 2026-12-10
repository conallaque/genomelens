# What your data file can and can't support

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

GenomeLens reads four kinds of input. What a report can say depends on which kind you give it, because each
kind records a different amount of your genome. This page says what to expect from each, based on what the
program does with each kind of input, not on what it could do in principle.

A note on words: in this page "chip" means a **genotyping array** (the kind of test that reads a fixed list
of several hundred thousand positions). The program also has a separate feature for **clonal
hematopoiesis**, which the medical literature abbreviates as "CHIP". The two are unrelated.

## The four kinds of input

| Input | What it records | Typical size |
|---|---|---|
| **Chip export** (a text file of rsIDs and genotypes, or a VCF written from an array) | A fixed list of positions chosen by the array's designer, usually 500,000 to 1 million | A few megabytes |
| **Whole-genome VCF, variants only** | Only the positions where your genome differs from the reference genome, across the whole genome | Hundreds of megabytes |
| **Whole-genome gVCF** | The differences, **plus** a record that every other position was read and matched the reference ("reference blocks") | Several gigabytes |
| **gVCF or VCF plus the alignment** (`--bam`, BAM or CRAM) | Everything above, plus the sequencing reads themselves | Tens of gigabytes |

How the program decides: a text export is always treated as a chip. A VCF is treated as whole-genome sequencing
unless its own header or fields show it came from an array, or you say so with `--assay-scope ARRAY`. If you
declare the file's scope with `--assay-scope`, that declaration wins.

**Chip data given as a VCF.** Give a chip as its text export, or pass `--assay-scope ARRAY` with a chip VCF. A VCF
written from an array is read as whole-genome sequencing unless its header shows it came from an array. It then gets the
ClinVar whole-gene screen and the rare-variant predictors, which are not reliable on array data. Do not rely on
rare-variant findings from chip data, whatever the file format; confirm any such finding with a clinical test.

## The main difference: a missing position

On a **chip**, a position that is not in the file was usually never tested. On a **variants-only VCF**, a missing
position usually means "same as the reference", but the file cannot prove it: the position may also have been
unreadable. A **gVCF** settles the question, because it records which positions were actually read. That one
difference explains most of the table below.

The report's wording follows the input. On a chip it says "Not tested on this chip". On sequencing it says "Not
covered by this sequencing", or "Sequenced, but GenomeLens cannot interpret it" when the gap is in the program's
knowledge, not in your data.

## Feature by feature

| Feature | Chip | WGS VCF (variants only) | WGS gVCF | gVCF + alignment |
|---|---|---|---|---|
| **Drug-gene (pharmacogene) calls** | Only from positions the array tested. If a position that defines a gene variant is missing, the call is "Indeterminate" rather than assumed normal | A missing defining position may be read as reference **only** after file-wide checks, and the call is then labeled an estimate. Never done for DPYD | Reference blocks give real "matches reference" readings. No estimate needed | Same as gVCF |
| **CYP2D6** | Single-letter variants only. Gene deletions, duplications and hybrid genes are reported as not resolved | Same, with a note on the deletion sites | Same as VCF | Copy number and hybrid genes resolved from the reads |
| **HLA (drug hypersensitivity)** | Tag positions only, where the array has them | Same | Same | HLA class I typed from the reads |
| **Carrier screening** | Runs on the positions tested. A positive result for a rare variant carries a research note: arrays often misread rare variants, and the study figure for that class is shown | Runs | A reference block counts as a true negative | Same, plus reads for positions the file did not cover |
| **ClinVar whole-gene screen, gene detection, new-variant predictors** | **Not run on a text export.** These need a VCF | Run | Run | Run, with read depth where used |
| **Polygenic scores** | Run on the positions the array has. A score is marked low-coverage when few of its variants are present, and its percentile is withheld below 40% coverage | Run, matched by position. The same coverage rules apply | Same | Same |
| **Imputation** (`--impute`) | Optional; fills in untested positions from a reference panel, written for chip data | Not normally needed | Not needed | Not needed |
| **Runs of homozygosity** | A window method suited to array density | Assessed only if you supply a callable-regions file; otherwise reported as not assessed | Assessed with the reference blocks | Same as gVCF |
| **Ancestry** | Marker-based estimate | Marker-based estimate, flagged as possibly biased; the principal-component method needs reference blocks | Both methods | Same |
| **Y-DNA and mitochondrial lineage** | From the markers the array has; the report says when none were found | Y needs enough covered positions; mitochondrial markers that match the reference can't be confirmed | Reference blocks fill in the matching markers | Plus mitochondrial heteroplasmy and a contamination check from the reads |
| **Sex check** | From the calls | From the calls and chromosome X | Same | Plus depth on X and Y from the reads |
| **Quality grade, callable genome** | A chip grade by variant count. No callable-genome figure | A sequencing grade. Callable genome is "not measurable" without a callable-regions file | Callable genome measured from the reference blocks | Same |
| **Read-level checks** | Not available | Not available | Not available | Repeat expansions, mitochondrial heteroplasmy, clonal hematopoiesis, SMN1/SMN2, deletion genes (CYP2A6, UGT2B17, GSTM1), GBA1, the alpha-globin genes, PMS2 |

## How much the extra data changes the drug-gene calls

The program's pharmacogene calls have been scored against public truth sets (the GeT-RM reference samples), with the
open-source PharmCAT caller as a comparison, for a gVCF and for a variants-only file. The measured results are part of a
research submission and are withheld from this release until after presentation (ISPOR 2027, May 23-26). The benchmark
tools ship in `tools/benchmark/` and can be rerun on the public samples (`validation/public_truth/README.md`). In
general, a gVCF gives more exact calls than a variants-only file, because it shows which positions were read.

## How much carries over from whole genome to chip (measured on one public person)

**What was measured.**
- **Person:** NA12878, a public 1000 Genomes sample. Two files were run through this release on 2026-12-09:
  - its Illumina Omni 2.5 research-array genotypes (GRCh37);
  - its 30x whole-genome gVCF (GRCh38).
- **The array was given two ways:**
  - as a plain chip text file, with rsID rows only;
  - as a VCF declared a chip (`--assay-scope ARRAY`).
- **Limits:**
  - This is a research array, not a consumer company's export. The two files are on different genome builds, so the
    results were compared by rsID, gene and finding, never by position.
  - It is one person, so treat the figures as an example, not a rate.

| | Chip text | Chip VCF (ARRAY) | Whole genome |
|---|---|---|---|
| Curated variants read | 290 | 363 called, 17 no-calls | 528 called |
| Genotypes that agree with the whole genome | 289 of 290 | 362 of 363 | (reference) |
| Risk-allele findings reproduced | 188 of 312 (60%) | 227 of 312 (73%) | 312 |
| High-significance findings reproduced | 11 of 15 | 11 of 15 | 15 |
| Findings on the chip only | 0 | 0 | |
| Drug-gene phenotypes: same / indeterminate / different | 6 / 5 / 0 of 11 | 7 / 3 / 1 of 11 | 11 |
| ClinVar pathogenic or likely-pathogenic (carrier) | 0 | 0 | 3 |
| Headline, evidence-qualified total | $0 | $0 | $0 |
| Headline, assumption-driven total | $2,212 (92%) | $2,212 (92%) | $2,415 |

**What the table shows.**
- **Genotype agreement.** On the sites both files read, the genotypes match. The one difference is rs6467 in
  CYP21A2, a gene with a close copy elsewhere in the genome.
- **Missing sites.**
  - The chip misses the findings at sites the array does not probe. It also misses the three ClinVar carrier
    variants the whole genome finds.
  - The chip VCF reads more sites than the text file because some array probes, APOE rs429358 among them, have no
    rsID in the text export. The text-file run therefore gives no APOE result.
- **Drug-gene calls.**
  - Where the chip cannot type the sites a call needs, it reports "indeterminate".
  - One call differs. The chip VCF calls CYP2C9 a normal metabolizer, from 1 of 3 defining sites, and labels the
    call low confidence and provisional. The whole genome finds CYP2C9*2 at a site the array does not carry, and
    calls an intermediate metabolizer.
  - So a provisional chip drug-gene call can be wrong. Confirm it before acting.
- **ClinVar on the chip VCF.** The whole-gene ClinVar screen still runs on a chip given as a VCF (see the warning
  above). On this person it reported no pathogenic variant the whole genome lacks.

## In short

- A **chip** file gives a useful report on common variants, many drug-gene calls, polygenic scores and ancestry.
  It cannot rule a condition out, it misses most rare variants, and a rare positive result needs confirmation.
- A **variants-only whole-genome VCF** adds the ClinVar screen and rare-variant predictors. Some calls are
  labeled estimates, because the file cannot show that missing positions were read.
- A **gVCF** is the best single file: it shows what was read, so "matches reference" is a reading rather than
  an assumption.
- **Adding the alignment** unlocks the checks that need the reads themselves: copy number, hybrid genes, HLA
  typing, repeat expansions and mitochondrial detail.

Nothing in a report is a diagnosis. A finding that matters for your care should be confirmed by a clinical
laboratory test.
