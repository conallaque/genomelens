# Synthetic fixtures

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

The only directory in this repository where genomic- or panel-shaped test
data may be committed.

Everything here must be **invented**, or drawn from a **public benchmark**
(GIAB, Open Humans) with its provenance recorded in the file.

## What "invented" means

Not "a real panel with the name changed". Not "a real panel with the values
nudged". A fixture derived numerically from someone's actual results is
still their data, and labelling it synthetic does not change that — this
directory exists because that exact mistake was made on 2026-09-23 and the
values had to be purged from local history and a private remote.

Use round, obviously artificial numbers. If a test needs a specific result,
compute it *from* the invented fixture and pin that, rather than starting
from a real result and working backwards.

## Why this is a separate directory

`.gitignore` blocks `*.vcf`, `*.bam`, `*.cram`, `bloodwork*.json` and
rendered reports everywhere else, because those are the shapes personal data
arrives in. Blocking them globally with no exception is how a project ends
up with no runnable test data and someone reaches for a real file. This
directory is the exception, and `tools/dev/privacy_guard.py` treats it as the
one approved location.

## `matched_wgs/`: the chip test genome's person, as sequencing

`SYN-TESTGENOME-WGS.snp-indel.genome.vcf.gz` is a sequencing-style gVCF of the same made-up person as
`data/test_genome.txt`, built by `python -m tools.demo.make_synthetic_matched_wgs` (which also writes
`manifest.json`). It carries the chip's genotype, read the way the program reads it (`core.genotype_strand`),
at every site the engine reads that the chip types, reference blocks over the gene-screen genes, the
drug-gene windows and every site the engine reads (indels included), and one public ClinVar LDLR record
chosen by rule. The person is XY: chrX and chrY outside the pseudoautosomal regions and chrM are haploid.
A chip call that is not a plus-strand allele of its site is left uncovered rather than guessed, and the
manifest lists each one. No reference genome is read: blocks carry `N` as their reference base. CI runs it
and the chip file with the made-up labs in `data/test_labs.json` to show what the two kinds of input change.
