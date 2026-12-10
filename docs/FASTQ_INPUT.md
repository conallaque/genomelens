# Raw reads (FASTQ) as input

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

The analysis reads a variant file (VCF or gVCF). Raw paired reads (`*.1.fq.gz`, `*.2.fq.gz`) cannot be analyzed directly: they have to be aligned to GRCh38 first. `tools/run/fastq_to_bam.py` does
that, in resumable chunks, and produces the sorted, duplicate-marked, indexed BAM that `analyze.py genome.vcf.gz --bam sample.bam` already accepts.

```
python3 -m tools.fastq_to_bam preflight --r1 S.1.fq.gz --r2 S.2.fq.gz --out-dir ~/reads.nosync/S   # checks the pair, tools, memory and disk; changes nothing
python3 -m tools.fastq_to_bam run       --r1 S.1.fq.gz --r2 S.2.fq.gz --out-dir ~/reads.nosync/S   # align (chunked, resumable), merge, mark duplicates, index
python3 -m tools.fastq_to_bam call      --bam ~/reads.nosync/S/sample.bam --out-dir ~/reads.nosync/S  # targeted calls with reference blocks over the vendored gene spans
```

* **What it needs:** `bwa` (classic; about 6 GB of memory), `pysam` (sort, merge, mark-duplicates, index) and `bcftools` for `call`. The tool installs nothing; the preflight lists what is missing.
  `bwa-mem2` is not used: building its human index needs more than 24 GB of memory.
* **Cost:** a 30x genome is about 300 million read pairs and 100 GB of FASTQ. Expect most of a day on a 10-core laptop; each 25-million-pair chunk is aligned and sorted on its own, so an interruption
  loses at most one chunk (the manifest `fastq_to_bam.manifest.json` records finished chunks; a rerun skips them and refuses a different input or chunk size in the same folder).
* **Checks:** the pair is validated before any alignment (records, matching read names, equal sequence and quality lengths); every chunk and the final BAM must contain two primary reads per pair or the run stops.
* **Privacy:** a read file is a genome. The tool refuses an output folder under Desktop or Documents (iCloud-synced) unless the folder name ends in `.nosync`, prints counts and paths only, and `*.fq.gz`,
  `*.bam` and `*.cram` are git-ignored.
* **What a BAM adds:** re-checking the hard genes (CYP2D6, SMN1/2, HBA, GBA, PMS2) from the reads, read-backed phasing, and measured depth per gene. For most of the report a provider's own gVCF already covers the
  small variants; a BAM is for those cases, not a replacement.
* **Tested:** pair checks, planning, resume after a crash and the completeness checks run on synthetic reads, and one end-to-end test runs the real `bwa` (0.7.19) on a synthetic 40 kb reference
  (tests/unit/test_fastq_to_bam.py). It has not been run on a human genome; the first such run should be a small public sample.

## Running the whole analysis from FASTQ, with bloodwork

```
python3 analyze.py SAMPLE.1.fq.gz --bloodwork labs.json --sex male --age 45        # R2 is found by name (.1./.2., _R1/_R2, _1/_2); or give --fastq-r2
python3 analyze.py SAMPLE.1.fq.gz --genes-only --bloodwork labs.json               # minutes of calling instead of hours: gene-level report only
```

`core/fastq_input.py` aligns the reads, calls variants (whole genome with reference blocks, resumable per contig), finds the provider's `PREFIX.cnv.vcf.gz` and `PREFIX.sv.vcf.gz` beside the reads,
and then runs the normal pipeline on the called VCF with `--bam`. Every other option, including `--bloodwork`, `--sex` and `--age`, is passed through untouched, so bloodwork is compared with the genome
exactly as for a VCF run (a synthetic end-to-end run of VCF + CNV file + bloodwork JSON is in the test notes of this change). Work goes to `~/fastq-work.nosync/<sample>` (`--work-dir` to change); an interrupted run
resumes. `--genes-only` produces calls over the screened gene spans only, so polygenic scores and most wellness panels have nothing to read; the log says so.
Timing on a 10-core laptop, 30x: alignment most of a day, whole-genome calling three to five hours, gene-only calling minutes. The first run also builds the bwa index of GRCh38 (about an hour, 5 GB of memory).

## Moving to another machine (a mini PC)

Works on macOS and Linux (Windows: use WSL). Needs: Python 3.12 or newer with the repository's requirements (`pip install -r requirements.txt`, which includes `pysam`), `bwa` and `bcftools`
(`sudo apt install bwa bcftools` on Debian or Ubuntu), the GRCh38 FASTA at `reference/genome/GRCh38.fa` (not in git; copy it with its `.fai`, or point `--reference` at it), and enough disk
(the preflight computes it: about 1.1 times the FASTQ size plus three chunks of work files, which is 56 GiB for a chunk of the default 25 million read pairs, so a 30x genome of about 300 million pairs needs about 118 GiB; an input too small to fill a chunk needs far less) and memory (about 6 GiB for bwa plus 0.8 GiB per thread). The preflight checks both and, when one is short, says in plain words how much is needed and how much is free, and what to lower (`--chunk-pairs` for disk, `--threads` for memory). Run `python3 -m tools.fastq_to_bam preflight ...` first.
Keep the reads and the work folder off any synced folder; copy the repository, never the reads, into git.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
