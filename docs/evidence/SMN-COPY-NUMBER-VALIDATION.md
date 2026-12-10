# SMN1/SMN2 copy number from the reads: validation on public genomes (2026-12-02)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

**What was run.** Illumina's SMNCopyNumberCaller v1.1.2 (Apache-2.0 at that tag; `core/caller_licensing.py` pins it and refuses the PolyForm Strict master) was installed with `python3 -m tools.install_pinned_tool smn_copy_number_caller --yes`
(archive SHA-256 `b50857206a1371f2c03f8ea9fe33483e9ed6fbb0877880761ce7c2bb1b5aadae`) and run through the adapter `core/smn_calls.py` by `tools/benchmark/validate_smn.py` on four public 1000 Genomes NYGC 30x samples, reading only the caller's regions
from the public CRAMs (1.2 to 3.4 GB received per sample), against MLPA truth (Vijzelaar et al., PLoS One 2019, PMID 31339938, SALSA P021 on Coriell DNA).

| sample | MLPA total (exons 1-6) | MLPA intact (exons 7-8) | caller SMN1 / SMN2 / delta7-8 | derived total / intact | outcome |
|---|---|---|---|---|---|
| HG00097 (England) | 3.94 | 3.80 | 2 / 2 / 0 | 4 / 4 | match |
| NA19430 (Kenya) | 3.96 | 3.92 | 4 / 0 / 0 | 4 / 4 | match |
| HG00100 (England) | 2.08 | 2.16 | 2 / 0 / 0 | 2 / 2 | match |
| HG00257 (England) | 3.92 | 3.00 | 2 / 1 / 1 | 4 / 3 | match |

**Result.** 4 of 4 match MLPA on total, intact and delta7-8 copy number; no sample was a no-call or not assessed. The set spans total copy number 2 and 4, no delta7-8 copy and one (the common European exon 7-8 deletion), and a Kenyan genome with four SMN1 copies and no SMN2.

**What this does and does not show.** The MLPA file gives no per-gene SMN1 copy number, so this validates the total, the intact count and so the number of delta7-8 copies, which is what a read-depth caller measures. It does not validate the SMN1/SMN2 split from the eight differentiating
sites; the tool's authors report that against digital PCR and a newer MLPA (Chen 2020, PMID 32066871: 99.8% SMN1 agreement over 1,224 samples). Four samples are a smoke test of the install and the adapter on real alignments, not a second accuracy estimate.

Why this was owed: the first validation (2026-11-24) ended "not assessed" because the tool was not installed, so the adapter refused to call; nothing was wrong with the adapter.
