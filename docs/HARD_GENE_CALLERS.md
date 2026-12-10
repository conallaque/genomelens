# Hard genes from the reads: CYP2D6, HLA class I and SMN1/SMN2

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Added 2026-10-20. With `--bam`, two pinned, permissively licensed callers run on the alignment and replace what a small-variant VCF
cannot show. Each runs only when installed; a tool that cannot run leaves its gene **not assessed**, never negative.

| Gene | Tool (pinned) | License at the pin | What it adds |
|---|---|---|---|
| CYP2D6 | Cyrius v1.1.1 (Illumina) | Apache-2.0 (master is PolyForm Strict: never install from master) | star alleles with copy number: *5 deletion, duplications (xN), CYP2D6/2D7 hybrids (*13, *36, *68). Ultrarapid becomes reachable. |
| HLA-A, -B, -C | T1K v1.0.10 | MIT | two-field alleles typed from the reads (B*57:01, B*15:02, A*31:01, B*58:01 ...) in place of tag-SNP proxies |
| SMN1, SMN2 | SMNCopyNumberCaller v1.1.2 (Illumina) | Apache-2.0 (master is PolyForm Strict: never install from master) | SMN1 and SMN2 copy numbers and the exon 7-8 deletion from read depth and the differentiating sites, so a spinal muscular atrophy carrier (one SMN1 copy) or case (none) is visible; a gVCF cannot show it |

## Install (once, outside iCloud)

```
python3 -m tools.install_pinned_tool cyrius --yes      # ~5 MB, release tag only
python3 -m tools.install_pinned_tool smn_copy_number_caller --yes   # ~4 MB, release tag only
python3 -m tools.install_pinned_tool t1k --yes         # ~2 MB, then build:
cd $GENOMELENS_TOOLS_DIR/t1k-v1.0.10 && make && perl t1k-build.pl -o hlaidx --download IPD-IMGT/HLA   # fetches IPD-IMGT/HLA (~45 MB)
```

The IPD-IMGT/HLA allele database is CC BY-ND: it is fetched into the tools folder and never vendored or redistributed. Cyrius needs
numpy, scipy, pysam and statsmodels in the Python that runs the analysis.

## What runs

* `core/external_callers.py`: refuses any tool not in the license registry at a pinned, permissive tag, or whose license file no longer
  matches the one recorded at install; minimal environment, no shell, no network; the run record keeps no paths.
* `core/read_slices.py`: copies only the regions a caller needs (Cyrius: its CYP2D6/2D7 locus plus its 3,000 depth-normalization windows;
  T1K: the MHC) into a private temporary folder in the caller's contig naming, deleted when the call returns.
* `core/cyp2d6_cyrius.py` and `pgx/cyp2d6_reads.py`: the Cyrius diplotype is scored with CPIC's CC0 allele activity values
  (`data/cpic_cc0/cyp2d6_allele_function.json`) and binned with the Caudle 2020 bands; an allele of uncertain or unknown function, or
  possible diplotypes that disagree, give Indeterminate.
* `core/smn_calls.py::call_smn` (B12, 2026-11-24): copies the tool's own regions (data/SMN_region_38.bed: the SMN1 and SMN2 exons and about 3,000 depth-normalization windows)
  into a private slice, runs the pinned tool on it and returns the same `SmnCall` the DRAGEN reader returns, so the engine reads one shape (`engine_reading()`) whichever tool made
  it. `no_call` is the tool declining, or its own coverage check failing (Coverage_MAD above 0.11, where it warns its numbers may be unreliable); `not_assessed` is the tool not
  running. Neither is read as a normal copy number. It needs numpy, scipy, pysam and statsmodels in the Python that runs the analysis. It runs in the read-scan stage (stage 3, `pipeline/read_scans.py::run_smn_scan`) when an alignment is attached and the provider gave no DRAGEN SMN file; stage 12 reads the provider's file first and the reads second (`pipeline/common.py::_read_smn_input`), and the variant watch states the copy number and which caller made the call.
* `core/hla_t1k.py`: alleles with T1K quality <= 0 are kept as low quality and never support an absence claim. Confident class I
  alleles become the run's HLA typing (method `direct`, source "computational typing from the reads, not a clinical laboratory
  result") when no `--hla-typing` file is given.
* Replacement cost: the HLA class I (81379) and CYP2D6 full-gene (81226) assays are counted only when this run actually typed them.

## Validation (2026-10-20, `validation/hard_gene_validation_2026-10-20.json`)

`python3 -m tools.validate_hard_genes` ran both adapters on 12 public 1000 Genomes 30x genomes (NYGC CRAMs, AWS mirror), chosen
because the Cyrius paper states their CYP2D6 diplotype or structure; HLA truth is the published 1000 Genomes HLA typing.

* **CYP2D6: 11 of 12 diplotypes match**, covering a whole-gene deletion (*5), a duplication (*2x2), three hybrid types (*13, *36, *68),
  a tandem (*13+*2) and HG00421 (*10x2/*2), which the paper says every caller then missed. The twelfth, NA18565 (truth *10/*36x2,
  called *36/*36+*10), has the same gene copies phased differently: the same activity score (0.25) and the same phenotype.
  Comparison is order-free within a tandem haplotype (the paper and Cyrius write *4+*68 and *68+*4 for the same copies).
* **HLA class I: 71 of 72 alleles match at two fields.** The miss is HG01624 HLA-B (published B*45:01, called B*45:07), not a
  drug-relevant allele.
* Three samples (NA18519 *106/*29, NA19908 *1/*46 or *43/*45, HG01624 *2x2/*28) carry an allele CPIC lists as uncertain function, so the
  engine reports their phenotype as Indeterminate rather than guessing.
* Not validated here: alignments other than NYGC's BWA-MEM to GRCh38, and depths far from 30x. A remote slice can fail on a network
  error; the adapter then says not assessed (one sample did, and passed on a local rerun).
* **SMN1 and SMN2 (2026-11-24, `python3 -m tools.benchmark.validate_smn`): 4 of 4 public 30x genomes match MLPA** (Vijzelaar 2019, PMID 31339938) on total SMN, intact SMN and exon 7-8 deletion copy number: HG00097, HG00257, NA19430 and HG00177
  (total 4, 4, 4 and 3; delta7-8 copies 0, 1, 0 and 1), no no-calls, Coverage_MAD 0.071 to 0.077 against the tool's 0.11 limit, median depth 36 to 40x. The largest raw read-depth error is 0.23 copies. This validates what the tool measures through the adapter;
  it does not validate the SMN1 versus SMN2 split (the MLPA file gives no per-gene count; the tool's authors report 99.8% SMN1 agreement over 1,224 samples), and none of the four has one SMN1 copy or none, so a carrier call was not exercised on real reads.

## Callers reviewed and refused for GBA, HBA1, HBA2 and PMS2 (2026-11-24, lane B, B15)

These four genes sit beside pseudogenes or near-identical duplicates (GBAP1, the HBA1/HBA2 pair, PMS2CL), which is why a general caller reads them wrongly. There is **no permissive caller** for them from short reads today:

| Candidate | Genes | License at the version reviewed | License at the default branch | Decision |
|---|---|---|---|---|
| Gauchian (Illumina, short reads) | GBA | GPL-3.0 at v1.0.2 (`LICENSE.txt` SHA-256 `3972dc9744f6`...) | PolyForm Strict 1.0.0 (`e2361f52ad5b`...) | refused: copyleft at every tag, no distribution or derivatives at master |
| Paraphase (PacBio, HiFi long reads) | GBA, HBA1, HBA2, PMS2, SMN | Pacific Biosciences Software License Agreement, v4.1.0 (`LICENSE.md` SHA-256 `433d7241e940`...) | the same | refused: proprietary, limited to PacBio-instrument data, and HiFi input only |

Manta (structural variants) stays refused for the same rule. The records are `core/caller_licensing.py::REFUSED_CANDIDATES` and `HARD_GENES_WITHOUT_A_PERMISSIVE_CALLER`, held by `tests/unit/test_hard_gene_candidates.py`. Until
one of these changes, a variant or copy-number call in these four genes from a general caller is not a negative result, and the engine's existing statements for them (paralogous and pseudogene-confounded genes
need a specialized assay) stand. Building a caller is a research project (paralogous-sequence-variant read counting plus depth, with few public truth sets), not an adapter.

## GBA and GBAP1 from the reads: an in-house reader (2026-11-27, lane B, B21)

Because no permissive caller exists, `core/gba_reads.py` (on the generic `core/paralog_pooled.py`) reads GBA1 and its pseudogene GBAP1 together. **Clean room:** it is built from the product's own GRCh38, public data and
published descriptions of the problem; no third-party caller's source was read (the provenance is in the build notes), so the only license is this repository's own (`core/caller_licensing.py::IN_HOUSE_READERS`).

* **The idea.** GBA1 and GBAP1 differ at 61 single-base sites in the 3.1 kb they share in GRCh38. The reader uses 59: 57 of those 61 (two sites are polymorphic inside GBA1 or GBAP1 in a panel of public genomes and two more in the HPRC release-1 pangenome, so they are left out) and two the reference itself hides, the equivalents of c.1483 and c.1497, which came from GIAB's HG002 benchmark. Reads of BOTH loci, at any mapping quality and wherever the aligner put them, are counted at each site, so the answer does not depend on where an ambiguous read landed: two copies of each locus give a pooled gene-like fraction of 0.5. Copy numbers come from depth in each locus's own half against two controls of unique sequence nearby.
* **What it says.** The copy numbers of GBA1 and GBAP1; a run of at least three consecutive sites that shift together (`more_paralog_like`: a GBA1 copy carries pseudogene-like sequence, a gene conversion or recombinant allele that can carry L444P and its companions; `more_gene_like`: a pseudogene copy carries gene-like sequence, no risk in itself); and the reading at c.1448 (GRCh38 chr1:155,235,252, L444P) on its own. Everything is worded as a **screen from short reads**, to confirm by long-range PCR or long reads; a no-call or an unreadable alignment is `no_call` or `not_assessed`, never a normal result.
* **Validation, public data only (`validation/paralog_panel_gba1_gbap1_2026-11-28.json`, `python3 -m tools.benchmark.validate_paralog_panel --pair GBA1_GBAP1`).** 52 NYGC 30x genomes (BWA-MEM, two from each of the 26 populations) and HG002. 51 of the 52 are called and HG002 is called; one genome (HG03643, South Asian ancestry) is a no-call, because its depth fits no whole number of copies (a no-call is never read as normal). The copy numbers of the 49 genomes read as two and two come out as 1.98 (spread 0.08) and 1.96 (0.11) before rounding; two genomes (HG01880, African Caribbean, and HG00404, Han Chinese) read three GBAP1 copies, and their pooled fractions (0.397 and 0.394) are where three gene-like copies of five predict (0.4). HG002, a GBA1 wild type in GIAB's v5.0q benchmark (that benchmark holds both loci in full), reads two and two with no run and no shift at c.1448. Three genomes (those two and NA20846) show a `more_gene_like` run over the four sites up to c.1448 (a pseudogene copy that carries gene-like sequence); three more have one single shifted site outside a run; no genome shows a pseudogene-like run or a c.1448 shift. 30.0 MB of reads were received in all.
* **What this validation does NOT show.** No genome of the panel is known to carry a recombinant allele or L444P, so the panel shows the negative behavior and the copy-number reading, **not the sensitivity for a conversion** (the synthetic-read tests pin the logic: a single converted gene copy, a run, a copy-number change, each refusal). No laboratory copy-number truth exists for the panel's genomes, and GeT-RM and GIAB's CMRG benchmark hold no usable material for these loci (CMRG v1.00 has no benchmark region in them; v5.0q covers them for HG002 only).
* **What it does not read.** Single-base differences only: the 55 bp deletion that tells the loci apart, variants the two loci share and GBA1's unique half (an ordinary caller handles that half) are not read, so "nothing seen" is not "GBA is normal". Alignments to GRCh38 only. Depth below 15x in the control windows is a no-call.
* **Status.** In the report since P1.3 (2026-11-30): see "In the report" below.

## HBA2 and HBA1 from the reads: an in-house reader (2026-11-28, lane B, B21)

`core/hba_reads.py` (on the same `core/paralog_pooled.py`) counts the copies of the alpha-globin gene unit. **Clean room**, as for GBA: the product's own GRCh38, public data and published descriptions of the problem; no third-party caller's source was read.

* **The idea.** HBA2 and HBA1 lie 3.8 kb apart and share 1,741 bp at 98.5% identity. Reads of both genes are counted together at the 22 single-base sites where they differ and are stable in public genomes (of 27; five are polymorphic), and the depth over the shared block is read against ONE control of unique sequence on the same chromosome arm (chr16:260,000-270,000: of six candidates it had the narrowest spread). Four copies split two HBA2-like and two HBA1-like; the loss of one gene copy on one chromosome (the common 3.7 kb and 4.2 kb deletions) leaves three, one HBA2-like and two HBA1-like.
* **What it says.** The number of copies of the unit and how they split at the sites read (2+2 usual; 1+2 after one gene copy is lost; 3+2 for an extra copy); a hybrid gene with HBA2 sequence at its 5' end (what the 3.7 kb deletion leaves) when the first site reads HBA2-like; runs of shifted sites. A **screen from short reads**: it does not look for point variants (hemoglobin Constant Spring and others), name deletions (--SEA and others) or tell one gene missing on each chromosome from both missing on one; a no-call is never a normal result.
* **Validation, public data only (`validation/paralog_panel_hba2_hba1_2026-11-28.json`).** The same 52 genomes and HG002. **40 of 52 are called and 12 are no-calls (23%):** the depth over 1.7 kb against one control has a spread of 0.2 copies (robust SD 0.21 at four copies), so a genome that falls between two whole numbers gets no call. Called: 34 as 2+2 (the unit's copy number reads 4.00, spread 0.14); five as 1+2, three copies (HG00759, HG02462, HG01583, HG00551, NA18486: Dai, Gambian, Punjabi, Puerto Rican and Yoruba; populations in which the single-gene deletions are common); one as 3+2, five copies (HG01586, Punjabi). HG002 reads 2+2 (depth estimate 3.63, inside the 0.4 limit); GIAB's v5.0q benchmark holds both genes in full and records no structural variant in either, which agrees but does not state a copy number. 14.8 MB of reads were received in all.
* **What this validation does NOT show.** No genome of the panel has laboratory alpha-globin genotyping, so the five three-copy calls and the five-copy call are **not confirmed** (the populations are the expected ones, nothing more); the sensitivity for a deletion is not shown; a quarter of ordinary genomes get no call; and the answer rests on a single control window, so a genome with a deletion at that control would be misread (the pooled fraction is read beside the depth for that reason). Hybrid-breakpoint inference rests on few usable sites, which cluster at the 3' end.

## PMS2 and PMS2CL from the reads: an in-house reader (2026-11-28, lane B, B21)

`core/pms2_reads.py` (on the same engine). **Clean room**, as above.

* **The idea.** PMS2's last 20 kb share 98.8% identity with PMS2CL, 0.75 Mb away on the other strand, and gene conversion between the two is common. Reads of both loci are counted together at the 194 stable single-base sites (of 236 differences in the shared block), and the copy numbers come from the depth over PMS2's unique first half (exons 1 to 10) and over the shared stretch, against two controls on the same arm.
* **What it says.** The copies of PMS2 and of PMS2CL, and runs of consecutive sites where one locus carries the other's sequence. **Its words always add the standing limit: exons 12 to 15 cannot be read from short reads** (of the 236 sites 24 lie in exon 11, one each in exons 13 and 14, none in exon 12 and seven in the 3' UTR part of exon 15; long-read work finds no differentiating variant in exon 15 at all), so a variant seen there cannot be assigned to PMS2 or its pseudogene, and a negative short-read result there is not a negative result. It looks for no pathogenic variant and is not a Lynch syndrome result.
* **Validation, public data only (`validation/paralog_panel_pms2_pms2cl_2026-11-28.json`).** The same 52 genomes and HG002: all 52 are called as two and two (PMS2 reads 1.92, spread 0.07; PMS2CL 2.15, 0.11), **and 49 of the 52 show at least one run of shifted sites** (132 runs in all, 87 gene-like and 45 paralog-like): sequence exchange between the loci is common, so a run is never a finding by itself. **No public truth exists for this locus:** neither GIAB benchmark (CMRG v1.00, v5.0q) holds a base of PMS2 or PMS2CL, so HG002 (2+2, seven gene-like runs) is reported but cannot be scored. 75.7 MB of reads were received in all.
* **What this validation does NOT show.** The copy numbers and runs are checked against nothing but their own consistency across 52 genomes; the sensitivity for a deletion or duplication of PMS2 (a recognized cause of Lynch syndrome) is not shown and there is no known carrier in the panel.
* **Status of all three readers.** In the report since P1.3 (2026-11-30), with a validation tool (`python3 -m tools.benchmark.validate_paralog_panel --pair HBA2_HBA1` or `PMS2_PMS2CL`). A parent-and-child consistency check on the 1000 Genomes trios is not done.

## In the report (P1.3, 2026-11-30)

With `--bam`, the read-scan stage (`pipeline/read_scans.py::run_hard_gene_scans`) runs the three readers after the pinned tools, and `risk/hard_gene_readings.py` turns each call into one block of the main report's read section (`report/pages/read_scans.py`).

* **GRCh38 only.** The readers' sites are GRCh38 positions, so an alignment whose header does not show GRCh38 (a GRCh37 alignment, or one whose build cannot be read) is not read: each reader says `not_assessed` with that reason. A reader that fails says `not_assessed` with the failure named; the others still run.
* **One label per reading.** A called copy number is `Calculated from published data`, with its basis (the sites read, the depth against unique sequence, the validation record). A no-call is `Estimated`, flagged "estimated: copy number between whole numbers": the reader's unrounded estimate, the two whole numbers around it and their weights (the normal likelihood of the estimate at each, at the robust spread of the 52 public genomes' estimates in the validation record, the two weighed equally beforehand, with no population prior). A weak or misfitting shift at c.1448 is `Estimated` the same way, as the copies of the pseudogene's base the pooled fraction implies. An alignment that was not read has nothing to estimate from, and the block says so.
* **The limits, every time.** Each block states what the public validation covers and what it does not, with the counts read from the validation record; PMS2's block always carries the exon 12 to 15 limit.
* **A finding names its confirmation and fee.** GBA (a pseudogene-like run or a c.1448 shift): CPT 81251, GBA common variants; alpha globin (fewer than four copies, or a no-call): 81257, common deletions; more than four: 81269, duplication/deletion; PMS2 (a PMS2 copy change, or a no-call): 81319, duplication/deletion. CMS CLFS CY2026 Q3 national limits (`data/econ/read_assay_rates.json`). These are costs of the next step, never benefits and never replaced assays: they are not in `SUBSTITUTED_TESTS` or `performed_from_scans`. A finding's value entry is "no model yet" (`econ/pathways/read_scan_value.py`): no number is invented.
* **Not changed.** The carrier panel's GBA L444P row (rs421016) and its pricing, and `core/capabilities.py`'s "Complex loci" entry, are left as they were.

<!-- SPDX-FileCopyrightText: 2026 Conall R. Aque -->
<!-- SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0 -->
<!-- Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19). -->
