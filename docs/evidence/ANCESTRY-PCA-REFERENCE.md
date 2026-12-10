# Ancestry principal-component reference: how it was built and what a held-out test says

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Written 2026-11-27 (X1). The panel is built by `tools/builders/build_kgp_pca_panel.py` from the PGS Catalog's 1000 Genomes reference (`pgsc_1000G_v1.tar.zst`, 7,434,464,202 bytes, SHA-256 `a3749573b7f2bdbafbe724a13bf111d7fe0ba4c9daa18db0b8a68bb95094fca9`), checked by
`tools/benchmark/ancestry_pca_validation.py`, and read by `ancestry/pc_panel.py` and `ancestry/pc_model.py`. The panel file itself holds individual-level genotypes of reference participants, so it stays untracked in `reference/ancestry/`
(SHA-256 of the file tested here: `ff58a475400645d6a39cea61b0b180767b79875dbe4037d4d68281cf71596f0c`); this page and its JSON hold aggregate numbers only.

## What was built

6,968,274 autosomal biallelic SNVs with an ALT frequency of at least 5% and a call rate of at least 99% in the 2,575 unrelated samples (the 627 related samples of the KING list removed from the 3,202),
less 14,616 records at positions two records share and 1,104,718 A/T or C/G SNPs (a file on the other strand cannot be told apart), leaving 5,848,940; pruned for linkage
disequilibrium (`--indep-pairwise 200 50 0.1`) to 121,175; given a GRCh37 position through the UCSC chain and kept only where the GRCh37 callset holds a SNV of the same two alleles there (119,085 lifted,
108,252 with the same alleles); less 2,466 inside the long-range linkage disequilibrium regions; 105,786 remained and a seeded draw (seed 20261127) took 30,000.
Also stored: the reference's genotypes at the 66 SNPs of the polygenic panels (none missing), for `risk/prs_calibration.py`.

## The held-out test

Ten folds over the unrelated samples; for each, the decomposition and the discriminant are fit on the other nine tenths and the held-out tenth is projected exactly as a person would be (least squares on the SNPs read, onto a basis fit
without them). A sample is right when the best group is its recorded superpopulation. "Coverage" is the share of each person's SNPs left in (the rest masked at random), to say what a chip or a thin sequence does.

2,575 unrelated reference samples, 30,000 SNPs, 10-fold held-out test: each fold is projected onto a model fit without it. Aggregate numbers only.

Reference: GRCh38_1000G_ALL (3,202 samples; the KING list's related samples removed); archive SHA-256 `a3749573b7f2bdbafbe724a13bf111d7fe0ba4c9daa18db0b8a68bb95094fca9`.

| coverage | PCs | superpopulation accuracy | population accuracy | AFR recall | AMR recall | EAS recall | EUR recall | SAS recall |
|---|---|---|---|---|---|---|---|---|
| 100% | 2 | 87.8% | 52.3% | 99.6% | 48.1% | 100.0% | 100.0% | 74.8% |
| 100% | 4 | 97.9% | 61.2% | 99.6% | 85.5% | 100.0% | 100.0% | 100.0% |
| 100% | 6 | 98.5% | 67.2% | 99.6% | 89.5% | 100.0% | 100.0% | 100.0% |
| 100% | 8 | 98.5% | 68.5% | 99.6% | 89.7% | 100.0% | 100.0% | 100.0% |
| 100% | 10 | 98.6% | 70.8% | 99.6% | 90.6% | 100.0% | 100.0% | 100.0% |
| 100% | 12 | 99.0% | 70.4% | 99.6% | 93.2% | 100.0% | 100.0% | 100.0% |
| 100% | 16 | 99.0% | 74.1% | 99.6% | 93.7% | 100.0% | 100.0% | 100.0% |
| 50% | 2 | 87.8% | 47.9% | 99.6% | 47.9% | 100.0% | 100.0% | 74.8% |
| 50% | 4 | 97.9% | 56.7% | 99.6% | 85.2% | 100.0% | 100.0% | 100.0% |
| 50% | 6 | 98.3% | 65.2% | 99.6% | 88.6% | 100.0% | 100.0% | 100.0% |
| 50% | 8 | 98.3% | 68.3% | 99.6% | 88.6% | 100.0% | 100.0% | 100.0% |
| 50% | 10 | 98.6% | 70.3% | 99.6% | 90.3% | 100.0% | 100.0% | 100.0% |
| 50% | 12 | 98.8% | 70.5% | 99.7% | 91.7% | 100.0% | 100.0% | 100.0% |
| 50% | 16 | 98.9% | 73.8% | 99.7% | 92.3% | 100.0% | 100.0% | 100.0% |
| 10% | 2 | 86.6% | 37.9% | 99.4% | 45.3% | 100.0% | 100.0% | 70.8% |
| 10% | 4 | 97.5% | 43.6% | 99.4% | 82.9% | 100.0% | 100.0% | 100.0% |
| 10% | 6 | 98.4% | 55.3% | 99.6% | 89.2% | 100.0% | 100.0% | 100.0% |
| 10% | 8 | 98.5% | 62.0% | 99.6% | 89.5% | 100.0% | 100.0% | 100.0% |
| 10% | 10 | 98.5% | 65.3% | 99.6% | 89.7% | 100.0% | 100.0% | 100.0% |
| 10% | 12 | 98.9% | 65.8% | 99.6% | 92.6% | 100.0% | 100.0% | 100.0% |
| 10% | 16 | 98.7% | 68.6% | 99.6% | 91.5% | 100.0% | 100.0% | 100.0% |
| 2% | 2 | 83.7% | 26.3% | 99.4% | 40.2% | 100.0% | 97.7% | 62.2% |
| 2% | 4 | 97.4% | 32.1% | 99.4% | 82.9% | 100.0% | 99.4% | 99.8% |
| 2% | 6 | 97.3% | 40.7% | 99.4% | 83.2% | 100.0% | 98.9% | 99.8% |
| 2% | 8 | 97.2% | 46.7% | 99.4% | 82.6% | 100.0% | 98.7% | 99.8% |
| 2% | 10 | 97.0% | 48.1% | 99.6% | 84.6% | 100.0% | 96.6% | 99.6% |
| 2% | 12 | 96.8% | 49.4% | 99.6% | 83.5% | 100.0% | 96.2% | 99.6% |
| 2% | 16 | 96.5% | 51.0% | 99.6% | 82.9% | 100.0% | 95.2% | 99.8% |

Accuracy by margin band (nats; best group against the runner-up), full coverage:

| PCs | 0 to 1 | 1 to 2.3 | 2.3 to 5 | 5 to above |
|---|---|---|---|---|
| 2 | 71.6% (n=624) | 58.3% (n=175) | 11.5% (n=61) | 99.4% (n=1715) |
| 4 | 60.0% (n=25) | 68.4% (n=38) | 74.6% (n=67) | 99.4% (n=2445) |
| 6 | 25.0% (n=16) | 70.8% (n=24) | 84.2% (n=57) | 99.5% (n=2478) |
| 8 | 31.2% (n=16) | 70.8% (n=24) | 84.2% (n=57) | 99.5% (n=2478) |
| 10 | 28.6% (n=14) | 68.4% (n=19) | 82.9% (n=41) | 99.5% (n=2501) |
| 12 | 50.0% (n=6) | 50.0% (n=14) | 77.3% (n=22) | 99.5% (n=2533) |
| 16 | 50.0% (n=6) | 28.6% (n=7) | 73.7% (n=19) | 99.5% (n=2543) |

Shrinkage of a held-out projection per component (1 = none): PC1 1.00, PC2 0.99, PC3 0.97, PC4 0.96, PC5 0.80, PC6 0.75, PC7 0.71, PC8 0.64, PC9 0.55, PC10 0.49, PC11 0.49, PC12 0.47

## Where it misses (recorded, not tuned away)

- **AMR is the one group that misses**: of 351 people recorded as Admixed American, at 8 components 34 were called European and 2 African; of 681 recorded African, 3 were called AMR. EAS, EUR and SAS are called right for all 507, 525 and
  511 people at 4 or more components. The 1000 Genomes "AMR" label is sampling location (Puerto Rico, Colombia, Mexico, Peru), and these people are admixed to different degrees: a person with mostly European ancestry who was sampled
  in Puerto Rico is "AMR" in the reference and "EUR" to the model. This is a limit of the label, not of the projection, and it is why a call needs its margin.
- **The margin earns the call.** At 5 nats or more (2,478 of 2,575 people at 6 components; 96%) the call matched the recorded group for 99.5%; below 5 nats the match falls to 84% (2.3 to 5), 71% (1 to 2.3) and 25% to 31% (under 1).
- **Population level is not claimed.** The 26 populations are told apart for 67% to 74% of people (more components help): the superpopulation call is the supported one.
- **Projection is shrunk for the weaker components** (PC5 0.80, PC6 0.75, PC8 0.64): the runtime divides each component by its measured factor (`panel.meta["shrinkage"]`).
- **Fewer SNPs cost little**: 50% and 10% of the SNPs read give 98% to 99% at 6 or more components; 2% (600 SNPs) gives 97%.
- **Not tested here**: people whose ancestry is not represented by the five groups (a person far from everyone in the reference is not calibrated: `risk/prs_calibration.py`), genomes read from sequence (the panel reader for whole-genome
  files is separate work), and real chip files (the test removes SNPs at random; a chip removes them by design).

## Whole-genome input (2026-12-02)

`ancestry/pc_callset.py` reads the panel's 30,000 SNPs from a person's VCF or gVCF (variant records, and reference blocks at the evidence layer's minimum depth as homozygous reference; the build is taken from the chr1 contig length; a variants-only file is refused because it cannot tell homozygous reference from not covered). `tools/benchmark/validate_ancestry_wgs.py` scored it on public 1000 Genomes genomes that are NOT among the 2,575 reference people (DRAGEN 3.7.6 gVCFs, hg38, AWS open data), against the recorded superpopulation:

| genome | recorded | called | margin (nats) | SNPs read |
|---|---|---|---|---|
| NA12739 (CEU) | EUR | EUR | 15.9 | 29,641 |
| HG01701 (IBS) | EUR | EUR | 6.9 | 29,674 |
| NA07348 (CEU) | EUR | EUR | 16.7 | 29,645 |
| HG02889 (GWD) | AFR | AFR | 133.9 | 29,630 |
| HG03050 (GWD) | AFR | AFR | 130.3 | 29,614 |
| NA19913 (ASW) | AFR | AFR | 87.6 | 29,611 |
| HG00480 (CHS) | EAS | EAS | 658.5 | 29,646 |
| HG03641 (PJL) | SAS | SAS | 203.1 | 29,644 |
| HG00642 (PUR) | AMR | AMR | 2.4 | 29,675 |

9 of 9 matched. This is nine people, a smoke test of the reader and the call on real sequencing files, not a second accuracy estimate: the figures above (98.5% overall, 99.5% at 5 nats or more) remain the held-out measure. The one AMR genome sits at 2.4 nats, which the table of margin bands above already treats as a lean.

### Local ancestry from the panel

`ancestry/pc_local.py` calls each 5 Mb window from the panel's SNPs (about 50 per window) by likelihood against five superpopulations' frequencies. Leave-one-out over 400 non-admixed reference people (`tools/benchmark/validate_local_ancestry_panel.py`; 221,600 windows, 83.4% overall): gap of 10 nats or more 99.96%, 5 to 10 nats 99.2%, 2.3 to 5 nats 92.6%, 1 to 2.3 nats 74.0%, under 1 nat 49.0% (windows under 1 nat are left unassigned). No phase and no linkage between windows.
