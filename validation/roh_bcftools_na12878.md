# ROH on a sequence callset: bcftools roh at the marker backbone, validated on NA12878 (RC7 R-10, 2026-12-02)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../DISCLAIMER.md) and [LICENSE](../LICENSE) Sections 18–20.

Public input only: the 1000 Genomes DRAGEN 3.7.6 reanalysis gVCF of NA12878
(`s3://1000genomes-dragen/data/dragen-3.7.6/hg38-graph-based/NA12878/NA12878.hard-filtered.gvcf.gz`, 3,445,636,404 bytes; MD5 matches
the published `.md5sum`; SHA-256 2a669cf1b96a854fef57677c962a7914114ed995e323816fcac95619b73b5df8). Not in the repository.

## Method (risk/roh_hmm.py)
- Markers: `data/roh_backbone/` (GRCh38; 1000 Genomes biallelic SNVs, 0.1 < AF < 0.9, at least 15 kb apart): 168,832 autosomal markers.
- Genotypes from the file's own evidence: PASS record with the marker's alleles; reference block at MIN_DP >= 8; (variants-only) the callable-regions mask.
  NA12878: 88,143 from records, 78,494 from blocks, 2,195 not genotyped.
- Model: `bcftools roh -G30 --AF-tag AF`, the build bundled with pysam 0.24.0 (bcftools 1.23.1, htslib 1.23.1; MIT/Expat, no GSL).
  Pinned: another version is refused. On the same marker VCF it gives the identical 245 segments as the Homebrew bcftools 1.24 (GPL build, links GSL).
- Each run is cut where its markers are more than 1 Mb apart (the array detector's MAX_GAP_MB): uncut, the model joined two runs across the
  chr7 centromere into one 10.1 Mb run (57.2-67.3 Mb) that the array detector reads as 6.5 Mb, and the tier moved on that artifact alone.
- Runs of at least 1 Mb, classed and tiered by `risk.roh.summarize_runs` (the array detector's code).

## Result on NA12878 (34 s for the whole genome)
| method | runs >= 1 Mb | total | F_ROH | long (>= 8 Mb) |
|---|---|---|---|---|
| bcftools roh (this path) | 61 | 93.45 Mb | 0.03244 | 0 |
| array detector (risk.roh.detect_roh) on the same backbone genotypes | 63 | 91.04 Mb | 0.0316 | 0 |
| per-window het density (dropped; MAX_HET_PER_KB 0.05) | 5 | 6.5 Mb | 0.00226 | 0 |

Overlap: 79.62 Mb; 87.5% of the array detector's run length lies in bcftools' runs, 85.2% the other way.
Tier: no_recent_relatedness by both marker methods. The window method found about 8% of the run length the two marker methods agree on, so it was dropped (the coordinator's ruling).

## Limits
- GRCh38 only (the backbone has no GRCh37 positions): a GRCh37 callset reads "not assessed", with that reason.
- The backbone was thinned by distance, not LD (its own header: residual LD biases calls up).
