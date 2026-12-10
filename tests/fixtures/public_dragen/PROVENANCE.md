# Public DRAGEN gVCF fixture

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

`HG00096_ABO.snp-indel.genome.vcf.gz`: every record overlapping
chr9:133,255,000-133,258,000 (the ABO exons the blood-type panel reads) from
the public 1000 Genomes DRAGEN reanalysis:

- Source: `s3://1000genomes-dragen/data/dragen-3.7.6/hg38-graph-based/HG00096/HG00096.hard-filtered.gvcf.gz`
  (https://1000genomes-dragen.s3.amazonaws.com/), DRAGEN 3.7.6, GRCh38.
- Retrieved 2026-10-12 by tabix region fetch (the whole file was never downloaded).
- Header trimmed to the format, DRAGEN, reference, ALT/INFO/FORMAT/FILTER and
  chr9 contig lines. Records unchanged.
- HG00096 is a public 1000 Genomes participant (consented for open release);
  this is not personal data of anyone involved in the project.

Why it exists: real DRAGEN output writes variants with no rsID, ALT as
`X,<NON_REF>`, phased genotypes and the ABO O-site as an insertion relative to
GRCh38. A synthetic fixture missed the B/O case this file exposed.
