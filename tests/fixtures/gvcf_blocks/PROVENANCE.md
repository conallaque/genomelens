# Synthetic gVCF fixture (RC7 G2, 2026-12-02)

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

`synthetic_chr22.g.vcf.gz`: SYNTHETIC, no person's data. 15,449 bytes, SHA-256
`b682e14df89afa15b6c27b87cb6115fa0f25af356a337cba7b31be20a077ecb7` (BGZF, no index: the readers build a temporary one).

Written by `make_fixture.py` beside it (seeded; rerunning gives the same bytes). GRCh38 chr22, 10,500,001-50,800,000:
- at every chr22 marker of `data/roh_backbone/` a genotype drawn from the marker's allele frequency (Hardy-Weinberg), except a
  planted run of homozygosity at 20,000,001-30,000,000 (homozygous reference or alternate, by frequency);
- heterozygous and homozygous-alternate markers as explicit PASS records (`ALT,<NON_REF>`, DP 30);
- everything else as reference blocks at MIN_DP 30, except 40,000,001-41,000,000 at MIN_DP 3 (below the 8x floor: unread).

Used by `tests/unit/test_roh_bcftools_from_gvcf.py` to test reading reference blocks offline.
