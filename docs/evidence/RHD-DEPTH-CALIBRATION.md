# RhD from whole-genome read depth: calibration

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

`wellness/blood_type._rhd_from_depth` calls RhD on an indexed GRCh38 gVCF from
the ratio of base-weighted depth across RHD (chr1:25,272,393-25,330,445) to
its unique neighbors (chr1:25,200,000-25,265,000 and TMEM50A,
chr1:25,338,000-25,355,000). Reference blocks count MIN_DP, variant records
DP, no-calls and unreported bases zero. The neighbors must be at least 90%
covered by records, with reference blocks present and depth of at least 10x,
or nothing is called: a variant-only VCF never yields an Rh-negative.

## Calibration set

Public 1000 Genomes DRAGEN 3.7.6 gVCFs
(`s3://1000genomes-dragen/data/dragen-3.7.6/hg38-graph-based/<sample>/`),
first 21 samples of the bucket listing (GBR), region fetched by tabix on
2026-10-12.

| Sample | RHD depth | Neighbor depth | Ratio | Call |
|---|---|---|---|---|
| HG00096 | 14.0 | 28.9 | 0.48 | Rh+ (one copy) |
| HG00097 | 24.3 | 28.7 | 0.85 | Rh+ |
| HG00099 | 14.7 | 31.8 | 0.46 | Rh+ (one copy) |
| HG00100 | 11.5 | 27.9 | 0.41 | Rh+ (one copy) |
| HG00101 | 24.6 | 29.0 | 0.85 | Rh+ |
| HG00102 | 31.1 | 27.9 | 1.11 | Rh+ |
| HG00103 | 23.9 | 28.2 | 0.85 | Rh+ |
| HG00105 | 22.7 | 27.0 | 0.84 | Rh+ |
| HG00106 | 25.3 | 30.0 | 0.84 | Rh+ |
| HG00107 | 24.0 | 28.2 | 0.85 | Rh+ |
| HG00108 | 12.5 | 28.1 | 0.45 | Rh+ (one copy) |
| HG00109 | 13.6 | 30.0 | 0.45 | Rh+ (one copy) |
| HG00110 | 23.3 | 27.8 | 0.84 | Rh+ |
| HG00111 | 25.6 | 29.8 | 0.86 | Rh+ |
| HG00112 | 23.8 | 28.2 | 0.84 | Rh+ |
| HG00113 | 0.0 | 26.6 | 0.00 | **Rh-** |
| HG00114 | 24.7 | 28.9 | 0.85 | Rh+ |
| HG00115 | 11.5 | 26.4 | 0.44 | Rh+ (one copy) |
| HG00116 | 0.0 | 33.2 | 0.00 | **Rh-** |
| HG00117 | 26.0 | 30.6 | 0.85 | Rh+ |
| HG00118 | 14.6 | 29.2 | 0.50 | Rh+ (one copy) |

Three clean groups: 2 at 0.00, 7 at 0.41-0.50, 12 at 0.84-1.11. That split
(deletion allele frequency about 0.26 in this set) is in the range the RHD
deletion's European frequency predicts. Two copies read below 1.0 because the
RHD/RHCE paralogy lowers mapping confidence inside RHD. Bands: <=0.15 no copy,
0.25-0.65 one copy, >=0.70 two copies; values between are not called.

## What this does not establish

- No laboratory serology for these samples was used; the check is that the
  ratios fall into the three copy-number groups and the frequencies fit.
- Weak D, partial D, RHD*Psi (an inactive RHD common in African ancestry) and
  DEL are not detected; the report says so.
- Calibrated on DRAGEN 3.7.6, European samples, about 30x. Other callers or
  depths should be checked before the bands are trusted there.
