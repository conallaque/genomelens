# The mitochondrial read scan as depth falls

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Measured 2026-11-24. The reads of the mitochondrial contig of 6 public 1000 Genomes samples were kept at a chosen fraction (a stable hash of the read name, so a pair stays together) and scanned by the program's own scan, then compared with the same sample's scan at full depth. This is agreement with the full-depth scan, not accuracy: that scan is itself a call. The program's own line for "low depth" is 100 times; the detection floor is 1%.

## The samples at full depth

| Sample | Haplogroup | Mean depth | Variants | Heteroplasmic |
|---|---|---|---|---|
| HG01502 | H1bw | 9,454 | 16 | 8 |
| HG01625 | U1a1a2 | 10,815 | 51 | 19 |
| HG01627 | T2a1b1a1b | 7,631 | 49 | 10 |
| HG02089 | B2 | 8,191 | 48 | 10 |
| HG03800 | M35a1 | 8,995 | 45 | 13 |
| NA18516 | L2b1a3 | 8,196 | 82 | 13 |

## Agreement by target depth

| Target depth | Scans | Same haplogroup | Same macro-lineage | Same contamination status | Contamination check not determined | Homoplasmic recall | Level error, median and 95th percentile | Spurious variants per scan | Scans with a spurious variant at 5% or more |
|---|---|---|---|---|---|---|---|---|---|
| 5,000 | 6 | 6/6 (100%) | 6/6 (100%) | 6/6 (100%) | 0/6 (0%) | 217/218 (100%) | 0.001 and 0.007 | 1.67 | 0/6 (0%) |
| 2,000 | 6 | 6/6 (100%) | 6/6 (100%) | 6/6 (100%) | 0/6 (0%) | 217/218 (100%) | 0.002 and 0.013 | 3.5 | 1/6 (17%) |
| 1,000 | 6 | 6/6 (100%) | 6/6 (100%) | 6/6 (100%) | 0/6 (0%) | 218/218 (100%) | 0.004 and 0.017 | 6.83 | 1/6 (17%) |
| 500 | 6 | 6/6 (100%) | 6/6 (100%) | 6/6 (100%) | 0/6 (0%) | 218/218 (100%) | 0.006 and 0.021 | 5.5 | 1/6 (17%) |
| 200 | 18 | 18/18 (100%) | 18/18 (100%) | 18/18 (100%) | 0/18 (0%) | 654/654 (100%) | 0.012 and 0.048 | 0.56 | 5/18 (28%) |
| 100 | 18 | 18/18 (100%) | 18/18 (100%) | 18/18 (100%) | 0/18 (0%) | 654/654 (100%) | 0.022 and 0.074 | 0.17 | 3/18 (17%) |
| 50 | 18 | 18/18 (100%) | 18/18 (100%) | 17/18 (94%) | 1/18 (6%) | 654/654 (100%) | 0.031 and 0.140 | 0.17 | 3/18 (17%) |
| 20 | 18 | 18/18 (100%) | 18/18 (100%) | 2/18 (11%) | 16/18 (89%) | 654/654 (100%) | 0.079 and 0.160 | 0.17 | 3/18 (17%) |
| 10 | 18 | 18/18 (100%) | 18/18 (100%) | 0/18 (0%) | 18/18 (100%) | 652/654 (100%) | 0.093 and 0.204 | 0.22 | 4/18 (22%) |

## Heteroplasmy: how many of the variants the full-depth scan called at each level are called again

| Target depth | level 0.01-0.02 | level 0.02-0.05 | level 0.05-0.10 | level 0.10-0.50 | level 0.50-0.95 |
|---|---|---|---|---|---|
| 5,000 | 23/23 (100%) | 10/10 (100%) | 8/8 (100%) | 8/8 (100%) | 6/6 (100%) |
| 2,000 | 20/23 (87%) | 10/10 (100%) | 8/8 (100%) | 8/8 (100%) | 6/6 (100%) |
| 1,000 | 18/23 (78%) | 10/10 (100%) | 8/8 (100%) | 8/8 (100%) | 6/6 (100%) |
| 500 | 11/23 (48%) | 10/10 (100%) | 7/8 (88%) | 7/8 (88%) | 6/6 (100%) |
| 200 | 5/69 (7%) | 18/30 (60%) | 17/24 (71%) | 18/24 (75%) | 18/18 (100%) |
| 100 | 1/69 (1%) | 5/30 (17%) | 13/24 (54%) | 18/24 (75%) | 17/18 (94%) |
| 50 | 1/69 (1%) | 1/30 (3%) | 6/24 (25%) | 13/24 (54%) | 18/18 (100%) |
| 20 | 0/69 (0%) | 0/30 (0%) | 0/24 (0%) | 2/24 (8%) | 18/18 (100%) |
| 10 | 0/69 (0%) | 0/30 (0%) | 0/24 (0%) | 1/24 (4%) | 17/18 (94%) |

## Two things the totals hide

- **Variants of 10% or more at full depth that every scan at 200 and 100 times missed** (a position the scan cannot see in this range, not a matter of chance): m.515A>G in HG01625 (15%, missed in 6 of 6 scans); m.515A>G in NA18516 (16%, missed in 6 of 6 scans).
- **Variants of 5% or more that downsampled scans list and the full-depth scan does not** (a full-depth miss, or noise): m.16189T>C in HG01625 (in 9 scans, levels 98% to 100%); m.539T>A in HG01627 (in 1 scan, levels 5% to 5%); m.13780A>C in NA18516 (in 1 scan, levels 6% to 6%).

## How to read this

- The samples are few (a handful of people from different lineages) and the full-depth scan is the reference, so a rate here says how stable the scan is when reads are removed, not how right it is.
- A variant is "called again" when the scan lists the same position and change, at any level. The level error is for the heteroplasmic variants that are called again.
- "Spurious" means a variant the scan lists at this depth that the full-depth scan did not list: a false call that fewer reads made possible, or a real one the full-depth scan missed.
