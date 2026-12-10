# Run time of a whole genome: where it went, and the first fix

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../DISCLAIMER.md) and [LICENSE](../../LICENSE) Sections 18–20.

Measured 2026-11-27 to 2026-11-30 on a 24 GB MacBook Pro with 10 cores, on public data only: the 50 public genomes of the change audit (Personal Genome Project profiles, 1000 Genomes high-coverage extracts and six 30x Genome in a Bottle files) for the stage times, and the Genome in a Bottle HG003 benchmark VCF (4,000,097 records) for the before and after.

## Where the time went

The pipeline logs a line as each of its 29 stages starts, so a run's `run.log` gives the time of every stage. Over the 50 genomes of the audit (three runs at a time):

| Stage | What it does | Share of all run time |
|---|---|---|
| 13 | supplement stack; novel-variant predictors (`risk/novel_variants.py`) | 45.2% (at most 489 s in one genome) |
| 12 | ClinVar clinical variants; gene detection | 20.8% |
| 7 | QC, drug-gene calls, carrier screen, polygenic scores and the other panels | 16.9% |

Each of the six 30x files took 659 to 725 s end to end, of which stage 13 was 453 to 485 s, stage 7 was 106 to 138 s and stage 12 was 60 to 76 s. The stage 13 time is almost the same for every VCF (450 to 490 s) and a chip, which has no novel-variant screen, takes 200 to 260 s in all: the cost is per carried variant, up to the cap of 3,000,000.

Profiling the screen on a chromosome slice showed the cause: for each carried SNV it asked the tabix tables three times, the gnomAD frequency table (60% of the screen), AlphaMissense and REVEL. A fetch costs about 50 microseconds when it finds nothing, about 240 when it finds rows, and 97% of the AlphaMissense and REVEL fetches found nothing, because those tables hold coding sequence only and about 99% of a genome's variants lie outside it.

## What changed

- The gnomAD frequency is looked up only for a variant the predictors report, which is the only variant that reads it.
- AlphaMissense and REVEL are asked about a position only when a saved index of the table's positions says it can hold a row there (`risk/predictor_coverage.py`). The index is made once, beside the table (`<table>.coverage.json`; 3.4 MB and 3.8 MB), by one scanning process for each chromosome: AlphaMissense covers 32,454,841 positions in 187,007 runs and REVEL 34,571,970 in 203,678 runs, and the scan took 4 seconds each with eight processes on a quiet machine. A run builds it itself after its 200,000th carried SNV, and uses it from then on; an index that is missing, stale (the size or modification time of the table or its index file differs), unreadable or for another kind of table is ignored, and the screen asks the table as before.

The result is exact, not approximate: the index never skips a position the table has a row for (rows within 30 positions of each other share a run, so a position inside a gap is still asked), and the screen's whole result is byte for byte the old one.

## Before and after

The full HG003 VCF, one process at a time with the heavy-run lock held, the same reference folder for every run, the machine's load recorded. The old code is the batch 6 code (`bd5998b3`).

| Run | Wall time | CPU time | Load at start to end |
|---|---|---|---|
| Old code | 467.1 s | 465.5 s | 11.7 to 5.7 |
| New code, first run (builds the two indexes) | 33.4 s | 27.0 s | 5.7 to 5.9 |
| New code, with the indexes | 15.6 s | 18.0 s | 5.9 to 5.0 |
| Old code again | 454.3 s | 456.1 s | 5.0 to 1.5 |

All four runs wrote the same 985,546-byte result (SHA-256 `87601886e0aa84d5b55e479cc8ff195d5de9f56c97a230fc1e9c049baedc7417`): 4,000,097 records scanned, 3,000,000 carried SNVs asked (the cap), 226 flagged. An earlier comparison on two chromosome slices (chr21 and chr22), with and without the index, gave identical results too, and a unit test fails if a lookup with the index differs from one without it at any position.

The load was not zero: other jobs were running at the start of the first run (two Python processes, load 11.7) and a few at the start of the second. The old code's two runs, 467 s and 454 s, agree within 3% while the load fell from 11.7 to 1.5, so the old time is not a product of the load. What remains in the new run is the Python loop that reads 4 million lines and checks each carried SNV (about 5 microseconds a variant).

## End to end, measured by the audits that followed

The change audit runs the same 50 genomes through the whole pipeline, three at a time, and logs every stage. The audit that followed the change (batch 10, which also carries 135 other commits), the next one (batch 14) and the latest (batch 19) give the end-to-end time of a whole-genome run after the change:

| Build | Six 30x files, end to end | Their stage 13 | The 20 whole-genome files, end to end | The 50 genomes, run time in all |
|---|---|---|---|---|
| Before the change (batch 6, `bd5998b3`, the old code above) | 660 to 725 s | 449 to 485 s | 660 to 781 s | 6.28 hours |
| Batch 10 (`69837290`) | 212 to 270 s | 14 to 18 s | 212 to 318 s | 3.59 hours |
| Batch 14 (`f43bc40b`) | 232 to 306 s | 16 to 23 s | 232 to 463 s | 4.69 hours |
| Batch 19 (`d4628c7f`) | 224 to 282 s | 15 to 19 s | 224 to 325 s | 3.55 hours |

The estimate above (220 to 260 s for a 30x file, stage 13 replaced by the 16 to 33 s measured here) holds: 212 to 270 s at batch 10 and 224 to 282 s at batch 19. The screen's printed counts ("N predicted damaging, M rare or absent with frequency evidence, K frequency unresolved") are the same in all 20 whole-genome logs of every one of these audits.

How far to trust the end-to-end columns: the audits ran under different loads (other work shares the machine) and each build carries other batches' changes. The batch 14 audit was slower in stage 7 because of load, not code: the same two genomes (a chip file and a 30x file), run alone with two workers each, took 242 s and 255 s on the batch 10 code and 222 s and 235 s on the batch 14 code.

## What is not measured

A controlled end-to-end comparison of the old and the new screen on the 50 genomes with nothing else changed: the audits above change other code between builds, and the only same-conditions pair is the two genomes above. The stage 13 saving itself is the controlled measurement (the HG003 table).

The next costs are stage 7 (113 to 151 s on a 30x file at batch 19) and stage 12 (60 to 77 s).
