# Synthetic fixtures

> **Disclaimer.** For Research Use Only — Not for Clinical Decision-Making. Research-grade software, not clinically validated. Nothing here is medical advice: take any result to a practicing physician or a certified genetic counselor or clinical geneticist before acting on it. Provided as is and used at your own risk; the author accepts no liability for decisions made from these results (see LICENSE Sections 18–19). See [DISCLAIMER.md](../../../DISCLAIMER.md) and [LICENSE](../../../LICENSE) Sections 18–20.

The only directory in this repository where genomic- or panel-shaped test
data may be committed.

Everything here must be **invented**, or drawn from a **public benchmark**
(GIAB, Open Humans) with its provenance recorded in the file.

## What "invented" means

Not "a real panel with the name changed". Not "a real panel with the values
nudged". A fixture derived numerically from someone's actual results is
still their data, and labelling it synthetic does not change that — this
directory exists because that exact mistake was made on 2026-09-23 and the
values had to be purged from local history and a private remote.

Use round, obviously artificial numbers. If a test needs a specific result,
compute it *from* the invented fixture and pin that, rather than starting
from a real result and working backwards.

## Why this is a separate directory

`.gitignore` blocks `*.vcf`, `*.bam`, `*.cram`, `bloodwork*.json` and
rendered reports everywhere else, because those are the shapes personal data
arrives in. Blocking them globally with no exception is how a project ends
up with no runnable test data and someone reaches for a real file. This
directory is the exception, and `tools/dev/privacy_guard.py` treats it as the
one approved location.
