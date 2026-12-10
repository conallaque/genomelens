# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GenomeLens's production PGx path over cached GeT-RM gVCF slices (lane E, T1, 2026-12-07): the input to the official scoreboard.

    python3 -m tools.benchmark.public_truth_run SLICE_CACHE OUT_DIR

SLICE_CACHE holds `slices/<sample>.*.gvcf.gz` (bgzipped, indexed) and the region bed `all.bed` (or `pgx_regions.bed`) the slices were cut with; the bed is checked against every
defining site before anything runs. One JSON per sample is written to `OUT_DIR/pgx/`; a finished sample is skipped on a restart. Nothing is written into SLICE_CACHE.
The same cache layout feeds `public_truth_scoreboard --final`: `<cache>/pgx` (this output), `<cache>/pharmcat/<sample>/` (PharmCAT outputs, `public_truth_pharmcat`), `<cache>/all.bed`.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path

from tools.benchmark import public_truth_pgx as G


def run(src: Path, out: Path) -> int:
    bed = src / "pgx_regions.bed" if (src / "pgx_regions.bed").exists() else src / "all.bed"
    G.assert_bed_covers(bed, what="GenomeLens slices")
    (out / "pgx").mkdir(parents=True, exist_ok=True)
    for gv in sorted((src / "slices").glob("*.gvcf.gz")):
        sample = gv.name.split(".")[0]
        dest = out / "pgx" / f"{sample}.json"
        if dest.exists():
            continue
        t = time.time()
        dest.write_text(json.dumps({"sample": sample, "genes": G.run_program(gv)}, indent=1, default=str))
        print(sample, "done", round(time.time() - t), "s", flush=True)
    return 0


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    if len(args) != 2:
        print(__doc__)
        return 2
    return run(Path(args[0]), Path(args[1]))


if __name__ == "__main__":
    sys.exit(main())
