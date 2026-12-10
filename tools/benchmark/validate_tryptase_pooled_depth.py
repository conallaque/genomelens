# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run `core.tryptase_reads` on PUBLIC 1000 Genomes genomes (G3 H-31, 2026-12-03). PUBLIC DATA ONLY. No public sample with a known tryptase copy number was found, so this records the pooled ratio on each genome: on unselected genomes
most should read four copies (about 4 to 6% of Europeans carry an alpha-tryptase duplication, per the registry's sources), and the spread of the ratio shows how much the estimate can be trusted.

    python3 -m tools.benchmark.validate_tryptase_pooled_depth --ref GRCh38...fa --out DIR [--samples HG00096 ...]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from core.gene_depth import controls_around
from core.read_slices import extract_slice
from core.reads import ReadSource
from core.tryptase_reads import CHROM, SPANS, estimate

DEFAULT = ("HG00096", "HG00097", "HG00100", "HG00257", "NA19430", "HG00125", "HG00099", "HG00101", "HG00103", "HG00105")


def _regions() -> list[tuple[str, int, int]]:
    mid = sum(sum(v) for v in SPANS.values()) // (2 * len(SPANS))
    out = [("chr" + CHROM, lo - 200, hi + 200) for lo, hi in SPANS.values()]
    out += [("chr" + c, s, e) for c, s, e in controls_around(CHROM, mid)]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--samples", nargs="*", default=list(DEFAULT))
    ap.add_argument("--urls", default=str(Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "validation-public/cram_urls.json"))
    a = ap.parse_args(argv)
    urls = json.loads(Path(a.urls).read_text())
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    result: dict = {"samples": {}}
    for s in a.samples:
        if s not in urls:
            continue
        bam = out / f"{s}_tryptase.bam"
        if not bam.exists():
            extract_slice(urls[s], _regions(), bam, naming="ucsc", reference=a.ref, workers=2, with_read_group=False, dedupe=True)
        with ReadSource(str(bam), a.ref) as src:
            e = estimate(src)
        result["samples"][s] = e
        (out / "result.json").write_text(json.dumps(result, indent=1, default=str))
        print(s, e.get("state"), e.get("ratio"), e.get("copies_estimate"), flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
