# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run `core.repeat_insert_size` on PUBLIC 1000 Genomes genomes (G3 D-A-516, 2026-12-03). PUBLIC DATA ONLY; no truth length exists for these two repeats in any public set, so this reports what the estimate says and how many
read pairs stand behind it, and the check that matters is internal: the same method on a control window (an equally wide stretch elsewhere) must say "no shift".

    python3 -m tools.benchmark.validate_repeat_insert_size --ref GRCh38...fa --out DIR [--samples HG00096 ...]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from core.read_slices import extract_slice
from core.reads import ReadSource
from core.repeat_insert_size import LOCI, estimate

DEFAULT = ("HG00096", "HG00097", "HG00100", "HG00257", "NA19430", "HG00125")


def _regions() -> list[tuple[str, int, int]]:
    out = []
    for loc in LOCI.values():
        mid = (loc["left"] + loc["right"]) // 2
        out.append(("chr" + loc["chrom"], loc["left"] - 2000, loc["right"] + 2000))
        for i in range(30):
            for sign in (-1, 1):
                c = mid + sign * (20_000 + i * 6_000)
                if c > 2000:
                    out.append(("chr" + loc["chrom"], c - 1600, c + loc["right"] - loc["left"] + 400))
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
        bam = out / f"{s}_repeat_pairs.bam"
        if not bam.exists():
            extract_slice(urls[s], _regions(), bam, naming="ucsc", reference=a.ref, workers=2, with_read_group=False, dedupe=True)
        with ReadSource(str(bam), a.ref) as src:
            rec = {name: estimate(src, name) for name in LOCI}
        result["samples"][s] = rec
        (out / "result.json").write_text(json.dumps(result, indent=1, default=str))
        print(s, {n: (r.get("n_pairs"), r.get("most_likely"), round(max((r.get("posterior") or {0: 0}).values()), 2), r.get("span_mean"), r.get("control_mean")) for n, r in rec.items()}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
