# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Run `core.indel_no_call_estimates` on PUBLIC 1000 Genomes genomes (2026-12-03). PUBLIC DATA ONLY. No public truth for these five sites is held, so this records what each estimate says and the evidence behind it.

    python3 -m tools.benchmark.validate_indel_no_call_estimates --ref GRCh38...fa --out DIR [--samples HG00096 ...]
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from core.indel_no_call_estimates import ESTIMATED_ROWS, attach_estimates_to_no_calls
from core.read_slices import extract_slice
from core.reads import ReadSource

DEFAULT = ("HG00096", "HG00097", "HG00100", "HG00257", "NA19430", "HG00125")


def _regions() -> list[tuple[str, int, int]]:
    out = []
    for spec in ESTIMATED_ROWS.values():
        if spec["method"] == "read_fraction":
            out.append(("chr" + spec["chrom"], spec["pos"] - 400, spec["pos"] + 400))
        else:
            mid = (spec["left"] + spec["right"]) // 2
            out.append(("chr" + spec["chrom"], spec["left"] - 2000, spec["right"] + 2000))
            for i in range(30):
                for sign in (-1, 1):
                    c = mid + sign * (20_000 + i * 6_000)
                    if c > 2000:
                        out.append(("chr" + spec["chrom"], c - 1600, c + (spec["right"] - spec["left"]) + 400))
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
        bam = out / f"{s}_indel_no_calls.bam"
        if not bam.exists():
            extract_slice(urls[s], _regions(), bam, naming="ucsc", reference=a.ref, workers=2, with_read_group=False, dedupe=True)
        rows = [{"rsid": r, "call_state": "no_call"} for r in ESTIMATED_ROWS]
        with ReadSource(str(bam), a.ref) as src:
            attach_estimates_to_no_calls(rows, src)
        result["samples"][s] = {r["rsid"]: r["read_estimate"] for r in rows}
        (out / "result.json").write_text(json.dumps(result, indent=1, default=str))
        print(s, {ESTIMATED_ROWS[r["rsid"]]["label"]: (r["read_estimate"].get("most_likely"), round(max((r["read_estimate"].get("posterior") or {0: 0}).values()), 2),
                                                       r["read_estimate"].get("reads_with_event"), r["read_estimate"].get("depth") or r["read_estimate"].get("n_pairs")) for r in rows}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
