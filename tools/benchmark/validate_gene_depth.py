# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Validate the whole-gene read-depth screen (`core.gene_depth`) on PUBLIC 1000 Genomes genomes (G3 W-02 / H-08 / H-15 / L7, 2026-12-03).

    python3 -m tools.benchmark.validate_gene_depth --ref GRCh38_full_analysis_set_plus_decoy_hla.fa --out DIR [--samples HG00096 ...]

PUBLIC DATA ONLY: each sample's NYGC 30x CRAM is read remotely, region by region (core/read_slices.py), only the screened genes and their control windows. No person's genome is read.

TWO CHECKS. (1) SPECIFICITY on real genomes: the screen must not call a deletion or duplication of HNF1B, WT1, DBT, LRIG2 or GREB1L in a public genome (a rare real carrier would show; a systematic bias would
show in every sample). (2) SENSITIVITY by an in-silico heterozygous deletion: the genome's own reads over the gene are thinned to a half (a read is dropped when its name hashes odd), which is what losing
one of two copies does to read depth, and the screen must then say one copy is consistent. The second check proves the thresholds can see a deletion; it is not a measurement of a real deletion.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from core import gene_depth as G
from core.read_slices import extract_slice
from core.reads import ReadSource

DEFAULT = ("HG00096", "HG00097", "HG00100", "HG00257", "NA19430", "HG00125")


def _regions() -> list[tuple[str, int, int]]:
    out: list[tuple[str, int, int]] = []
    for g in G.NAMED:
        lo, hi = G.GENES[g]["span"]
        out.append((G.GENES[g]["chrom"], lo - 1, hi))
        out += G.controls_for(g)
    return out


def _thin(src: str, dst: str, gene: str) -> None:
    """Copy `src` to `dst` dropping half the reads (by name hash) that overlap `gene`'s span."""
    import pysam
    lo, hi = G.GENES[gene]["span"]
    chrom = G.GENES[gene]["chrom"]
    with pysam.AlignmentFile(src, "rb") as a, pysam.AlignmentFile(dst, "wb", template=a) as b:
        for r in a.fetch():
            if r.reference_name.replace("chr", "") == chrom and r.reference_end and r.reference_start < hi and r.reference_end > lo - 1 and int(hashlib.md5(r.query_name.encode()).hexdigest(), 16) % 2:
                continue
            b.write(r)
    pysam.index(dst)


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
        bam = out / f"{s}_gene_depth.bam"
        if not bam.exists():
            extract_slice(urls[s], _regions(), bam, naming="ucsc", reference=a.ref, workers=2, with_read_group=False, dedupe=True)
        rec: dict = {"normal": {}, "in_silico_one_copy": {}}
        with ReadSource(str(bam), a.ref) as src:
            for g in G.NAMED:
                rec["normal"][g] = G.gene_copy_state(src, g)
        for g in G.NAMED:
            thin = out / f"{s}_{g}_thinned.bam"
            _thin(str(bam), str(thin), g)
            with ReadSource(str(thin), a.ref) as src:
                rec["in_silico_one_copy"][g] = G.gene_copy_state(src, g)
            thin.unlink(missing_ok=True)
            Path(str(thin) + ".bai").unlink(missing_ok=True)
        result["samples"][s] = rec
        (out / "result.json").write_text(json.dumps(result, indent=1))
        print(s, {g: (rec["normal"][g].get("ratio"), rec["normal"][g]["state"]) for g in G.NAMED}, flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
