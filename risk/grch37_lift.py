# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Move a GRCh37 allele inside one of the Neurodevelopment section's 38 genes to GRCh38, and check its reference base there (D28b, 2026-11-27).

WHY. Many existing genome files are GRCh37, and the rare-variant list (`risk/gene_rare_variants.py`) looks variants up in GRCh38 tables and names them against GRCh38 transcript models. A GRCh37 position read against
either would be wrong, so each GRCh37 allele is moved to GRCh38 first, and the list says that it was.

HOW. `data/intelligence_transcripts/lift_grch37_to_grch38.tsv.gz` holds, for the genes' GRCh37 spans, the stretches of the UCSC chain between the assemblies that move to exactly one place on the same chromosome and strand
(`tools/builders/build_grch37_gene_lift.py`; of the 10,255,488 bases in the spans 53 have no block). An allele moves only when ALL its reference bases lie in one stretch, and only when the GRCh38 reference genome holds the allele's
reference bases at the new position. An insertion or deletion is then written the way gnomAD writes it (left-aligned and trimmed against GRCh38), because the table is matched by the exact form.

FAIL-CLOSED. An allele that cannot be moved, or whose reference bases differ at the new position, is left out and counted by reason; it is never looked up at a guessed place, because an unseen allele at a wrong place would read as "not seen in
gnomAD". The reference genome is the installed `reference/genome/GRCh38.fa`; without it nothing is moved.
"""
from __future__ import annotations

import bisect
import functools
import gzip
from collections.abc import Mapping, Sequence
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
TABLE = ROOT / "data" / "intelligence_transcripts" / "lift_grch37_to_grch38.tsv.gz"


def _norm(contig: Any) -> str:
    c = str(contig or "").strip()
    return c[3:] if c.lower().startswith("chr") else c


class LiftTable:
    """GRCh37 positions to GRCh38 positions through the table's segments: per chromosome, 0-based half-open GRCh37 stretches and the offset to add."""

    def __init__(self, segments: Mapping[str, Sequence[tuple[int, int, int]]]):
        self._seg = {c: sorted(s) for c, s in segments.items()}
        self._starts = {c: [a for a, _, _ in s] for c, s in self._seg.items()}

    def to_grch38(self, contig: Any, pos: int, span: int = 1) -> int | None:
        """The 1-based GRCh38 position of the 1-based GRCh37 position `pos`, or None when it, or any of the `span` bases from it, is outside the segments or the bases are not in one segment."""
        c = _norm(contig)
        segs, starts = self._seg.get(c), self._starts.get(c)
        if not segs or span < 1:
            return None
        q0 = int(pos) - 1
        i = bisect.bisect_right(starts, q0) - 1
        if i < 0:
            return None
        a, b, off = segs[i]
        if not (a <= q0 and q0 + span <= b):
            return None
        return q0 + off + 1


def table_available() -> bool:
    """Whether the lift table is in this build. A commercial build leaves it out (`core/data_licence.py`, `grch37_gene_lift`: it is derived from a UCSC chain file whose terms allow non-commercial use only), and a GRCh37 file then gets one sentence."""
    return Path(TABLE).is_file()


@functools.lru_cache(maxsize=4)
def load_table(path: Path = TABLE) -> LiftTable:
    seg: dict[str, list[tuple[int, int, int]]] = {}
    with gzip.open(path, "rt", encoding="ascii") as fh:
        for line in fh:
            if line.startswith("#") or line.startswith("contig"):
                continue
            c, a, b, o = line.rstrip("\n").split("\t")
            seg.setdefault(c, []).append((int(a), int(b), int(o)))
    return LiftTable(seg)


def _contig(fa: Any, contig: str) -> str | None:
    for c in (contig, "chr" + contig):
        if c in fa.references:
            return c
    return None


def left_normalize(fa: Any, contig: str, pos: int, ref: str, alt: str) -> tuple[int, str, str]:
    """The allele written the way gnomAD writes it: left-aligned and trimmed against the reference (`fa`, a GRCh38 FASTA), one anchor base kept for an insertion or deletion. A substitution is returned as it is."""
    if len(ref) == 1 and len(alt) == 1:
        return pos, ref, alt
    name = _contig(fa, contig)
    ref, alt = ref.upper(), alt.upper()
    while ref and alt and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    while True:
        if ref and alt and ref[-1] == alt[-1]:
            ref, alt = ref[:-1], alt[:-1]
        elif (not ref or not alt) and pos > 1 and name is not None:
            pos -= 1
            base = fa.fetch(name, pos - 1, pos).upper()
            ref, alt = base + ref, base + alt
        else:
            break
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt, pos = ref[1:], alt[1:], pos + 1
    return pos, ref, alt


def lift_alleles(alleles: Mapping[str, Sequence[Mapping[str, Any]]], fasta_path: Path, table: LiftTable | None = None) -> tuple[dict[str, list[dict[str, Any]]], dict[str, int]]:
    """Move each GRCh37 allele ({chrom, pos, ref, alt, zygosity}, per gene) to GRCh38. Returns ({gene: [{**allele, "grch38": {chrom, pos, ref, alt}}]}, the counts of what could not be moved and why).

    Left out, and counted: "no_segment" (the position, or its reference bases, is not in one stretch of the table), "reference_differs" (the GRCh38 bases at the new position are not the allele's reference bases), "no_contig" (the
    GRCh38 reference does not hold the chromosome). An allele that moves is returned with its own GRCh37 fields unchanged and the GRCh38 form under "grch38"."""
    import pysam
    table = table if table is not None else load_table()
    fa = pysam.FastaFile(str(fasta_path))
    out: dict[str, list[dict[str, Any]]] = {}
    left = {"moved": 0, "no_segment": 0, "reference_differs": 0, "no_contig": 0}
    try:
        for gene, items in alleles.items():
            moved: list[dict[str, Any]] = []
            for a in items:
                contig, ref, alt = _norm(a["chrom"]), str(a["ref"]).upper(), str(a["alt"]).upper()
                p38 = table.to_grch38(contig, int(a["pos"]), len(ref))
                if p38 is None:
                    left["no_segment"] += 1
                    continue
                name = _contig(fa, contig)
                if name is None:
                    left["no_contig"] += 1
                    continue
                try:
                    there = fa.fetch(name, p38 - 1, p38 - 1 + len(ref)).upper()
                except (ValueError, KeyError):
                    left["no_segment"] += 1
                    continue
                if there != ref:
                    left["reference_differs"] += 1
                    continue
                p, r, v = left_normalize(fa, contig, p38, ref, alt)
                moved.append({**a, "grch38": {"chrom": contig, "pos": p, "ref": r, "alt": v}})
                left["moved"] += 1
            out[gene] = moved
    finally:
        fa.close()
    return out, left
