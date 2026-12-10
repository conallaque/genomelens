# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Extract GIAB benchmark truth and truth-scope for GenomeLens's requested loci.

This module is deliberately INDEPENDENT of GenomeLens's own resolver stack. It
parses the benchmark VCF and the high-confidence BED with nothing but the
standard library, so that a comparison against it tests the resolver rather than
agreeing with it by construction.

TRUTH SCOPE IS NOT A GENOTYPE. The high-confidence BED says where a benchmark
comparison is valid. It does not say that loci outside it are reference, absent,
or uninteresting -- see docs/PUBLIC-REAL-GENOME-VALIDATION-PROTOCOL.md section 4.
A locus outside the confident region is scored OUTSIDE_TRUTH_SCOPE and is
excluded from every concordance denominator.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.hg002_truth` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.hg002_truth"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "hg002_truth", _sys.modules[__name__])

import bisect
import gzip
from dataclasses import dataclass, field
from pathlib import Path

#: The benchmark covers autosomes only; the tabix index reports 22 sequences.
BENCHMARK_CHROMS = frozenset(str(i) for i in range(1, 23))


@dataclass(frozen=True)
class TruthCall:
    """One benchmark record at a requested position."""

    chrom: str
    pos: int
    ref: str
    alt: tuple[str, ...]
    gt: str
    in_confident_region: bool
    filt: str = "PASS"

    @property
    def is_indel(self) -> bool:
        return any(len(a) != len(self.ref) for a in self.alt)

    @property
    def is_multiallelic(self) -> bool:
        return len(self.alt) > 1

    @property
    def variant_class(self) -> str:
        if self.is_multiallelic:
            return "multiallelic"
        a = self.alt[0]
        if len(a) == len(self.ref):
            return "SNV"
        return "insertion" if len(a) > len(self.ref) else "deletion"

    def alleles(self) -> tuple[str, ...] | None:
        """Genotype as explicit alleles, or None when not callable.

        Phasing is irrelevant to genotype identity, so `1|0` and `0/1` return
        the same unordered pair; the caller compares as a multiset.
        """
        sep = "|" if "|" in self.gt else "/"
        parts = self.gt.split(sep)
        if any(p in (".", "") for p in parts):
            return None
        out: list[str] = []
        for p in parts:
            i = int(p)
            out.append(self.ref if i == 0 else self.alt[i - 1])
        return tuple(out)


@dataclass
class ConfidentRegions:
    """Sorted per-chromosome intervals from the high-confidence BED."""

    starts: dict[str, list[int]] = field(default_factory=dict)
    ends: dict[str, list[int]] = field(default_factory=dict)

    @classmethod
    def load(cls, path: str | Path) -> "ConfidentRegions":
        starts: dict[str, list[tuple[int, int]]] = {}
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                if not line or line[0] in "#t":       # skip track/browser lines
                    continue
                parts = line.split("\t")
                if len(parts) < 3:
                    continue
                c = _norm_chrom(parts[0])
                starts.setdefault(c, []).append((int(parts[1]), int(parts[2])))
        obj = cls()
        for c, ivs in starts.items():
            ivs.sort()
            obj.starts[c] = [a for a, _ in ivs]
            obj.ends[c] = [b for _, b in ivs]
        return obj

    def contains(self, chrom: str, pos: int) -> bool:
        """Whether a 1-based position falls in a confident region.

        BED is half-open and 0-based, so a 1-based position p maps to the
        0-based coordinate p-1 and the test is start <= p-1 < end.
        """
        c = _norm_chrom(chrom)
        s = self.starts.get(c)
        if not s:
            return False
        i = bisect.bisect_right(s, pos - 1) - 1
        return i >= 0 and pos - 1 < self.ends[c][i]

    @property
    def region_count(self) -> int:
        return sum(len(v) for v in self.starts.values())


def _norm_chrom(c: str) -> str:
    c = c.strip()
    return c[3:] if c.lower().startswith("chr") else c


def load_truth(vcf_path: str | Path, wanted: dict[str, set[int]],
               regions: ConfidentRegions) -> dict[tuple[str, int], TruthCall]:
    """Stream the benchmark VCF once, keeping records at `wanted` positions.

    `wanted` maps normalized chromosome to the set of 1-based positions to
    capture. A single streaming pass is used rather than random access so this
    module needs no tabix binding, and so the cost is independent of how many
    loci are requested.
    """
    out: dict[tuple[str, int], TruthCall] = {}
    with gzip.open(vcf_path, "rt", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.split("\t", 10)
            if len(f) < 10:
                continue
            c = _norm_chrom(f[0])
            positions = wanted.get(c)
            if not positions:
                continue
            pos = int(f[1])
            if pos not in positions:
                continue
            gt = f[9].split(":", 1)[0].strip()
            out[(c, pos)] = TruthCall(
                chrom=c, pos=pos, ref=f[3], alt=tuple(f[4].split(",")),
                gt=gt, filt=f[6],
                in_confident_region=regions.contains(c, pos))
    return out


__all__ = ["TruthCall", "ConfidentRegions", "load_truth", "BENCHMARK_CHROMS"]
