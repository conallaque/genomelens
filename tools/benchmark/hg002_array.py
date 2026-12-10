# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Read a consumer-array export at a restricted set of loci.

DATA MINIMIZATION IS STRUCTURAL HERE. `read_array` takes the rsIDs it is allowed
to look at and returns nothing else, so no caller can accidentally materialize a
whole-genome genotype table from a validation run. The full file stays on disk.

Orientation: consumer array exports in this family declare calls on the plus
strand of the reference assembly, which is the same convention as a VCF's
REF/ALT. Comparisons against a benchmark therefore need no strand flip in the
general case -- but they DO need the build to match, since the array here is
GRCh37 and the benchmark is GRCh38. Positions are not comparable across those;
rsIDs are the join key. Per-locus exceptions to the declared orientation exist
and are detected empirically rather than assumed away.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.hg002_array` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.hg002_array"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "hg002_array", _sys.modules[__name__])

from dataclasses import dataclass
from pathlib import Path

#: No-call tokens seen across consumer array export formats.
NO_CALL = frozenset({"--", "00", "", "NN"})


@dataclass(frozen=True)
class ArrayCall:
    rsid: str
    chrom: str
    pos: int
    genotype: str

    @property
    def is_no_call(self) -> bool:
        return self.genotype.upper() in NO_CALL

    def alleles(self) -> tuple[str, ...] | None:
        """Unordered alleles, or None for a no-call.

        A single-character genotype is a haploid call (chrY, chrM, and male chrX
        on most array exports) and is returned as a one-allele tuple rather than
        being padded to diploid -- padding would silently invent a second allele.

        Some export formats represent indels with placeholder letters instead of
        sequence. Those tokens are returned unchanged; reconciling a placeholder
        against a sequence-valued benchmark allele is a representation problem
        and is classified as such by the caller, never as a genotype mismatch.
        """
        if self.is_no_call:
            return None
        return tuple(self.genotype.upper())


def read_array(path: str | Path, wanted: set[str]) -> dict[str, ArrayCall]:
    """Return calls for `wanted` rsIDs only. Other rows are discarded unread."""
    out: dict[str, ArrayCall] = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4 or f[0] not in wanted:
                continue
            pos = f[2].strip()
            out[f[0]] = ArrayCall(rsid=f[0], chrom=f[1].strip(),
                                  pos=int(pos) if pos.isdigit() else 0,
                                  genotype=f[3].strip())
    return out


def assay_scope(path: str | Path) -> dict[str, int]:
    """Row counts per chromosome, for reporting what the assay covers.

    Reads only the chromosome column, so this does not build a genotype table.
    """
    counts: dict[str, int] = {}
    with open(path, encoding="utf-8", errors="replace") as fh:
        for line in fh:
            if not line or line[0] == "#":
                continue
            f = line.split("\t", 3)
            if len(f) < 3:
                continue
            c = f[1].strip()
            counts[c] = counts.get(c, 0) + 1
    return counts


__all__ = ["ArrayCall", "read_array", "assay_scope", "NO_CALL"]
