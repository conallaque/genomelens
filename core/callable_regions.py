# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""External callability evidence: regions a locus can be called confidently in.

WHY THIS EXISTS. A variant-only callset -- a benchmark truth set, a filtered
clinical callset, an exome VCF -- contains no reference blocks. Absence of a row
in such a file is therefore NOT evidence of homozygous reference, and the
resolver correctly refuses to read it as one. But an accompanying region
definition often *does* carry that evidence: it states where the producer
asserts confident calls, so inside it an absent variant is a positive assertion
of reference.

That evidence lives in a separate file, so the resolver needs a channel for it.
This module is that channel, and it is deliberately generic:

* It knows nothing about any particular benchmark. It consumes BED-like
  intervals and reports coverage. Which project produced them, and what their
  confidence means, is the caller's provenance to carry.
* It is OPT-IN. A mask must be passed explicitly to `resolve_locus`. Ordinary
  ingestion -- consumer arrays, user gVCFs -- is unchanged and cannot acquire
  one implicitly, because "this locus is confidently reference" is a claim the
  producer has to make, not one the pipeline may assume.

COORDINATE CONVENTION. BED is 0-based and half-open: `chr1 10 20` covers
0-based 10..19, which is 1-based 11..20. Positions passed to `covers()` are
1-based, matching the registry and VCF convention, and the conversion happens
here exactly once.
"""

from __future__ import annotations

import bisect
import contextlib
from dataclasses import dataclass, field
from pathlib import Path


#: Variant classes a region mask can be asked about. Kept apart because a
#: guarantee about substitutions is not a guarantee about length changes --
#: detecting an indel is a different problem from detecting a base swap, and a
#: producer may be confident about one and not the other at the same position.
VC_SNV = "snv"
VC_INSERTION = "insertion"
VC_DELETION = "deletion"
VC_MULTIALLELIC = "multiallelic"
VC_UNKNOWN = "unknown"


def classify_registry_variant(ref, alt) -> str:
    """Variant class implied by a registry REF/ALT pair.

    An empty REF or ALT is an insertion/deletion written in the style that
    omits the anchoring base, so length comparison alone would call it a
    substitution. That representation is why this lives in one place.
    """
    r = str(ref or "").strip().upper()
    # AN UNSTATED ALT IS NOT AN EMPTY ALT. `None` means the registry did not
    # record one; `""` means it recorded a deletion in the style that omits the
    # anchoring base. Conflating them classifies every alt-less substitution as
    # a deletion, which then fails the indel guard and silently withholds a
    # call the mask was entitled to make.
    if alt is None:
        if r == "":
            return VC_UNKNOWN
        return VC_SNV if len(r) == 1 else VC_DELETION
    a = str(alt).strip().upper()
    if "," in a:
        # A MULTIALLELIC SITE IS NOT AUTOMATICALLY AN INDEL SITE. When the
        # reference and every alternate are single bases, the site is a
        # substitution that happens to have more than one observed alternate,
        # and its homozygous-reference state is as well defined as any SNV's.
        # Classifying it as "multiallelic" and routing it through the indel
        # guarantee withheld 156 perfectly ordinary substitutions in the HG002
        # run -- they scored as matches against truth while every consumer
        # reading an allele string still saw nothing.
        parts = [x for x in a.split(",") if x]
        if len(r) == 1 and parts and all(len(x) == 1 for x in parts):
            return VC_SNV
        return VC_MULTIALLELIC
    if r == "" and a == "":
        return VC_UNKNOWN
    if r == "":
        return VC_INSERTION
    if a == "":
        return VC_DELETION
    if len(r) == len(a) == 1:
        return VC_SNV
    if len(a) > len(r):
        return VC_INSERTION
    if len(a) < len(r):
        return VC_DELETION
    return VC_UNKNOWN


def _norm_chrom(c: str) -> str:
    c = str(c or "").strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    return c.upper()


@dataclass(frozen=True)
class CallableRegionMask:
    """Regions in which a producer asserts confident calls.

    `name`, `source` and `assembly` are provenance, not decoration: a mask
    asserts reference state at loci with no other evidence, so an artifact
    reporting such a call has to be able to say which file licensed it and
    against which assembly. `assembly` is compared by the caller -- a GRCh37
    mask over GRCh38 coordinates is silently wrong, and nothing in the interval
    arithmetic can detect it.
    """

    name: str
    assembly: str
    source: str = ""
    vouches_for_snvs: bool = True
    vouches_for_indels: bool = False
    """Whether an absent INDEL inside a confident region may be read as
    homozygous reference.

    Defaults to FALSE, and the default is the important part. A region file can
    mean many things -- capture targets, callable depth, mappability -- and most
    of them say nothing about whether the producer could detect an indel there.
    Reading indel absence as reference from such a file invents a negative call.

    Set TRUE only for a mask whose publisher states that ANY small variant not
    called inside the region is asserted absent. A small-variant benchmark
    truth region is the case that qualifies, because that assertion is exactly
    what makes it usable for counting false positives.
    """
    _starts: dict[str, list[int]] = field(default_factory=dict, repr=False)
    _ends: dict[str, list[int]] = field(default_factory=dict, repr=False)

    # ── construction ─────────────────────────────────────────────────────
    @classmethod
    def from_bed(cls, path: str | Path, *, name: str, assembly: str,
                 source: str = "", vouches_for_snvs: bool = True,
                 vouches_for_indels: bool = False) -> "CallableRegionMask":
        starts: dict[str, list[tuple[int, int]]] = {}
        with open(path, encoding="utf-8") as fh:
            for line in fh:
                if not line.strip() or line[0] == "#":
                    continue
                if line.startswith(("track", "browser")):
                    continue
                f = line.split("\t")
                if len(f) < 3:
                    f = line.split()
                if len(f) < 3:
                    continue
                try:
                    lo, hi = int(f[1]), int(f[2])
                except ValueError:
                    continue
                starts.setdefault(_norm_chrom(f[0]), []).append((lo, hi))
        obj = cls(name=name, assembly=assembly, source=str(source or path),
                  vouches_for_snvs=vouches_for_snvs,
                  vouches_for_indels=vouches_for_indels)
        for chrom, ivs in starts.items():
            ivs.sort()
            merged: list[tuple[int, int]] = []
            for lo, hi in ivs:
                # Overlapping or touching intervals are merged so a position in
                # a seam is not missed by the single-interval binary search.
                if merged and lo <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
                else:
                    merged.append((lo, hi))
            obj._starts[chrom] = [a for a, _ in merged]
            obj._ends[chrom] = [b for _, b in merged]
        return obj

    @classmethod
    def from_intervals(cls, intervals, *, name: str, assembly: str,
                       source: str = "", vouches_for_snvs: bool = True,
                       vouches_for_indels: bool = False) -> "CallableRegionMask":
        """Build from `(chrom, start, end)` triples in BED convention."""
        obj = cls(name=name, assembly=assembly, source=source,
                  vouches_for_snvs=vouches_for_snvs,
                  vouches_for_indels=vouches_for_indels)
        grouped: dict[str, list[tuple[int, int]]] = {}
        for chrom, lo, hi in intervals:
            grouped.setdefault(_norm_chrom(chrom), []).append((int(lo), int(hi)))
        for chrom, ivs in grouped.items():
            ivs.sort()
            merged: list[tuple[int, int]] = []
            for lo, hi in ivs:
                if merged and lo <= merged[-1][1]:
                    merged[-1] = (merged[-1][0], max(merged[-1][1], hi))
                else:
                    merged.append((lo, hi))
            obj._starts[chrom] = [a for a, _ in merged]
            obj._ends[chrom] = [b for _, b in merged]
        return obj

    # ── semantics ────────────────────────────────────────────────────────
    def vouches_for(self, variant_class: str) -> bool:
        """Whether this mask's guarantee extends to `variant_class`.

        An unrecognized class returns False: a mask vouches for what its
        publisher described, and an unknown representation is not that.
        """
        if variant_class == VC_SNV:
            return self.vouches_for_snvs
        if variant_class in (VC_INSERTION, VC_DELETION, VC_MULTIALLELIC):
            return self.vouches_for_indels
        return False

    # ── queries ──────────────────────────────────────────────────────────
    def covers(self, chrom, pos) -> bool:
        """Whether 1-based `pos` on `chrom` lies in a confident region."""
        try:
            p = int(pos)
        except (TypeError, ValueError):
            return False
        c = _norm_chrom(chrom)
        starts = self._starts.get(c)
        if not starts:
            return False
        i = bisect.bisect_right(starts, p - 1) - 1
        return i >= 0 and (p - 1) < self._ends[c][i]

    def has_chromosome(self, chrom) -> bool:
        """Whether the mask describes this chromosome at all.

        Distinguishes "outside the confident regions of a chromosome the mask
        covers" from "a chromosome this mask says nothing about". The second is
        not evidence of anything and must not be reported as outside-scope.
        """
        return _norm_chrom(chrom) in self._starts

    @property
    def region_count(self) -> int:
        return sum(len(v) for v in self._starts.values())

    @property
    def chromosomes(self) -> tuple[str, ...]:
        return tuple(sorted(self._starts))

    def provenance(self) -> dict:
        return {"name": self.name, "assembly": self.assembly,
                "source": self.source, "regions": self.region_count,
                "chromosomes": len(self._starts),
                "vouches_for_snvs": self.vouches_for_snvs,
                "vouches_for_indels": self.vouches_for_indels}


#: Builds for which coordinate back-fill runs. A mask is only meaningful when
#: back-fill can populate the frame it is masking over.
BACKFILL_BUILDS = frozenset({"grch37", "grch38"})


def mask_is_safe_for_build(build) -> bool:
    """Whether an external region mask may be installed for `build`.

    A MASK OVER AN EMPTY FRAME VOUCHES FOR EVERYTHING. Position back-fill only
    runs for known builds; on any other build every curated locus is absent
    from the frame, so a mask would report all of them as confidently
    reference in one step. The safety property is therefore a property of the
    build, not of the mask, which is why it is checked before installation.
    """
    return str(build or "").strip().lower() in BACKFILL_BUILDS


# ── process-scoped active mask ───────────────────────────────────────────
# WHY A MODULE-SCOPED HANDLE. `resolve_locus` is reached from sixteen call
# sites across thirteen analysis modules, none of which take a callability
# parameter, so threading one through would mean changing every analyse_X
# signature in the project. The same problem is already solved the same way by
# `core.privacy_mode`, so this follows that pattern rather than inventing a
# second one.
#
# The safety property is that the default is None and nothing sets it
# implicitly: an ordinary run never acquires a mask, and a caller has to make
# a deliberate statement to install one. `use_mask` is the preferred entry
# point because it always restores, so a mask cannot leak out of the scope
# that asked for it -- which is what would otherwise make one test's mask
# quietly become another's.
_ACTIVE: "CallableRegionMask | None" = None


def active_mask():
    """The installed mask, or None. None means "no external evidence"."""
    return _ACTIVE


def set_active_mask(mask) -> None:
    global _ACTIVE
    _ACTIVE = mask


@contextlib.contextmanager
def use_mask(mask):
    """Install `mask` for the duration of the block, then restore."""
    global _ACTIVE
    previous = _ACTIVE
    _ACTIVE = mask
    try:
        yield mask
    finally:
        _ACTIVE = previous


__all__ = ["CallableRegionMask", "classify_registry_variant",
           "mask_is_safe_for_build", "BACKFILL_BUILDS",
           "active_mask", "set_active_mask", "use_mask",
           "VC_SNV", "VC_INSERTION", "VC_DELETION", "VC_MULTIALLELIC",
           "VC_UNKNOWN"]
