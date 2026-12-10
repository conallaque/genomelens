#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Classify every coordinate assertion in the repository against cached dbSNP truth.

Regenerates ``data/coordinate_quality.tsv``. Offline and idempotent: the only
inputs are files already in the tree.

    python3 tools/audit_coordinate_quality.py            # rewrite the TSV
    python3 tools/audit_coordinate_quality.py --check     # exit 1 if it would change
    python3 tools/audit_coordinate_quality.py --summary   # counts to stdout

Why a separate audit rather than a test
---------------------------------------
A coordinate that is wrong does not raise. It silently reads the wrong base,
and downstream that becomes a wrong dosage, a wrong carrier call and a wrong
dollar figure. So the failure mode this file exists to catch is a *quiet* one,
and the only way to catch it is to re-derive every asserted position from an
independent source and diff.

The five classifications
------------------------
``VERIFIED_GRCH38``
    The stored position equals the dbSNP GRCh38 placement AND, where the source
    also asserts a REF/ancestral base, that base equals the shipped assembly at
    that position. Both halves are required: a right position with a
    minus-strand allele letter is not a verified assertion, it is a verified
    position carrying an unverified allele, and the code that reads it cannot
    tell the difference.
``VERIFIED_OTHER_BUILD``
    The stored position is demonstrably the GRCh37 placement of the same
    variant. Demonstrably means: the local GRCh37-minus-GRCh38 offset, derived
    independently from the cached dual-build ClinVar tables, carries the dbSNP
    GRCh38 position onto exactly the stored value. See ``local_offset``.
``CONFLICTING``
    Disagrees with dbSNP and the other-build hypothesis was tested and failed.
``UNRESOLVED``
    No usable GRCh38 placement exists for the rsID in the cached dbSNP table --
    withdrawn rsID, scaffold-only placement, or the rsID is outside the cached
    table's coverage.
``MISSING``
    The source asserts an allele but no coordinate at all.

Never infers a coordinate. An UNRESOLVED or MISSING row stays empty; a guessed
position is worse than an absent one because it looks like evidence.
"""

from __future__ import annotations
# Restructure Phase 6: `tools.audit_coordinate_quality` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.audit_coordinate_quality"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "audit_coordinate_quality", _sys.modules[__name__])

import argparse
import bisect
import collections
import csv
import gzip
import json
import re
import sys
from pathlib import Path
from typing import Iterable, Iterator, NamedTuple

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))

OUT_TSV = ROOT / "data" / "coordinate_quality.tsv"
DBSNP_TSV = ROOT / "data" / "dbsnp_alleles.tsv"
CLINVAR37 = ROOT / "reference" / "clinvar" / "clinvar_plp_grch37.tsv.gz"
CLINVAR38 = ROOT / "reference" / "clinvar" / "clinvar_plp_grch38.tsv.gz"

COLUMNS = [
    "source", "rsid", "stored_chrom", "stored_pos", "stored_ref",
    "assembly_ref_at_stored_pos", "dbsnp_chrom", "dbsnp_pos", "dbsnp_ref",
    "delta_bp", "classification", "evidence", "recommended_action",
]

VERIFIED_GRCH38 = "VERIFIED_GRCH38"
VERIFIED_OTHER_BUILD = "VERIFIED_OTHER_BUILD"
CONFLICTING = "CONFLICTING"
UNRESOLVED = "UNRESOLVED"
MISSING = "MISSING"

_COMPLEMENT = {"A": "T", "T": "A", "C": "G", "G": "C"}


# ── dbSNP ground truth ───────────────────────────────────────────────────────

class DbSnp(NamedTuple):
    rsid: str
    chrom: str
    pos: int | None
    ref: str
    alts: tuple[str, ...]
    note: str


def load_dbsnp(path: Path = DBSNP_TSV) -> dict[str, DbSnp]:
    out: dict[str, DbSnp] = {}
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            raw = (r.get("pos_grch38_1based") or "").strip()
            alts = tuple(a for a in (r.get("alts") or "").split(",") if a and a != "-")
            out[r["rsid"]] = DbSnp(
                rsid=r["rsid"],
                chrom=(r.get("chrom") or "").strip(),
                pos=int(raw) if raw else None,
                ref=(r.get("ref") or "").strip(),
                alts=alts,
                note=(r.get("note") or "").strip(),
            )
    return out


# ── local liftover offset, derived from the cached dual-build ClinVar tables ──
#
# There is no chain file in the tree and no network, so the GRCh37 placement of
# a variant cannot be looked up. It can, however, be *measured*. ClinVar ships
# the same P/LP assertions under both builds, and the two distilled tables in
# reference/clinvar are that same content twice. Take the GRCh38 records around
# a locus, find GRCh37 records carrying an identical (REF, ALT) within a wide
# radius, and histogram (pos37 - pos38). The true local offset appears as a
# sharp mode backed by many pairs; coincidental (REF, ALT) matches scatter.
#
# The mode is required to dominate the runner-up, and adjacent offsets are
# merged first because ClinVar spells indels one base apart between builds --
# without that merge a clean locus splits into two half-height modes and looks
# ambiguous. Windows are tried tightest-first so the offset returned is as
# local as the evidence allows.

_LADDER = (25_000, 100_000, 250_000, 1_000_000, 3_000_000)
_MIN_MODE = 8
_DOMINANCE = 3.0


def _load_clinvar(path: Path) -> dict[str, list[tuple[int, str, str]]]:
    by: dict[str, list[tuple[int, str, str]]] = collections.defaultdict(list)
    with gzip.open(path, "rt") as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            try:
                pos = int(r["pos"])
            except (ValueError, KeyError, TypeError):
                continue
            by[r["chrom"]].append((pos, r["ref"], r["alt"]))
    for c in by:
        by[c].sort()
    return dict(by)


class LiftoverProbe:
    """Measures the local GRCh37-minus-GRCh38 offset. Results are memoised."""

    def __init__(self) -> None:
        self._c37 = _load_clinvar(CLINVAR37)
        self._c38 = _load_clinvar(CLINVAR38)
        self._cache: dict[tuple[str, int], tuple[int | None, int, int, int | None]] = {}

    @staticmethod
    def _slice(tbl, chrom: str, pos: int, half: int):
        lst = tbl.get(str(chrom), [])
        lo = bisect.bisect_left(lst, (pos - half, "", ""))
        hi = bisect.bisect_right(lst, (pos + half, "￿", "￿"))
        return lst[lo:hi]

    def offset(self, chrom: str, pos38: int):
        """(offset37_minus_38, n_supporting_pairs, n_runner_up, window_half_bp).

        offset is None when no window produced a dominant mode -- the locus is
        untestable from the cached tables, which is reported as such rather
        than smoothed over.
        """
        key = (str(chrom), int(pos38))
        if key in self._cache:
            return self._cache[key]
        best: tuple[int | None, int, int, int | None] = (None, 0, 0, None)
        for half in _LADDER:
            radius = max(4_000_000, 4 * half)
            anchors = self._slice(self._c38, chrom, pos38, half)
            if not anchors:
                continue
            idx: dict[tuple[str, str], list[int]] = collections.defaultdict(list)
            for p, ref, alt in self._slice(self._c37, chrom, pos38, radius):
                idx[(ref, alt)].append(p)
            hist: collections.Counter[int] = collections.Counter()
            for p38, ref, alt in anchors:
                for p37 in idx.get((ref, alt), ()):
                    hist[p37 - p38] += 1
            if not hist:
                continue
            # ClinVar spells the same indel one base apart between builds, so a
            # clean locus splits into two adjacent half-height modes. Take the
            # single tallest offset as the representative and credit it with its
            # immediate neighbors; the runner-up must come from outside that
            # neighbourhood, or two overlapping windows onto the same true mode
            # tie with each other and a decisive locus reads as ambiguous.
            top = max(hist, key=lambda o: (hist[o], -abs(o)))
            n = hist[top] + hist.get(top - 1, 0) + hist.get(top + 1, 0)
            runner = max((hist[o] + hist.get(o - 1, 0) + hist.get(o + 1, 0)
                          for o in hist if abs(o - top) > 2), default=0)
            if n >= _MIN_MODE and n >= _DOMINANCE * max(1, runner):
                best = (top, n, runner, half)
                break
            if n > best[1]:
                best = (None, n, runner, half)
        self._cache[key] = best
        return best


# ── assembly ─────────────────────────────────────────────────────────────────

class Assembly:
    """Lazy wrapper so --summary on a machine without the FASTA still runs."""

    def __init__(self) -> None:
        self._ref = None
        self._failed = False

    def base(self, chrom: str, pos1: int, length: int = 1) -> str:
        """1-based inclusive start, `length` bases. '' when unavailable."""
        if self._failed:
            return ""
        if self._ref is None:
            try:
                from core.variant_norm import Reference
                self._ref = Reference()
            except Exception:
                self._failed = True
                return ""
        try:
            return self._ref.fetch(str(chrom), pos1 - 1, pos1 - 1 + length)
        except Exception:
            return ""


# ── indel reconciliation ─────────────────────────────────────────────────────
#
# dbSNP's cached alleles are SPDI-shaped and a deletion's ALT can be empty, so
# an indel's stored VCF-style spelling legitimately sits one base from dbSNP's
# position. Comparing the raw integers would flag data/carrier_coordinates.tsv
# -- which documents itself as left-aligned and REF-verified -- as conflicting.
# Both spellings are therefore canonicalized before the position is judged.

def _spdi_to_vcf(asm: Assembly, chrom: str, pos: int, ref: str, alt: str
                 ) -> tuple[int, str, str] | None:
    """SPDI-ish (possibly empty-allele) form -> VCF-style. None if impossible."""
    ref, alt = (ref or "").upper(), (alt or "").upper()
    if ref and alt:
        return pos, ref, alt
    anchor = asm.base(chrom, pos - 1)
    if not anchor:
        return None
    if ref and not alt:                      # pure deletion
        return pos - 1, anchor + ref, anchor
    if alt and not ref:                      # pure insertion
        return pos - 1, anchor, anchor + alt
    return None


def _canonical(chrom: str, pos: int, ref: str, alt: str):
    try:
        from core import variant_norm as vn
        if _canonical._ref is None:                      # type: ignore[attr-defined]
            _canonical._ref = vn.Reference()             # type: ignore[attr-defined]
        c = vn.normalize(_canonical._ref, str(chrom), int(pos),  # type: ignore[attr-defined]
                         ref, alt, verify_ref=True)
        return (str(c.chrom), int(c.pos), str(c.ref), str(c.alt))
    except Exception:
        return None


_canonical._ref = None  # type: ignore[attr-defined]


def indel_agrees(asm: Assembly, stored_chrom: str, stored_pos: int,
                 stored_ref: str, stored_alts: tuple[str, ...], d: DbSnp
                 ) -> tuple[bool, str]:
    """True when any stored spelling canonicalizes onto any dbSNP ALT."""
    ours = [c for c in (_canonical(stored_chrom, stored_pos, stored_ref, x)
                        for x in stored_alts) if c is not None]
    if not ours:
        return False, ("no stored spelling at this position could be left-aligned against "
                       "the assembly, which is itself a REF-verification failure")
    cands: list[tuple[tuple[str, int, str, str], str]] = []
    for alt in (d.alts or ("",)):
        v = _spdi_to_vcf(asm, d.chrom, d.pos or 0, d.ref, alt)
        if v is None:
            continue
        got = _canonical(d.chrom, v[0], v[1], v[2])
        if got is not None:
            cands.append((got, alt or "-"))
    for got, alt in cands:
        for mine in ours:
            if got == mine:
                return True, (f"left-aligned canonical {mine[0]}:{mine[1]} {mine[2]}>{mine[3]} "
                              f"equals dbSNP SPDI {d.chrom}:{d.pos} {d.ref}>{alt} "
                              f"after normalization; the raw position difference is a "
                              f"representation convention, not a build difference")
    return False, (f"stored canonical {'; '.join(f'{c[1]} {c[2]}>{c[3]}' for c in ours)} "
                   f"does not equal any dbSNP ALT canonicalized at {d.chrom}:{d.pos} "
                   f"({'; '.join(f'{c[1]} {c[2]}>{c[3]}' for c, _ in cands) or 'none derivable'})")


def alt_str(d: DbSnp) -> str:
    return ",".join(d.alts) if d.alts else "-"


# ── one assertion in, one classified row out ─────────────────────────────────

class Assertion(NamedTuple):
    source: str
    rsid: str
    chrom: str | None
    pos: int | None
    ref: str | None          # REF / ancestral / plus-strand base the source asserts
    alt: str | None          # comma-joined when a site is multiallelic
    note: str = ""           # source-specific context folded into evidence

    @property
    def alts(self) -> tuple[str, ...]:
        return tuple(x for x in (self.alt or "").split(",") if x and x != "-")


def classify(a: Assertion, dbsnp: dict[str, DbSnp], asm: Assembly,
             probe: LiftoverProbe) -> dict[str, str]:
    d = dbsnp.get(a.rsid)
    row = {c: "" for c in COLUMNS}
    row.update(source=a.source, rsid=a.rsid,
               stored_chrom=str(a.chrom or ""),
               stored_pos=str(a.pos) if a.pos else "",
               stored_ref=(a.ref or ""))
    if d is not None:
        row["dbsnp_chrom"] = d.chrom
        row["dbsnp_pos"] = str(d.pos) if d.pos else ""
        row["dbsnp_ref"] = d.ref

    ref_len = max(1, len(a.ref or ""))
    if a.pos and a.chrom:
        row["assembly_ref_at_stored_pos"] = asm.base(a.chrom, a.pos, ref_len)
    asm_here = row["assembly_ref_at_stored_pos"]

    # ── MISSING: an allele is asserted, a coordinate is not ──
    if a.pos is None or a.chrom is None:
        row["classification"] = MISSING
        bits = [a.note] if a.note else []
        if d is not None and d.pos:
            bits.append(f"dbSNP places this rsID at {d.chrom}:{d.pos} {d.ref}>{alt_str(d)}, "
                        f"but the source records no coordinate, so the allele letter "
                        f"cannot be checked against the assembly where it is stored")
        elif d is not None:
            bits.append(f"dbSNP has no usable GRCh38 placement either ({d.note or 'no note'})")
        row["evidence"] = "; ".join(bits) or "source asserts an allele with no coordinate"
        row["recommended_action"] = (
            "back-fill chrom/pos from data/dbsnp_alleles.tsv and re-verify the "
            "asserted allele against the assembly at that position"
            if d is not None and d.pos else
            "no coordinate available offline; leave unresolved and record why")
        return row

    # ── UNRESOLVED: no ground truth to compare against ──
    if d is None:
        row["classification"] = UNRESOLVED
        row["evidence"] = (
            f"{a.rsid} is absent from data/dbsnp_alleles.tsv, whose coverage is the "
            f"rsIDs claimed by tools/refresh_dbsnp_alleles.claimed_rsids(); no offline "
            f"GRCh38 placement exists to compare against"
            + (f". {a.note}" if a.note else ""))
        row["recommended_action"] = ("extend claimed_rsids() to cover this source, refresh "
                                     "data/dbsnp_alleles.tsv, then re-run this audit")
        return row
    if d.pos is None:
        row["classification"] = UNRESOLVED
        row["evidence"] = (f"dbSNP has no primary-chromosome GRCh38 placement for {a.rsid}: "
                           f"{d.note or 'no placement recorded'}"
                           + (f". {a.note}" if a.note else ""))
        row["recommended_action"] = ("do not repair the coordinate: the rsID itself is not "
                                     "placeable. Retire the assertion or re-key it onto a "
                                     "current rsID")
        return row

    same_chrom = str(a.chrom) == d.chrom
    delta = (d.pos - a.pos) if same_chrom else None
    row["delta_bp"] = str(delta) if delta is not None else ""

    is_indel = (len(a.ref or "") > 1 or any(len(x) > 1 for x in a.alts)
                or len(d.ref) > 1 or any(len(x) > 1 for x in d.alts))

    # ── indels: judge the canonical form, not the raw integer ──
    if is_indel and a.alts:
        ok, why = indel_agrees(asm, str(a.chrom), a.pos, a.ref or "", a.alts, d)
        if ok:
            row["classification"] = VERIFIED_GRCH38
            row["evidence"] = why + (f". {a.note}" if a.note else "")
            row["recommended_action"] = "none"
            return row
        row["classification"] = CONFLICTING
        row["evidence"] = why + (f". {a.note}" if a.note else "")
        row["recommended_action"] = ("re-derive from dbSNP SPDI and left-align with "
                                     "core.variant_norm.normalize before storing")
        return row

    # ── position agrees ──
    if same_chrom and a.pos == d.pos:
        if not a.ref:
            row["classification"] = VERIFIED_GRCH38
            row["evidence"] = (f"position equals the dbSNP GRCh38 placement "
                               f"{d.chrom}:{d.pos}; the source asserts no REF base, so no "
                               f"allele-level check was possible (assembly base here is "
                               f"{asm_here or 'unavailable'})"
                               + (f". {a.note}" if a.note else ""))
            row["recommended_action"] = ("none for the coordinate; consider carrying a REF "
                                         "base so the position is self-checking")
            return row
        if a.ref == asm_here:
            row["classification"] = VERIFIED_GRCH38
            row["evidence"] = (f"position equals the dbSNP GRCh38 placement {d.chrom}:{d.pos} "
                               f"and the stored REF {a.ref} equals the shipped assembly base "
                               f"at that position" + (f". {a.note}" if a.note else ""))
            row["recommended_action"] = "none"
            return row
        # Position right, allele letter wrong -- diagnose which way.
        diag = _allele_diagnosis(a.ref, a.alts, asm_here, d)
        row["classification"] = CONFLICTING
        row["evidence"] = (f"position equals the dbSNP GRCh38 placement {d.chrom}:{d.pos}, "
                           f"but the stored REF {a.ref} is not the assembly base {asm_here} "
                           f"there (dbSNP REF {d.ref}) -- {diag}"
                           + (f". {a.note}" if a.note else ""))
        row["recommended_action"] = (
            "coordinate is correct; repair the ALLELE. Re-record on the plus strand from "
            "the assembly base and dbSNP ALT, then re-check every consumer that matches "
            "this letter against a genotype")
        return row

    # ── position disagrees: test the other-build hypothesis before condemning ──
    off, n, runner, half = probe.offset(d.chrom, d.pos)
    if off is not None:
        pred37 = d.pos + off
        if same_chrom and a.pos == pred37:
            row["classification"] = VERIFIED_OTHER_BUILD
            row["evidence"] = (
                f"stored {a.chrom}:{a.pos}; dbSNP GRCh38 {d.chrom}:{d.pos}; delta {delta:+d}. "
                f"The local GRCh37-minus-GRCh38 offset measured from the cached dual-build "
                f"ClinVar tables is {off:+d} bp ({n} supporting (REF,ALT)-identical pairs "
                f"within +/-{half} bp, runner-up mode {runner}), so the GRCh37 placement is "
                f"{d.chrom}:{pred37} -- exactly the stored value. This is a GRCh37 coordinate "
                f"in a field named GRCh38"
                + (f". {a.note}" if a.note else ""))
            row["recommended_action"] = (
                f"replace with the GRCh38 placement {d.chrom}:{d.pos}; move {a.pos} into the "
                f"GRCh37 field, which is currently empty for this record")
            return row
        row["classification"] = CONFLICTING
        row["evidence"] = (
            f"stored {a.chrom}:{a.pos}; dbSNP GRCh38 {d.chrom}:{d.pos}; "
            f"delta {delta:+d} bp." if delta is not None else
            f"stored chrom {a.chrom} != dbSNP chrom {d.chrom}.")
        row["evidence"] += (
            f" Other-build hypothesis tested and REJECTED: the local "
            f"GRCh37-minus-GRCh38 offset is {off:+d} bp ({n} supporting pairs within "
            f"+/-{half} bp, runner-up {runner}), placing the GRCh37 coordinate at "
            f"{d.chrom}:{pred37}, which is not the stored value"
            f"{_offbyone_note(asm, a, d, delta)}"
            + (f". {a.note}" if a.note else ""))
        row["recommended_action"] = ("replace with the dbSNP GRCh38 placement and re-verify "
                                     "the REF base against the assembly")
        return row

    row["classification"] = CONFLICTING
    row["evidence"] = (
        f"stored {a.chrom}:{a.pos}; dbSNP GRCh38 {d.chrom}:{d.pos}; "
        f"delta {delta:+d} bp. " if delta is not None else
        f"stored chrom {a.chrom} != dbSNP chrom {d.chrom}. ")
    row["evidence"] += (
        f"Other-build hypothesis UNTESTABLE at this locus: the cached ClinVar tables "
        f"yield no dominant local offset (best mode had {n} pairs), so a GRCh37 "
        f"placement cannot be computed offline and the stored value is neither confirmed "
        f"as another build nor explained"
        f"{_offbyone_note(asm, a, d, delta)}" + (f". {a.note}" if a.note else ""))
    row["recommended_action"] = ("replace with the dbSNP GRCh38 placement; the other-build "
                                 "hypothesis could not be excluded offline, so record that "
                                 "limitation rather than asserting a cause")
    return row


def _allele_diagnosis(ref: str, alts: tuple[str, ...], asm_here: str, d: DbSnp) -> str:
    """Name the axis on which a stored allele letter is wrong."""
    if not asm_here:
        return "assembly base unavailable, so the axis of the disagreement is undetermined"
    if asm_here in alts:
        return (f"the assembly base equals the stored ALT/derived allele {asm_here}, so "
                f"ancestral and derived are INVERTED (recorded on the right strand, "
                f"wrong way round)")
    if _COMPLEMENT.get(ref) == asm_here:
        return (f"complement({ref}) == {asm_here}, so the allele pair is recorded on the "
                f"MINUS strand")
    if any(_COMPLEMENT.get(x) == asm_here for x in alts):
        return (f"complement of the stored ALT == {asm_here}, so the pair is recorded on "
                f"the MINUS strand AND inverted")
    return (f"the stored REF matches neither the assembly base nor its complement nor the "
            f"stored ALT; dbSNP ALTs here are {alt_str(d)}")


def _offbyone_note(asm: Assembly, a: Assertion, d: DbSnp, delta: int | None) -> str:
    """Detect the 0-based/1-based slip that masquerades as a small build shift."""
    if delta is None or not (0 < abs(delta) <= 2) or not d.pos:
        return ""
    here = asm.base(a.chrom, a.pos)
    there = asm.base(a.chrom, a.pos + delta)
    if there == d.ref and here != d.ref:
        return (f". The assembly base at stored_pos is {here} but at stored_pos{delta:+d} it "
                f"is {there}, which is the dbSNP REF -- the signature of a "
                f"{'0-based offset stored in a 1-based field' if delta > 0 else 'one-base overshoot'}, "
                f"an indexing error rather than a build difference")
    if here == d.ref == there:
        return (f". The assembly base is {here} at both stored_pos and stored_pos{delta:+d}, "
                f"so the base cannot discriminate: the position sits inside a homopolymer "
                f"and the error is invisible to a REF check")
    return (f". The assembly base at stored_pos is {here}, at stored_pos{delta:+d} it is "
            f"{there}; neither an indexing slip nor a build shift explains it cleanly")


# ── the sources ──────────────────────────────────────────────────────────────

def _tsv(path: Path, has_header: bool = True) -> Iterator[list[str]]:
    with path.open() as fh:
        rows = [ln.rstrip("\n").split("\t") for ln in fh
                if ln.strip() and not ln.startswith("#")]
    if has_header:
        rows = rows[1:]
    yield from rows


def src_snp_registry() -> Iterator[Assertion]:
    from core.snp_registry import SNPS
    for rec in SNPS.values():
        note = ""
        if rec.pos_grch37 is not None and rec.pos_grch38 is not None \
                and rec.pos_grch37 == rec.pos_grch38:
            note = "record's pos_grch37 and pos_grch38 fields are identical"
        yield Assertion("core/snp_registry.py:SNPS", rec.rsid, str(rec.chrom),
                        rec.pos_grch38, rec.ancestral, rec.derived, note)


def src_carrier_coordinates() -> Iterator[Assertion]:
    for r in _tsv(ROOT / "data" / "carrier_coordinates.tsv"):
        if len(r) < 5 or not r[0].startswith("rs"):
            continue
        yield Assertion("data/carrier_coordinates.tsv", r[0], r[1],
                        int(r[2]) if r[2].strip() else None, r[3], r[4])


def src_key_variant_positions() -> Iterator[Assertion]:
    for r in _tsv(ROOT / "data" / "key_variant_positions.tsv", has_header=False):
        if len(r) < 3 or not r[0].startswith("rs"):
            continue
        yield Assertion("data/key_variant_positions.tsv", r[0], r[1],
                        int(r[2]) if r[2].strip() else None, None, None,
                        f"provenance label in file: {r[3]}" if len(r) > 3 else "")


def src_clinvar_named_variants() -> Iterator[Assertion]:
    """One assertion per SITE. A multiallelic site occupies one row per ALT in this
    file, but all those rows assert the same coordinate -- counting them separately
    would inflate the verified total without verifying anything extra."""
    path = ROOT / "data" / "clinvar_named_variants.tsv"
    sites: dict[tuple[str, str, str, str], list[str]] = {}
    with path.open() as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if not (r.get("rsid") or "").startswith("rs"):
                continue
            key = (r["rsid"], (r.get("chrom") or "").strip(),
                   (r.get("pos_grch38_1based") or "").strip(), (r.get("ref") or "").strip())
            sites.setdefault(key, []).append((r.get("alt") or "").strip())
    for (rsid, chrom, raw, ref), alts in sites.items():
        note = (f"file records {len(alts)} ALT rows for this site; the coordinate "
                f"assertion is shared") if len(alts) > 1 else ""
        yield Assertion("data/clinvar_named_variants.tsv", rsid, chrom or None,
                        int(raw) if raw else None, ref or None,
                        ",".join(a for a in alts if a), note)


def src_plus_strand_ref(fname: str) -> Iterator[Assertion]:
    for r in _tsv(ROOT / "data" / fname):
        if len(r) < 2 or not r[0].startswith("rs"):
            continue
        yield Assertion(f"data/{fname}", r[0], None, None, r[1], None,
                        f"file carries a plus_strand_ref base ({r[1]}) and no coordinate "
                        f"column at all")


def src_snp_database() -> Iterator[Assertion]:
    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    for rsid, e in db.items():
        if not rsid.startswith("rs"):
            continue
        yield Assertion("data/snp_database.json", rsid, None, None,
                        e.get("normal_allele"), e.get("risk_allele"),
                        "schema has no chrom/pos key for any entry")


def src_carrier_py() -> Iterator[Assertion]:
    from risk.carrier import CARRIER_VARIANTS
    for e in CARRIER_VARIANTS:
        rsid = e.get("rsid")
        if not (rsid or "").startswith("rs"):
            continue
        yield Assertion("risk/carrier.py:CARRIER_VARIANTS", rsid, None, None,
                        None, e.get("pathogenic_allele"),
                        "asserts pathogenic_allele; coordinates live in "
                        "data/carrier_coordinates.tsv, keyed by rsID")


def src_pgx_core() -> Iterator[Assertion]:
    import pgx.core as pc
    seen: set[str] = set()
    for gene, spec in (getattr(pc, "GENES", {}) or {}).items():
        for v in spec.get("variants") or []:
            rsid = v.get("rsid")
            if not (rsid or "").startswith("rs") or rsid in seen:
                continue
            seen.add(rsid)
            yield Assertion("pgx/core.py:GENES", rsid, None, None, None,
                            v.get("effect_allele"),
                            f"asserts effect_allele for {gene} star-allele calling; "
                            f"no coordinate in the spec")


_Y_MARKER = re.compile(
    r'\("([A-Za-z0-9_.*-]+)",\s*"(rs[0-9]+)?",\s*([0-9]+),\s*"([ACGT])",\s*"([ACGT])"\)')


def src_y_haplogroup() -> Iterator[Assertion]:
    src = (ROOT / "ancestry" / "y_haplogroup.py").read_text()
    for name, rsid, pos, anc, der in _Y_MARKER.findall(src):
        if not rsid:
            continue        # ISOGG-only markers have no rsID to check against
        yield Assertion("ancestry/y_haplogroup.py:_TREE", rsid, "Y", int(pos), anc, der,
                        f"ISOGG marker {name}; the module header declares these positions "
                        f"GRCh37, so a GRCh38 comparison is expected to disagree")


def src_mt_haplogroup() -> Iterator[Assertion]:
    import ancestry.mt_haplogroup as mt
    for m in mt.MTDNA_MARKERS:
        for rsid in (m.get("rsids") or []):
            yield Assertion("ancestry/mt_haplogroup.py:MTDNA_MARKERS", rsid, "M",
                            int(m["pos"]), m.get("ancestral"), m.get("derived"),
                            f"marker {m['name']}; rCRS coordinates, which are GRCh38 chrM. "
                            f"The module documents a deliberate polarity convention in "
                            f"which the rCRS base is the DERIVED allele for some clades, so "
                            f"an ancestral-vs-assembly mismatch here is not by itself a bug")


SOURCES = [
    src_snp_registry,
    src_carrier_coordinates,
    src_key_variant_positions,
    src_clinvar_named_variants,
    src_y_haplogroup,
    src_mt_haplogroup,
    lambda: src_plus_strand_ref("pgx_plus_strand_ref.tsv"),
    lambda: src_plus_strand_ref("hla_tag_plus_strand_ref.tsv"),
    src_snp_database,
    src_carrier_py,
    src_pgx_core,
]


def build_rows() -> list[dict[str, str]]:
    dbsnp = load_dbsnp()
    asm = Assembly()
    probe = LiftoverProbe()
    rows: list[dict[str, str]] = []
    for fn in SOURCES:
        for a in fn():
            rows.append(classify(a, dbsnp, asm, probe))
    # Deterministic order: source in declaration order, then rsID, then position.
    src_rank: dict[str, int] = {}
    for r in rows:
        src_rank.setdefault(r["source"], len(src_rank))
    rows.sort(key=lambda r: (src_rank[r["source"]], r["rsid"], r["stored_pos"]))
    return rows


def render(rows: Iterable[dict[str, str]]) -> str:
    out = ["\t".join(COLUMNS)]
    for r in rows:
        out.append("\t".join((r.get(c) or "").replace("\t", " ").replace("\n", " ")
                             for c in COLUMNS))
    return "\n".join(out) + "\n"


def summarize(rows: list[dict[str, str]]) -> str:
    per: dict[str, collections.Counter[str]] = collections.defaultdict(collections.Counter)
    tot: collections.Counter[str] = collections.Counter()
    for r in rows:
        per[r["source"]][r["classification"]] += 1
        tot[r["classification"]] += 1
    order = [VERIFIED_GRCH38, VERIFIED_OTHER_BUILD, CONFLICTING, UNRESOLVED, MISSING]
    w = max(len(s) for s in per) + 2
    lines = ["", f"{'source'.ljust(w)}" + "".join(k[:9].rjust(11) for k in order) + "     total"]
    lines.append("-" * (w + 11 * len(order) + 10))
    for s in per:
        lines.append(s.ljust(w) + "".join(str(per[s][k]).rjust(11) for k in order)
                     + str(sum(per[s].values())).rjust(10))
    lines.append("-" * (w + 11 * len(order) + 10))
    lines.append("TOTAL".ljust(w) + "".join(str(tot[k]).rjust(11) for k in order)
                 + str(sum(tot.values())).rjust(10))
    return "\n".join(lines)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true",
                    help="exit 1 if the checked-in TSV differs from a fresh derivation")
    ap.add_argument("--summary", action="store_true", help="print counts per source")
    args = ap.parse_args()

    rows = build_rows()
    text = render(rows)

    if args.check:
        old = OUT_TSV.read_text() if OUT_TSV.exists() else ""
        if old != text:
            print(f"{OUT_TSV.relative_to(ROOT)} is stale; re-run without --check",
                  file=sys.stderr)
            return 1
        print(f"{OUT_TSV.relative_to(ROOT)} is current ({len(rows)} assertions)")
        return 0

    OUT_TSV.write_text(text)
    print(f"wrote {OUT_TSV.relative_to(ROOT)} ({len(rows)} assertions)")
    if args.summary:
        print(summarize(rows))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
