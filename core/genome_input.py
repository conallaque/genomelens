# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""
Genome input layer — accept EITHER a consumer chip file OR a whole-genome VCF
=============================================================================

The pipeline was built chip-first: every module looks a variant up by rsID on a
DataFrame produced by the ``snps`` library. That library *can* read a VCF, but
with two consequences that matter for whole-genome sequencing (WGS):

  1. It **skips every variant that has no rsID** (the ID column is ``.``) — which
     is the entire rare/novel WGS payoff, and also any *curated* registry
     variant that happens to be position-only in the file.
  2. It skips indels and loads everything into memory.

This module adds a thin, dependency-free layer so the program cleanly runs on
either input:

  * ``looks_like_vcf(path)`` — detect input type.
  * ``vcf_gt_to_genotype(gt, ref, alt)`` — convert a VCF ``GT`` + ``REF``/``ALT``
    into the two-character, strand-as-reported, sorted genotype string the
    module layer expects. Conversion rules (tested one case each):

        VCF                              → emitted        reason
        ------------------------------------------------------------------
        0/1  REF=A ALT=G                 → "AG"           het SNV (sorted)
        1|1  REF=A ALT=G   (phased)      → "GG"           hom ALT
        0/0  REF=A ALT=G                 → "AA"           hom REF
        1    REF=A ALT=G   (haploid X/Y) → "GG"           haploid → homozygous
        1/2  REF=A ALT=G,T (multiallelic)→ "GT"           both ALTs (sorted)
        ./.  or partial "."              → None           no-call → skip
        REF=AT ALT=A       (indel)       → None           not a 2-char SNV → skip
        ALT=<DEL> / symbolic             → None           structural → skip
        allele index out of range        → None           malformed → skip

  * ``enrich_and_profile_vcf(...)`` — a SINGLE streaming pass (stdlib ``gzip``,
    memory-safe on a 100 GB file) that (a) **back-fills** curated registry
    positions the rsID reader dropped, gated on the *detected build* — and
    (b) profiles what the VCF contains that the pipeline can't yet interpret
    (total variants, how many lack rsIDs, how many fall in ACMG actionable
    genes), quantifying the value of the not-yet-built Phase-2 rare-variant
    engine instead of asserting it.

**Build safety:** back-fill selects ``pos_grch37`` vs ``pos_grch38`` from the
detected build and *refuses* (logs + skips) when the build is ``mixed`` or
``unknown`` — a silently wrong genotype at a curated clinical variant is worse
than an absent one.

**Strand:** VCF REF/ALT are plus-strand relative to the reference build; the
registry's ancestral/derived are documented plus-strand. We emit the observed
genotype verbatim (no flip); downstream compares it to plus-strand registry
alleles, so alignment holds.
"""

from __future__ import annotations

import csv
import gzip
import re
import zlib

import pandas as pd

from core.variant_norm import bare_chrom
from core.vcf_callable import _count_block, _count_record, _grch37_ref_agrees  # RC7 G2 helpers

from . import grch37_curated_indels as _ci
from . import snp_registry as _reg

# ── Input-type detection ──────────────────────────────────────────────────────

def looks_like_vcf(path: str) -> bool:
    """True if the file is a VCF (by extension, else by sniffing a ``##fileformat=VCF``
    header in the first lines — handles gzip)."""
    p = str(path).lower()
    if p.endswith((".vcf", ".vcf.gz", ".vcf.bgz")):
        return True
    try:
        opener = gzip.open if p.endswith((".gz", ".bgz")) else open
        with opener(path, "rt", errors="ignore") as f:
            for _ in range(5):
                line = f.readline()
                if not line:
                    break
                if line.startswith("##fileformat=VCF") or (
                        line.startswith("#CHROM") and "POS" in line):
                    return True
    # What opening and reading an arbitrary path can raise: a missing or unreadable file, a truncated or corrupt gzip,
    # a bad path string, a path that is not a string. Callers rely on this never raising.
    except (OSError, EOFError, zlib.error, ValueError, TypeError):
        pass
    return False


# ── Build detection from the VCF header (no rsIDs required) ────────────────────
# Distinctive per-contig lengths: (GRCh37, GRCh38). A handful of unambiguous
# chromosomes is enough to call the build straight from the header — essential for
# whole-genome callsets (e.g. GIAB benchmarks) whose variants have no rsIDs, so the
# probe-position detector in provenance.py returns "unknown".
_CONTIG_BUILD_LEN: dict[str, tuple[int, int]] = {
    "1": (249250621, 248956422),
    "2": (243199373, 242193529),
    "3": (198022430, 198295559),
    "7": (159138663, 159345973),
    "X": (155270560, 156040895),
}


#: Build names as they appear in ``##reference`` values, matched as WHOLE
#: tokens (the value split on non-alphanumerics). A substring test is not
#: safe: pipeline temp paths carry random hex, and ``.../stg-4b38.../hg19.fa``
#: contains "b38" -- a PGP genome's header read "38" out of such a path and
#: sent an hg19 callset to the GRCh38 ClinVar table (2026-09-26 prescreen).
_REF_TOKENS_38 = frozenset({"grch38", "hg38", "b38", "hs38", "hs38dh",
                            "hs38d1", "assembly38"})
_REF_TOKENS_37 = frozenset({"grch37", "hg19", "b37", "hs37", "hs37d5", "v37",
                            "assembly19"})


def reference_build_hint(value: str) -> str | None:
    """``grch37`` / ``grch38`` named by a ``##reference`` value, else None.
    Whole tokens only (a UUID segment is 4, 8 or 12 hex characters, so it
    can never equal one); a value naming both builds returns None."""
    v = str(value or "").strip().lower()
    if v.startswith("##reference="):
        v = v[len("##reference="):]
    toks = set(re.split(r"[^a-z0-9]+", v))
    b38, b37 = bool(toks & _REF_TOKENS_38), bool(toks & _REF_TOKENS_37)
    if b38 == b37:
        return None
    return "grch38" if b38 else "grch37"


def detect_build_from_vcf_header(path: str, max_header_lines: int = 5000) -> str:
    """Detect ``grch37`` vs ``grch38`` from a VCF's ``##contig`` lengths (falling
    back to a ``##reference`` hint). Returns ``"grch37"``, ``"grch38"``, or
    ``"unknown"``. Does not read variant rows, so it is O(header)."""
    p = str(path)
    opener = gzip.open if p.lower().endswith((".gz", ".bgz")) else open
    votes = {"grch37": 0, "grch38": 0}
    ref_hint: str | None = None
    try:
        with opener(p, "rt", errors="ignore") as f:
            for i, line in enumerate(f):
                if not line.startswith("#"):
                    break                      # past the header
                if i > max_header_lines:
                    break
                low = line.lower()
                if low.startswith("##reference"):
                    ref_hint = reference_build_hint(low.strip()) or ref_hint
                elif line.startswith("##contig"):
                    m_id = re.search(r"ID=([^,>]+)", line)
                    m_len = re.search(r"length=(\d+)", line)
                    if m_id and m_len:
                        pair = _CONTIG_BUILD_LEN.get(_norm_chrom(m_id.group(1)))
                        if pair:
                            length = int(m_len.group(1))
                            if length == pair[0]:
                                votes["grch37"] += 1
                            elif length == pair[1]:
                                votes["grch38"] += 1
    except (OSError, EOFError, zlib.error, ValueError):     # unreadable file, bad gzip, or a bad path string
        return "unknown"
    if votes["grch37"] or votes["grch38"]:
        return "grch37" if votes["grch37"] >= votes["grch38"] else "grch38"
    return ref_hint or "unknown"


def declared_build_from_vcf_header(path: str,
                                   max_header_lines: int = 5000) -> str:
    """The build a VCF *claims* in its ``##reference`` line, or ``"unknown"``.

    Deliberately separate from :func:`detect_build_from_vcf_header`, which
    answers "what build is this file actually on" by voting on ``##contig``
    lengths and only falls back to the ``##reference`` hint. That fallback
    ordering is right for detection and wrong for verification: when the contig
    votes resolve, the declared build is never read, so a file whose header
    claims one build while its coordinates are on another passes without
    comment.

    That is not hypothetical. ``scripts/make_econ_sample.py`` wrote
    ``##reference=GRCh38`` onto a VCF built from a GRCh37 chip export, probe
    detection correctly returned grch37, the declared build was never consulted,
    and the injected variants silently matched nothing in the GRCh37 ClinVar
    table for as long as the script existed.
    """
    p = str(path)
    opener = gzip.open if p.lower().endswith((".gz", ".bgz")) else open
    try:
        with opener(p, "rt", errors="ignore") as f:
            for i, line in enumerate(f):
                if not line.startswith("#"):
                    break
                if i > max_header_lines:
                    break
                low = line.lower()
                if low.startswith("##reference"):
                    return reference_build_hint(low.strip()) or "unknown"
    except (OSError, EOFError, zlib.error, ValueError):     # unreadable file, bad gzip, or a bad path string
        return "unknown"
    return "unknown"


# ── Genotype conversion ───────────────────────────────────────────────────────

_ACGT = set("ACGT")


def vcf_gt_to_genotype(gt: str, ref: str, alt: str,
                       chrom: str | None = None,
                       pos: int | None = None) -> str | None:
    """Convert a VCF sample ``GT`` (+ REF/ALT) to a sorted 2-char SNV genotype,
    or None to skip (no-call, indel, symbolic, malformed). See module docstring
    for the full rules table.

    `chrom` is optional. On X, Y and the mitochondrion a half-missing diploid
    call (`.|1`, `1|.`) is how several phased callers write the single copy a
    male carries, so it is read as haploid -- the same way a bare `1` is.
    On an autosome the same string stays a partial no-call. Omitting `chrom`
    leaves behavior unchanged."""
    if not gt:
        return None
    field = gt.split(":")[0].replace("|", "/")   # GT is the first FORMAT sub-field
    if field in (".", "./.", "./", "/."):
        return None
    parts = [a for a in field.split("/") if a != ""]
    if not parts:
        return None
    if chrom is not None and len(parts) == 2 and parts.count(".") == 1:
        from core.locus_resolution import half_call_is_haploid
        if half_call_is_haploid(chrom, pos):
            parts = [a for a in parts if a != "."]
    idxs: list[int] = []
    for a in parts:
        if a == ".":
            return None                    # partial no-call → skip
        try:
            idxs.append(int(a))
        except ValueError:
            return None
    if len(idxs) == 1:                     # haploid (e.g. male X/Y) → homozygous
        idxs = [idxs[0], idxs[0]]
    alts = alt.split(",") if alt not in (".", "") else []
    alleles: list[str] = []
    for i in idxs[:2]:
        if i == 0:
            seq = ref
        elif 1 <= i <= len(alts):
            seq = alts[i - 1]
        else:
            return None                    # index out of range → malformed
        seq = seq.upper()
        if len(seq) != 1 or seq not in _ACGT:
            return None                    # indel / MNV / symbolic → skip
        alleles.append(seq)
    return "".join(sorted(alleles))


# ── ACMG actionable-gene windows (telemetry only; approximate, curated subset) ──
# A representative subset of ACMG SF v3 secondary-findings genes with published
# gene coordinates. Used ONLY to COUNT how many VCF variants fall in actionable
# genes (a value-quantifier for the not-yet-built Phase-2 screen) — never for a
# clinical call. Coordinates are gene-body windows, deliberately approximate.
_ACMG_GENES: list[tuple[str, str, int, int, int, int]] = [
    # gene, chrom, g37_start, g37_end, g38_start, g38_end
    ("BRCA1",  "17", 41196312, 41277500, 43044295, 43125483),
    ("BRCA2",  "13", 32889611, 32973805, 32315474, 32400266),
    ("MLH1",   "3",  37034841, 37092337, 36993350, 37050846),
    ("MSH2",   "2",  47630206, 47710367, 47403067, 47483228),
    ("APC",    "5",  112043195, 112181936, 112707498, 112846239),
    ("MUTYH",  "1",  45794835, 45806142, 45329170, 45340477),
    ("TP53",   "17", 7565097, 7590856, 7661779, 7687538),
    ("PTEN",   "10", 89622870, 89731687, 87863113, 87971930),
    ("LDLR",   "19", 11200038, 11244506, 11089362, 11133830),
    ("MYH7",   "14", 23881948, 23904870, 23412739, 23435661),
    ("MYBPC3", "11", 47352957, 47374253, 47331406, 47352702),
    ("KCNQ1",  "11", 2466221, 2870339, 2444986, 2849110),
    ("SCN5A",  "3",  38589553, 38691164, 38548062, 38649687),
    ("RYR2",   "1",  237205701, 238004523, 237041851, 237833988),
    ("PCSK9",  "1",  55505221, 55530525, 55039548, 55064852),
]


def _build_acmg_index(build: str):
    """chrom → list of (start, end, gene) for the detected build."""
    si, ei = (2, 3) if build == "grch37" else (4, 5)
    idx: dict[str, list[tuple[int, int, str]]] = {}
    for row in _ACMG_GENES:
        gene, chrom = row[0], row[1]
        idx.setdefault(chrom, []).append((row[si], row[ei], gene))
    return idx


# ── Registry position map (for build-gated back-fill) ─────────────────────────

class _CoordOnly:
    """A position with an rsID and nothing else.

    The back-fill needs only `.rsid`, so carrier-panel coordinates do not have
    to satisfy `SNPRecord`'s allele validation -- which they could not, because
    several of them are indels and that validator requires two different single
    bases.
    """

    __slots__ = ("rsid", "gene", "ref", "alt", "vclass")

    def __init__(self, rsid: str, gene: str, ref: str, alt: str, vclass: str):
        self.rsid, self.gene = rsid, gene
        self.ref, self.alt, self.vclass = ref, alt, vclass


def _carrier_position_map() -> dict[tuple[str, int], object]:
    """GRCh38 coordinates for carrier-panel variants the registry cannot hold.

    The panel looks variants up by rsID, and a whole-genome callset frequently
    carries none -- so a variant present in the file was reported "untested"
    for want of a coordinate. Measured on a 30x genome: 30 of 47 panel
    entries had no coordinate, including every priced gene in the reproductive
    arm. See the header of the data file for the full accounting.
    """
    import csv
    import os
    path = os.path.join(os.path.dirname(os.path.dirname(__file__)),
                        "data", "carrier_coordinates.tsv")
    out: dict[tuple[str, int], object] = {}
    try:
        with open(path, newline="", encoding="utf-8") as fh:
            rows = [ln for ln in fh if not ln.startswith("#")]
        for row in csv.DictReader(rows, delimiter="\t"):
            try:
                pos = int(row["pos_grch38"])
            except (KeyError, TypeError, ValueError):
                continue
            out[(str(row["chrom"]), pos)] = _CoordOnly(
                row["rsid"], row.get("panel_gene", ""), row.get("ref", ""),
                row.get("alt", ""), row.get("class", ""))
    except OSError:
        return {}
    return out


def _carrier_panel_position_map() -> dict[tuple[str, int], object]:
    """Every screened carrier-panel entry that has a GRCh38 coordinate, for scans that must visit the WHOLE panel.

    `_carrier_position_map()` holds only the entries the rsID registry could not place (indels and unregistered
    SNVs), which is what the BACK-FILL needs and nothing more. A scan that walks it alone visits 31 of the 49 panel
    entries and never sees the registry-placed SNVs -- HFE C282Y, factor V Leiden, HbS, the SERPINA1 Z allele, PAH R408W
    among them -- so a read-level callability check described as "every carrier-panel position" skipped the commonest
    reproductive-screen alleles. This adds the registry-placed entries.

    The alternate allele to look for is NEVER guessed. It is the registry ALT that equals the panel's pathogenic allele
    (or its complement, for an entry stored on the other strand); an entry whose pathogenic allele is the GRCh38 reference
    base, or that matches no registry ALT, gets an empty alternate, which the read layer reports as `not_assessable`.
    The same rule applies to the entries that come from the back-fill table, and an entry the panel does not screen
    (`retired_identity`, `redundant_representation`) is not in this map at all.
    """
    from core.carrier_variants import _NOT_SCREENED_STATUSES, CARRIER_VARIANTS
    from core.rsid_coordinates import lookup

    comp = {"A": "T", "T": "A", "C": "G", "G": "C"}
    by_rsid = {e["rsid"]: e for e in CARRIER_VARIANTS}
    # THE BACK-FILL TABLE IS NOT THE SCREEN (lane B, 2026-11-25; found by scoring the read states against real 1000 Genomes reads). `_carrier_position_map()` tells a callset where a variant sits and which
    # non-reference allele the file carries, for the back-fill. It lists three entries the panel does not screen (rs763035 and rs63750449, retired identities; rs121909001, a redundant representation), so
    # they got read states ("screened negative" for an entry nobody screens). And its alternate is the dbSNP alternate, not the panel's pathogenic allele: at IRF6 rs642961 the risk allele (A) IS the
    # reference base and the table's alternate is G, so the scan looked for the non-risk allele and read a homozygous-risk person as a negative and nearly everyone else as a variant. The scan keeps only
    # the entries the panel screens, and for a single-base entry it looks for the panel's pathogenic allele (or its complement) or, when that is not among the file's alternates, for nothing.
    out: dict[tuple[str, int], object] = {}
    for key, rec in _carrier_position_map().items():
        entry = by_rsid.get(getattr(rec, "rsid", None))
        if entry is None or entry.get("panel_status") in _NOT_SCREENED_STATUSES:
            continue
        if getattr(rec, "vclass", "") == "snv":
            want = str(entry.get("pathogenic_allele") or "").upper()
            alt = str(getattr(rec, "alt", "") or "").upper()
            if alt and alt not in (want, comp.get(want, "")):
                rec = _CoordOnly(rec.rsid, rec.gene, rec.ref, "", rec.vclass)
        out[key] = rec
    have = {getattr(r, "rsid", None) for r in out.values()}
    for e in CARRIER_VARIANTS:
        rsid = e["rsid"]
        if rsid in have or e.get("panel_status") in _NOT_SCREENED_STATUSES:
            continue
        c = lookup(rsid)
        if c is None or not c.chrom or not c.pos:
            continue
        ref = (c.ref or "").upper()
        alts = [a.strip().upper() for a in (c.alt or "").split(",") if a.strip()]
        want = str(e.get("pathogenic_allele") or "").upper()
        alt = ""
        if len(ref) == 1 and want != ref:
            for cand in (want, comp.get(want, "")):
                if cand in alts and cand != ref:
                    alt = cand
                    break
        vclass = "snv" if len(ref) == 1 and all(len(a) == 1 for a in alts) else "complex"
        out[(str(c.chrom), int(c.pos))] = _CoordOnly(rsid, e.get("gene", ""), ref, alt, vclass)
    return out


def _carrier_canonical_targets(ref_obj):
    """Canonical (chrom,pos,ref,alt) for every carrier-panel indel.

    Replaces an earlier event-signature matcher that compared length change
    plus a sorted multiset of changed bases inside a small window. That was
    wrong, and its own regression test proved it: 7:117559592 CTTT>C was
    matched to a DIFFERENT registered CFTR variant, because within a repeat two
    distinct variants can look equivalent. The hazard is not cross-gene
    collision -- it is haplotype and reference-context ambiguity, and only
    left-alignment against the assembly resolves it.
    """
    from core.variant_norm import NormalizationError, normalize
    out = {}
    for (chrom, pos), rec in _carrier_position_map().items():
        r = (getattr(rec, "ref", "") or "").upper()
        a = (getattr(rec, "alt", "") or "").upper()
        if r == "-" or a == "-" or not r or not a:
            continue                       # not a sequence-allele pair
        if len(r) == len(a):
            continue                       # substitution: matched by position
        try:
            can = normalize(ref_obj, chrom, int(pos), r, a)
        except NormalizationError:
            continue
        out[can.key] = (can, rec)
    return out


def _sorted_positions_by_chrom(reg_pos):
    """{chrom: [(pos, record), ...]} sorted, for reference-block coverage.

    A gVCF reference block is one record at the block's START asserting that
    everything to `END` is reference. A registry position inside such a block
    is therefore COVERED, but an exact-position lookup never finds it -- there
    is no record at the position itself. Measured on a 30x genome: 23 of
    27 carrier positions sat inside reference blocks at MinDP 10-23 and were
    every one of them reported "untested".
    """
    import bisect
    out = {}
    for (chrom, pos), rec in reg_pos.items():
        if getattr(rec, "refblock_eligible", True) is False:
            continue                  # GRCh37 coordinate-registry rows: match only
        out.setdefault(str(chrom), []).append((int(pos), rec))
    for chrom in out:
        out[chrom].sort(key=lambda t: t[0])
    return {chrom: _SortedPositions(pairs) for chrom, pairs in out.items()}


class _SortedPositions(list):
    """A chromosome's sorted (position, record) pairs with the positions kept beside them. A block search needs the positions on every reference block of the file, and
    rebuilding that list each time is free for a few hundred curated positions and quadratic for the 72,000 of the Y tree (D8c: 72 seconds for a 13 MB chrY gVCF region)."""

    def __init__(self, pairs):
        super().__init__(pairs)
        self.positions = [t[0] for t in pairs]


def _positions_in_block(sorted_by_chrom, chrom: str, start: int, end: int):
    """Registry positions covered by a reference block, via binary search."""
    import bisect
    arr = sorted_by_chrom.get(str(chrom))
    if not arr:
        return ()
    keys = arr.positions if isinstance(arr, _SortedPositions) else [t[0] for t in arr]
    lo = bisect.bisect_left(keys, start)
    hi = bisect.bisect_right(keys, end)
    return arr[lo:hi]


def _carrier_position_index(targets):
    """{(chrom, pos): [target]} for cheap proximity screening.

    Normalizing every indel in a 19-million-record VCF against the reference
    would be gratuitous. Only rows near a panel target are normalized at all.
    """
    from core.variant_norm import AMBIGUITY_WINDOW_BP
    idx = {}
    for can, rec in targets.values():
        for d in range(-AMBIGUITY_WINDOW_BP, AMBIGUITY_WINDOW_BP + 1):
            idx.setdefault((can.chrom, can.pos + d), []).append((can, rec))
    return idx



def _indel_index_entries(build: str):
    """(record, chrom, position, REF, [ALT]) of every curated indel the registry indel index is built over.

    GRCh38: the coordinate registry's own rows. GRCh37 (E-947): the curated tier-1 indels lifted to the VCF's own spelling (`core.grch37_positions.curated_indels`, each with its hs37d5 reference bases checked), so the normalization
    runs against the hs37d5 sequence at the GRCh37 position; the registry's GRCh38 spelling is never applied to GRCh37 coordinates."""
    if build == "grch37":
        yield from _ci.index_entries_grch37()
        return
    for rec in _coord_records():
        try:
            pos = int(getattr(rec, "pos", None) or 0)
        except (TypeError, ValueError):
            pos = 0
        if not pos:
            continue
        ref = (getattr(rec, "ref", "") or "").strip().upper()
        alts = [a for a in (getattr(rec, "alt", "") or "").strip().upper().split(",") if a]
        if ref and alts and all(len(a) == len(ref) for a in alts):
            continue                                   # substitution only
        chrom = _norm_chrom(getattr(rec, "chrom", ""))
        if chrom:
            yield rec, chrom, pos, ref, alts


def _registry_indel_index(build: str, ref_obj):
    """Canonical proximity index over the curated registry's INDEL entries.

    WHY THIS EXISTS SEPARATELY FROM THE POSITION MAP. Registry back-fill keys
    on an exact `(chrom, pos)` match. That is correct for a substitution, whose
    position is unambiguous, and wrong for an indel, whose position is a
    property of the SPELLING rather than of the event: the same deletion can be
    written at several positions in a repeat and every one of them is valid.

    An exact-position miss used to mean the locus simply looked absent -- and
    with an external callable-region mask installed, absence is read as
    confident homozygous reference. So a spelling difference at CFTR F508del or
    CCR5-delta32 could have produced a confident "not a carrier". Matching on
    the normalized allele key closes that, and the proximity window is what
    makes it cheap: only records near a curated indel are normalized at all.

    Entries whose own REF/ALT cannot be normalized (a registry row written
    without an anchor base) are indexed with a null canonical form. They can
    never MATCH, but their presence in the window still blocks the absence
    inference, which is the safe direction.
    """
    from core.variant_norm import (AMBIGUITY_WINDOW_BP, NormalizationError,
                                   normalize)
    idx: dict[tuple[str, int], list] = {}
    for rec, chrom, pos, ref, alts in _indel_index_entries(build):
        canon = None
        if ref and alts:
            try:
                canon = [normalize(ref_obj, chrom, int(pos), ref, a) for a in alts]
            except (NormalizationError, ValueError, KeyError, OSError):     # refused by design, or a FASTA read error
                canon = None
        elif alts and not ref:
            # SPDI-FORM INSERTION, ANCHORED HERE SO IT CAN MATCH.
            #
            # The registry records dbSNP's SPDI spelling, where an insertion
            # has an EMPTY reference -- rs8176719, the ABO O-allele
            # determinant, is stored `ref='' alt='C'` at 9:133257521 with the
            # note "reference carries no base at this point, so there is no
            # substitutable REF to validate". That is a correct transcription
            # of dbSNP and it is unusable as a VCF key, because VCF requires
            # a non-empty REF.
            #
            # So `normalize` was never called, `canon` stayed None, and the
            # matcher -- which begins `if _cans:` -- skipped the comparison
            # entirely. Every explicit ABO insertion landed as
            # `wgs_unreconciled` with `indel_canonical_matches: 0`, and ABO
            # could not resolve past "A or O" on a 30x run even though the
            # module's dosage path was correct all along.
            #
            # Anchoring is mechanical, not a guess: VCF spells
            # g.P_P+1insB as POS=P, REF=base(P), ALT=base(P)+B. The anchor
            # base comes from the reference FASTA, so nothing is invented.
            # `fetch` is 0-based half-open, so the 1-based base at P is
            # fetch(chrom, P-1, P).
            try:
                anchor = (ref_obj.fetch(chrom, int(pos) - 1, int(pos))
                          or "").strip().upper()
                if len(anchor) == 1:
                    canon = [normalize(ref_obj, chrom, int(pos),
                                       anchor, anchor + a) for a in alts]
            except (NormalizationError, ValueError, KeyError, OSError):     # refused by design, or a FASTA read error
                canon = None
        elif ref and not alts:
            # The deletion mirror: SPDI deletes REF at P with an empty ALT,
            # and VCF anchors on the PRECEDING base -- POS=P-1,
            # REF=base(P-1)+deleted, ALT=base(P-1).
            try:
                anchor = (ref_obj.fetch(chrom, int(pos) - 2, int(pos) - 1)
                          or "").strip().upper()
                if len(anchor) == 1:
                    canon = [normalize(ref_obj, chrom, int(pos) - 1,
                                       anchor + ref, anchor)]
            except (NormalizationError, ValueError, KeyError, OSError):     # refused by design, or a FASTA read error
                canon = None
        for d in range(-AMBIGUITY_WINDOW_BP, AMBIGUITY_WINDOW_BP + 1):
            idx.setdefault((chrom, pos + d), []).append((canon, rec))
    return idx


def _coord_records():
    """Validated coordinate-registry rows, as objects with chrom/pos/ref/alt."""
    from core.rsid_coordinates import lookup, coverage
    import csv
    from core.rsid_coordinates import REGISTRY_PATH
    out = []
    with open(REGISTRY_PATH, encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if (row.get("validation_status") or "") != "validated":
                continue
            c = lookup(row["rsid"])
            if c is not None:
                out.append(c)
    return out


class _MTCoord:
    """Minimal coordinate for an rCRS mitochondrial position.

    The mtDNA panel is positional, not rsID-keyed: 15 of its 20 markers carry
    no rsID at all, so nothing put them in the position map and no reference
    block could ever resolve one. That is the same starvation the comment
    below describes for the Y-DNA backbone, and it had the same effect -- a
    30x genome reported mitochondrial markers as untested, while a chip, which
    states a genotype at every assayed position, called them correctly.
    """

    __slots__ = ("chrom", "pos", "ref", "alt")

    def __init__(self, pos: int, ref: str):
        self.chrom, self.pos, self.ref, self.alt = "MT", int(pos), ref, ""


def _mt_position_map() -> dict[tuple[str, int], object]:
    """{("MT", pos): record} for every validated rCRS position.

    Build-independent on purpose. `core/mt_reference.py` is sourced to
    NC_012920.1, and GRCh37 and GRCh38 both carry the rCRS as their
    mitochondrial sequence, so a position means the same thing on either.
    """
    out: dict[tuple[str, int], object] = {}
    try:
        from core import mt_reference as _mtref
        for pos, rec in _mtref._load().items():
            if not getattr(rec, "is_validated", False):
                continue
            ref = _mtref.reference_base(pos)
            if ref:
                out[("MT", int(pos))] = _CoordRecord(f"mt_{int(pos)}",
                                                     _MTCoord(pos, ref))
    except (ImportError, OSError, ValueError, csv.Error):     # the registry file unreadable or malformed
        pass
    return out


def _registry_position_map(build: str) -> dict[tuple[str, int], object]:
    """{(chrom, pos): record} for the detected build's coordinates."""
    # CASE-NORMALIZED. This compared a caller's string against lowercase
    # literals, so `"GRCh38"` -- the spelling the build detector reports --
    # silently fell through to the GRCh37 branch and returned 108 positions
    # instead of 536, with no mitochondrial entries at all. A build label that
    # does not match must not degrade quietly into a different build's map.
    build = (build or "").strip().lower()
    out: dict[tuple[str, int], object] = {}
    for r in _reg._RECORDS:
        pos = r.pos_grch37 if build == "grch37" else r.pos_grch38
        if pos:
            out[(str(r.chrom), int(pos))] = r
    # Mitochondrial positions on BOTH builds -- see `_mt_position_map`.
    for k, v in _mt_position_map().items():
        out.setdefault(k, v)
    if build == "grch38":
        # GRCh38 only: the carrier table was resolved against GRCh38 and has no
        # GRCh37 column, so offering it on a 37 callset would look up the wrong
        # locus. The registry entries above keep working on either build.
        for k, v in _carrier_position_map().items():
            out.setdefault(k, v)

        # THE CANONICAL COORDINATE REGISTRY. This is the denominator fix.
        #
        # Reference-block back-fill only ever ran over the curated registry
        # plus the carrier table -- 138 positions -- while production modules
        # request 497 rsIDs. The other 359, every Y-DNA backbone marker among
        # them, had no position to look up, so a homozygous-reference call was
        # impossible for them however good the resolver was. Downstream that
        # read as "not typed", which is how a 30x genome reported "not tested
        # on this chip".
        #
        # `data/rsid_grch38_coordinates.tsv` carries validated dbSNP GRCh38
        # placements with provenance. Added with `setdefault` so a curated
        # record always outranks the generic one.
        #
        # A dbSNP MERGE ALIAS NEVER TAKES A POSITION FROM ITS CANONICAL rsID.
        # rs4714 is merged into rs699 (AGT M235T) and both have rows, at the
        # same position; in file order the alias came first, so an AG call at
        # AGT was named rs4714 and rs699 read as absent (GIAB HG002,
        # 2026-11-10). `canonical_first` orders current rsIDs before aliases.
        # The rs4714 row itself was retired on 2026-11-11 (project call); the
        # ordering stays, because any later alias row would collide the same way.
        try:
            from core.rsid_coordinates import canonical_first
            for rs, c in canonical_first():
                if c.chrom and c.pos:
                    out.setdefault((_norm_chrom(c.chrom), int(c.pos)),
                                   _CoordRecord(rs, c))
        except (ImportError, OSError, ValueError, csv.Error):     # the registry file unreadable or malformed
            pass
    if build == "grch37":
        # THE CANONICAL COORDINATE REGISTRY ON GRCh37 (2026-09-26). Every
        # validated row carries dbSNP's own GRCh37 placement (`original_pos`,
        # from the same esummary as the GRCh38 one -- nothing is lifted or
        # derived). Without it a GRCh37 callset back-filled only ~108 curated
        # positions and NO pharmacogenomic defining variant: 30 of 30 public
        # PGP genomes read "0 of N defining variants typed" while their files
        # held CYP2C19*2, SLCO1B1*5, TPMT*3 and NUDT15*3 calls.
        #
        # MATCHING ONLY. These rows carry the GRCh38 reference base, which
        # can differ on GRCh37, so they are never offered to reference-block
        # inference (`_sorted_positions_by_chrom` skips them): only a record
        # the file actually wrote, read with the file's own REF/ALT, can type
        # one of these positions.
        # THE CURATED TIER-1 INDELS, LIFTED (E-947). Each is keyed at its GRCh37 position in the VCF's own spelling, with that spelling's REF and ALT, so an explicit record is matched and a reference block over it types it
        # as on GRCh38. They go in first, so the placement below (dbSNP's own spelling, match-only) never shadows one at the same key.
        for k, v in _ci.lifted_indel_records().items():
            out.setdefault(k, v)
        try:
            from core.rsid_coordinates import canonical_first
            for rs, c in canonical_first():
                if rs in _ci.lifted_indel_rsids():
                    continue                       # a lifted curated indel is keyed above at its VCF-spelled position; dbSNP's own placement of it would be a second, match-only key for the same row
                if (c.original_build == "GRCh37" and c.original_chrom
                        and c.original_pos):
                    if not str(c.ref or "").strip() and str(c.alt or "").strip():
                        # AN SPDI-FORM INSERTION (empty REF), e.g. the ABO O-allele determinant rs8176719 (P1, 2026-12-01). Its GRCh37 `original_pos` is dbSNP esummary's,
                        # which counts the base AFTER the insertion point (dbSNP's own GRCh37 SPDI puts rs8176719's inserted C after 0-based 136,132,908, the esummary says
                        # 136,132,909). A VCF writes the insertion at its anchor, the base BEFORE the point, so the record is keyed there and read only when its alleles,
                        # trimmed, are exactly this insertion (`_spdi_insertion_dose`).
                        out.setdefault((_norm_chrom(c.original_chrom), int(c.original_pos) - 1), _CoordRecord37Insertion(rs, c))
                        continue
                    # RC7 P-06 (2026-12-02): where the GRCh37 base read from hg19 IS the registry's REF, a block can type the row
                    # (data/rsid_grch37_reference_bases.tsv); elsewhere it stays match-only.
                    _cls = _CoordRecord37Typed if (_grch37_ref_agrees().get(rs) or _grch37_base_is_an_allele(rs, c)) else _CoordRecord37
                    out.setdefault((_norm_chrom(c.original_chrom),
                                    int(c.original_pos)), _cls(rs, c))
        except (ImportError, OSError, ValueError, csv.Error):     # the registry file unreadable or malformed
            pass
    return out


def _grch37_base_is_an_allele(rsid: str, coord) -> bool:
    """A curated site whose hg19 base DIFFERS from the registry's REF, where that base is one of the registry's own alleles (CYP3A5 rs776746, rs1135840, rs505922: the GRCh37 assembly carries the other allele there).

    A GRCh37 homozygous-reference block over such a site is then a statement the program can type: the genome is homozygous for the hg19 base, and `core.locus_resolution` counts the effect allele against that base
    (E-716, `core.grch37_reference`), not against the GRCh38 REF. A site in a strand-flipped segment (E-799) is left match-only: its letters need the complement, which this path does not apply."""
    from core.grch37_reference import reference_base
    from core.position_resolver import norm_build  # noqa: F401  (the build vocabulary lives there)
    try:
        flipped = rsid in (__import__("core.grch37_positions", fromlist=["_doc"])._doc().get("inverted_segments") or {})
    except (ImportError, OSError, ValueError):
        flipped = False
    if flipped:
        return False
    ref = str(getattr(coord, "ref", "") or "").upper()
    base = reference_base(rsid, ref)
    if base is None or len(base) != 1:
        return False
    alts = {a.strip().upper() for a in str(getattr(coord, "alt", "") or "").split(",") if a.strip()}
    return base == ref or base in alts


class _CoordRecord:
    """Adapter so a coordinate-registry entry looks like a registry record
    to the back-fill loop. Carries the reference base, which is what a
    reference block establishes."""

    __slots__ = ("rsid", "chrom", "ref", "alt", "gene", "_coord")

    def __init__(self, rsid: str, coord):
        self.rsid = rsid
        self.chrom = coord.chrom
        self.ref = coord.ref
        self.alt = coord.alt
        self.gene = ""
        self._coord = coord

    @property
    def coordinate(self):
        return self._coord


class _CoordRecord37(_CoordRecord):
    """A GRCh37 placement from the coordinate registry: matched against the
    file's own records, never used to infer a reference call."""

    __slots__ = ()
    refblock_eligible = False


class _CoordRecord37Typed(_CoordRecord37):
    """A GRCh37 placement whose GRCh37 reference base, read from hg19 (`data/rsid_grch37_reference_bases.tsv`), is the registry's REF:
    a reference block over it is a reference call, as on GRCh38 (RC7 P-06)."""

    __slots__ = ()
    refblock_eligible = True


class _CoordRecord37Insertion(_CoordRecord37):
    """A GRCh37 SPDI-form insertion (empty REF), keyed at its VCF anchor: typed only from a record whose alleles are exactly this insertion."""

    __slots__ = ()


def _spdi_insertion_dose(cols: list[str], ref: str, alt: str, rec) -> int | None:
    """Copies of a registry insertion (`rec.alt`, empty REF) in a VCF record at the insertion's anchor, or None when the record is not exactly that event.

    No GRCh37 reference is installed, so the record is checked against itself: each ALT is trimmed of the bases it shares with REF (prefix, then suffix), and it is the
    registry's insertion only when nothing of REF is left, the inserted bases are the registry's, the shared prefix ends at the anchor (the record's own POS is the anchor
    when the prefix is one base), and the bases on either side of the insertion point, where the record shows them, are not the inserted base (a run of it would let the
    same insertion be written at another position). A malformed or missing genotype is None, never zero copies."""
    wants = {a.strip().upper() for a in str(getattr(rec, "alt", "") or "").split(",") if a.strip()}
    ref = str(ref or "").upper()
    hit = None
    for i, a in enumerate(str(alt or "").upper().split(","), start=1):
        k = 0
        while k < min(len(ref), len(a)) and ref[k] == a[k]:
            k += 1
        r1, a1 = ref[k:], a[k:]
        while r1 and a1 and r1[-1] == a1[-1]:
            r1, a1 = r1[:-1], a1[:-1]
        if r1 or a1 not in wants or k != 1:
            continue
        before, after = ref[0], (ref[1] if len(ref) > 1 else "")
        if before == a1[-1] or (after and after == a1[0]):
            return None                                   # inside a run of the inserted base: the spelling does not fix the position
        hit = i
        break
    if hit is None:
        return None
    sample = cols[9] if len(cols) > 9 else ""
    gt = sample.split(":", 1)[0].replace("|", "/")
    alleles = [x for x in gt.split("/") if x != ""]
    if not alleles or any(not x.isdigit() for x in alleles):
        return None
    return sum(1 for x in alleles if int(x) == hit)


class _YTreeRecord:
    """A Y-tree marker position as the back-fill loop sees it (D8c). Keyed `Y:<position in the file's build>` because most table markers have no rsID and several share one position,
    and carrying the reference base there, which is what a reference block establishes. `ref` and `alt` always differ (the alternate is the allele that is not the
    reference's), so the record is a well-formed SNV to the loops that read it."""

    __slots__ = ("alt", "chrom", "gene", "ref", "rsid")
    y_tree = True

    def __init__(self, yp):
        from core.y_reference import y_key
        self.rsid = y_key(yp.pos)
        self.chrom = "Y"
        self.ref = yp.ref
        self.alt = yp.derived if yp.derived != yp.ref else yp.ancestral
        self.gene = ""


def _y_tree_position_map(build: str = "grch38") -> dict[tuple[str, int], object]:
    """{("Y", position in `build`): record} for every position of the Y table that has a usable reference base; {} when the table or the build's sidecar is absent (a commercial build), or,
    on GRCh37, when the lift file is (D8d)."""
    from core import y_reference
    offered = y_reference.grch37_positions() if build == "grch37" else y_reference.grch38_positions()
    return {("Y", p): _YTreeRecord(yp) for p, yp in offered.items()}


_norm_chrom = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


def _alt_dosage(sample_field: str, alt_index: int) -> int | None:
    """How many copies of a specific ALT the genotype carries.

    The one thing an indel needs and a two-letter genotype string cannot give.
    """
    gt = (sample_field or "").split(":", 1)[0].replace("|", "/")
    if not gt or gt in (".", "./."):
        return None
    n = 0
    for a in gt.split("/"):
        if a == ".":
            return None
        try:
            if int(a) == alt_index:
                n += 1
        except ValueError:
            return None
    return n


def enrich_and_profile_vcf(snps_df: pd.DataFrame, path: str, build: str,
                           log=None) -> tuple[pd.DataFrame, dict]:
    """Single streaming pass over a VCF: build-gated back-fill of curated
    registry positions the rsID reader dropped, plus a profile of what the file
    contains that the pipeline can't yet interpret.

    Stage: stage 4 of 28, VCF enrichment and profiling (`pipeline/stages/vcf.py`), run on a VCF input after
    stage 2 (`core/tier1.py::parse_dna_file`) has read the file by rsID. Inputs: `snps_df`, that rsID-indexed
    frame (None is accepted only when nothing is back-filled); `path`, the VCF, plain or gzipped; `build`, the
    detected assembly (position back-fill runs only for grch37 and grch38; any other build is refused and
    recorded as `backfill_gated`); `log`, an optional message callback. Output: the frame with a row added for
    each curated registry or carrier-panel variant the file speaks to (found by position, normalized indel key
    or reference block, or a marker row where a record there could not be read; a column such a row brings,
    like `alt_dosage`, is added to the input frame as well), its `.attrs` kept across the concat and stamped
    with `variant_only_callset`, `refblock_excludes_indels` and `caller_name`; and the profile, which counts
    the records by class and lists what could not be assessed. The helpers below do each step, in this order.

    Returns (possibly-enriched snps_df, profile dict)."""
    _log = log or (lambda *a, **k: None)
    profile = _new_vcf_profile(build)

    do_backfill = build in ("grch37", "grch38")
    if not do_backfill:
        _log(f"  VCF build is '{build}' — refusing position back-fill "
             "(cannot safely pick GRCh37 vs 38 coordinates).")
        profile["backfill_gated"] = True

    #: rsID -> the record that sat on a curated indel without reconciling.
    #: These become marker rows so that a region mask cannot read the locus as
    #: confidently reference. An unreadable record is not an absent one.
    unreconciled_overlap: dict[str, str] = {}

    reg_pos, reg_sorted, indel_pos = _backfill_positions(build, do_backfill)
    carrier_idx, ref_fa, _classify, registry_indel_idx = _indel_matchers(build, do_backfill, profile, _log)
    have_rsids = set(snps_df.index) if snps_df is not None else set()
    have_y_pos = _frame_y_positions(snps_df) if ("Y" in reg_sorted and snps_df is not None) else set()
    acmg_idx = _build_acmg_index(build) if do_backfill else {}
    new_rows: dict[str, dict] = {}
    y_rows: dict[str, dict] = {}              # the Y tree's rows are held apart until the file has shown it has a Y worth reading (see `_admit_y_tree_rows`)
    _blocks_exclude_indels, _caller_name = _caller_capability(path)

    _scan_vcf_records(path, profile, new_rows, unreconciled_overlap, do_backfill=do_backfill, reg_pos=reg_pos,
                      reg_sorted=reg_sorted, indel_pos=indel_pos, carrier_idx=carrier_idx, ref_fa=ref_fa,
                      _classify=_classify, registry_indel_idx=registry_indel_idx, have_rsids=have_rsids,
                      acmg_idx=acmg_idx, _blocks_exclude_indels=_blocks_exclude_indels, have_y_pos=have_y_pos, y_rows=y_rows)
    _admit_y_tree_rows(y_rows, new_rows, profile)
    _mark_overlapping_unreconciled(unreconciled_overlap, have_rsids, new_rows, profile)
    if do_backfill and build == "grch37":
        _ci.mark_indels_not_read(have_rsids, new_rows, profile)

    if new_rows:
        snps_df = _merge_backfill_rows(snps_df, new_rows, profile, build, _log)

    profile.pop("_pending_lifted_indels", None)                    # internal: a lifted indel still waiting for its blocks at the end of the file says nothing
    _log_record_classes(profile, _log)
    _stamp_callset_attrs(snps_df, profile, _blocks_exclude_indels, _caller_name)
    return snps_df, profile


def _new_vcf_profile(build: str) -> dict:
    """The profile before the pass: the build, every record-class counter at zero, back-fill not yet gated."""
    profile = {"total_variants": 0, "without_rsid": 0, "acmg_gene_variants": 0,
               "backfilled": 0, "build": build, "backfill_gated": False,
               # RECORD-CLASS ACCOUNTING. "19,124,446 variants" and
               # "3,963,998 SNPs loaded" are both true and mean different
               # things; reporting either under the bare word "variants"
               # invites the reader to treat them as the same denominator.
               # Indels are structurally excluded from the SNP dataframe --
               # a two-character genotype string cannot represent one -- and
               # curated indels are recovered separately by the
               # reference-aware back-fill below. That is a design boundary,
               # not silent loss, and it is only defensible if it is counted.
               "reference_blocks": 0, "snv_records": 0, "indel_records": 0,
               "multiallelic_records": 0,
               # Records found AT a curated position that could not be turned
               # into a genotype. Previously dropped with no row and no
               # counter, which made a failure to read look identical to an
               # absence of data.
               "unreconciled_records": 0,
               "indel_canonical_matches": 0}
    return profile


def _backfill_positions(build: str, do_backfill: bool) -> tuple[dict, dict, set]:
    """The curated positions back-fill may claim, the same sorted per chromosome, and (GRCh38) the panel indels."""
    reg_pos = _registry_position_map(build) if do_backfill else {}
    block_pos = dict(reg_pos) if do_backfill else {}
    if do_backfill and build in ("grch38", "grch37"):
        # THE Y TREE'S POSITIONS (D8c; GRCh37 since D8d, from the lifted table). A file in a build the table has no positions for is unchanged. A curated record at the same position
        # outranks for a CALL (the rsID row the registry's readers use), and for a reference BLOCK where it can carry one. On GRCh37 a curated Y row is match-only, because it carries
        # the GRCh38 reference base (see below), so it cannot say what a block asserts there: the Y tree's record, which carries the hg19 base, answers for the block instead.
        for k, v in _y_tree_position_map(build).items():
            reg_pos.setdefault(k, v)
            held = block_pos.get(k)
            if held is None or getattr(held, "refblock_eligible", True) is False:
                block_pos[k] = v
    # Positions indexed for reference-block coverage.
    reg_sorted = _sorted_positions_by_chrom(block_pos) if do_backfill else {}
    # Which registry positions are indels, and so cannot be called absent by a
    # reference block. Keyed the same way reg_pos is.
    indel_pos = set()
    if do_backfill and build == "grch38":
        for (c, pp), rr in _carrier_position_map().items():
            if len(str(getattr(rr, "ref", "") or "")) != len(
                    str(getattr(rr, "alt", "") or "")):
                indel_pos.add((str(c), int(pp)))
    if do_backfill and build == "grch37":
        indel_pos = _ci.carrier_indel_positions(_carrier_position_map())           # the carrier-panel indels at their lifted positions (the GRCh38 rule, same panel)
    return reg_pos, reg_sorted, indel_pos


def _indel_matchers(build: str, do_backfill: bool, profile: dict, _log) -> tuple:
    """(carrier index, FASTA, classifier, registry indel index) for GRCh38; a setup failure is logged and recorded."""
    # Reference-aware indel matching, GRCh38 only. Without the assembly there
    # is no safe way to decide whether two spellings are the same variant, so
    # the path simply does not run rather than falling back on a guess.
    carrier_idx, ref_fa, _classify = {}, None, None
    registry_indel_idx: dict = {}
    if do_backfill and build in ("grch38", "grch37"):
        try:
            from core.variant_norm import Reference, classify_match
            if build == "grch37":
                from core.paths import reference_fasta
                ref_fa = Reference(str(reference_fasta("grch37")))        # the hs37d5 sequence (E-947): the same normalization, against the callset's own assembly
            else:
                ref_fa = Reference()
            _classify = classify_match
            registry_indel_idx = _registry_indel_index(build, ref_fa)
            if build == "grch38":
                carrier_idx = _carrier_position_index(_carrier_canonical_targets(ref_fa))
        except Exception as _ne:
            _log(f"  Carrier indel matching disabled: {_ne}")
            carrier_idx, ref_fa, _classify = {}, None, None
            # RECORDED, NOT ONLY LOGGED. With matching off, every curated
            # indel lands as `wgs_unreconciled`, which is indistinguishable
            # in the profile from a file that simply contained no indel at
            # that position. A log line does not reach a consumer reading
            # the profile, so the degraded state has to be a field.
            profile["indel_matching_disabled"] = repr(_ne)
    return carrier_idx, ref_fa, _classify, registry_indel_idx


def _caller_capability(path: str) -> tuple[bool, str]:
    """From the VCF header: whether the caller lets a reference block exclude an indel, and the caller's name."""
    # A caller documented to reassemble locally (core/caller_profile.py) speaks to indels in its reference blocks, so a curated indel inside such a block at adequate depth is a
    # real "no indel on either copy". Any other caller keeps the old rule: a block does not exclude an indel.
    try:
        from core.evidence import capability_from_header
        _cap, _prov = capability_from_header(path)
        _blocks_exclude_indels = bool(_cap.refblock_excludes_indels)
        _caller_name = _cap.name
    # The header reader returns on OSError itself; a truncated or corrupt gzip and a bad or non-string path still raise.
    except (ImportError, EOFError, zlib.error, ValueError, TypeError):
        _blocks_exclude_indels, _caller_name = False, "unknown"
    return _blocks_exclude_indels, _caller_name


def _scan_vcf_records(path: str, profile: dict, new_rows: dict, unreconciled_overlap: dict, *, do_backfill: bool,
                      reg_pos: dict, reg_sorted: dict, indel_pos: set, carrier_idx: dict, ref_fa, _classify,
                      registry_indel_idx: dict, have_rsids: set, acmg_idx: dict,
                      _blocks_exclude_indels: bool, have_y_pos: set | None = None, y_rows: dict | None = None) -> None:
    """The streaming pass: each record counted by class; blocks, indels and curated positions become back-fill rows."""
    from core.locus_resolution import DEFAULT_MIN_BLOCK_DEPTH as _MIN_BLOCK_DP

    opener = gzip.open if str(path).lower().endswith((".gz", ".bgz")) else open
    with opener(path, "rt", errors="ignore") as f:
        for line in f:
            if not line or line[0] == "#":
                continue
            cols = line.rstrip("\n").split("\t")
            if len(cols) < 8:
                continue
            profile["total_variants"] += 1
            chrom = _norm_chrom(cols[0])
            try:
                pos = int(cols[1])
            except ValueError:
                continue
            vid, ref, alt = cols[2], cols[3], cols[4]
            info_end = 0
            if alt in (".", "", "<*>", "<NON_REF>") and len(cols) > 7 and "END=" in cols[7]:
                for _f in cols[7].split(";"):
                    if _f.startswith("END="):
                        try:
                            info_end = int(_f[4:])
                        except ValueError:
                            info_end = 0
                        break
            if vid in (".", ""):
                profile["without_rsid"] += 1

            # Classify the record so the counts downstream are unambiguous.
            if alt in (".", "", "<*>", "<NON_REF>"):
                profile["reference_blocks"] += 1
                _count_block(profile, cols, chrom, pos, info_end, _MIN_BLOCK_DP)
            else:
                _alts = [a for a in alt.split(",")
                         if a not in ("<*>", "<NON_REF>")]
                _count_record(profile, cols, ref)
                if len(_alts) > 1:
                    profile["multiallelic_records"] += 1
                if _alts:
                    if len(ref) == 1 and all(len(a) == 1 for a in _alts):
                        profile["snv_records"] += 1
                    else:
                        profile["indel_records"] += 1

            # ACMG-gene membership (telemetry only)
            for (s, e, _gene) in acmg_idx.get(chrom, ()):
                if s <= pos <= e:
                    profile["acmg_gene_variants"] += 1
                    break

            _resolve_kw = {"reg_sorted": reg_sorted, "indel_pos": indel_pos, "have_rsids": have_rsids, "_blocks_exclude_indels": _blocks_exclude_indels,
                           "_MIN_BLOCK_DP": _MIN_BLOCK_DP, "have_y_pos": have_y_pos, "y_rows": y_rows}
            if profile.get("_pending_lifted_indels"):
                _ci.advance_lifted_indels(profile, new_rows, chrom, pos, info_end, cols, _resolve_kw)
            if do_backfill and reg_sorted and alt in (".", "", "<*>", "<NON_REF>") and info_end:
                _resolve_reference_block(cols, chrom, pos, info_end, profile, new_rows, **_resolve_kw)

            # Build-gated registry back-fill for positions the rsID reader dropped
            rec = reg_pos.get((chrom, pos)) if do_backfill else None
            if _ci.is_block_start_of_lifted_indel(rec, alt, profile):
                rec = None                         # a block starting on a lifted indel (or on dbSNP's placement of it) is read by the block rule (whole REF covered), never as that indel's own record
            dose = None
            if carrier_idx and (len(ref) != 1 or len(alt) != 1):
                rec, dose = _match_carrier_indel(cols, chrom, pos, ref, alt, rec, dose, profile,
                                                 carrier_idx=carrier_idx, ref_fa=ref_fa, _classify=_classify)
            if registry_indel_idx and (len(ref) != 1 or len(alt) != 1):
                rec, dose = _match_registry_indel(cols, chrom, pos, ref, alt, rec, dose, profile,
                                                  unreconciled_overlap, registry_indel_idx=registry_indel_idx,
                                                  ref_fa=ref_fa, _classify=_classify)

            if isinstance(rec, _CoordRecord37Insertion):
                dose = _spdi_insertion_dose(cols, ref, alt, rec)      # None leaves the record an unreadable marker, never zero copies
            if rec is not None and getattr(rec, "y_tree", False):
                _write_y_tree_row(rec, cols, pos, ref, alt, y_rows if y_rows is not None else new_rows, have_rsids, have_y_pos, profile)
            elif rec is not None and rec.rsid not in have_rsids and rec.rsid not in new_rows:
                _write_backfill_row(rec, dose, cols, chrom, pos, ref, alt, new_rows, profile)


def _resolve_reference_block(cols: list[str], chrom: str, pos: int, info_end: int, profile: dict,
                             new_rows: dict, *, reg_sorted: dict, indel_pos: set, have_rsids: set,
                             _blocks_exclude_indels: bool, _MIN_BLOCK_DP: int, have_y_pos: set | None = None, y_rows: dict | None = None) -> None:
    """Curated positions inside a reference block: hom-reference rows, indels resolved at depth, or not assessable."""
    # ── gVCF reference block: everything to END is reference ──────
    # `alt` is "." on such a record and END sits in column 8. A
    # registry position inside the span was SEQUENCED and is
    # hom-reference, which is a real negative result -- not the
    # "untested" an exact-position lookup reports.
    #
    # An indel inside a block is a different statement. A block asserts
    # no variant was CALLED, and a three-base deletion is not reliably
    # excluded at MinDP 18 by a caller that was not asked about it.
    # "F508del not detected" is not "F508del absent", so indels are
    # recorded as not assessable rather than negative.
    _covered = _positions_in_block(reg_sorted, chrom, pos, info_end)
    for _p, _r in _covered:
        if getattr(_r, "y_tree", False):
            _y_tree_block_row(_r, _p, cols, pos, info_end, y_rows if y_rows is not None else new_rows, have_rsids, have_y_pos, profile, _MIN_BLOCK_DP)
            continue
        if _r.rsid in have_rsids or _r.rsid in new_rows:
            continue
        if isinstance(_r, _ci.LiftedIndel37) and info_end < _p + len(_r.ref) - 1:
            _ci.defer_lifted_indel(profile, _r, _p, chrom, info_end, _block_depth(cols))      # the block ends inside the event's bases: wait for the next blocks, if they are contiguous
            continue
        _r_ref, _r_alt = str(getattr(_r, "ref", "") or ""), str(getattr(_r, "alt", "") or "")
        from core.callable_regions import classify_registry_variant as _cls, VC_SNV as _VC_SNV
        _r_is_indel = (chrom, _p) in indel_pos or _cls(_r_ref, _r_alt) != _VC_SNV
        if _r_is_indel and _blocks_exclude_indels:
            _bd = _block_depth(cols)
            if _bd is not None and _bd >= _MIN_BLOCK_DP:
                new_rows[_r.rsid] = {"chrom": chrom, "pos": _p, "genotype": None, "alt_dosage": 0, "source": "wgs_refblock",
                                     "depth": _bd, "block_span": f"{pos}-{info_end}"}
                profile["refblock_indel_resolved"] = profile.get("refblock_indel_resolved", 0) + 1
                continue
        if (chrom, _p) in indel_pos:
            profile.setdefault("indel_not_assessable", []).append(
                {"rsid": _r.rsid,
                 "gene": getattr(_r, "gene", ""),
                 "at": f"{chrom}:{_p}",
                 "why": (f"inside a reference block "
                         f"{pos:,}-{info_end:,}; a block asserts "
                         f"no call, which does not exclude an "
                         f"indel")})
            continue
        # NO SYNTHESIZED GENOTYPE STRING. Writing the reference
        # base twice looks harmless and is not: `_dose` counts a
        # letter inside a genotype, so any panel entry whose
        # `pathogenic_allele` happens to equal the reference base
        # reads a hom-reference position as HOMOZYGOUS AFFECTED.
        # Four entries on this panel are in exactly that state, and
        # three of them produced a false "affected" claim the first
        # time this ran. The dosage alone carries the result, and it
        # cannot be misread as an allele.
        new_rows[_r.rsid] = {
            "chrom": chrom, "pos": _p, "genotype": None,
            "alt_dosage": 0, "source": "wgs_refblock"}
        # THE BLOCK'S DEPTH TRAVELS WITH THE ROW (RC7 G2, 2026-12-02), so the one reader of these rows
        # (core.locus_resolution.resolve_locus) holds them to its floor, DEFAULT_MIN_BLOCK_DEPTH. It was left off a substitution's
        # row, and a block at 3x typed the position as reference where every other block reader would not.
        _bd = _block_depth(cols)
        if _bd is not None:
            new_rows[_r.rsid]["depth"] = _bd
        profile["refblock_resolved"] = profile.get(
            "refblock_resolved", 0) + 1


def _frame_y_positions(snps_df) -> set[int]:
    """The chrY positions the frame already holds, so a Y-tree row is never written beside a row the rsID reader already made for the same position."""
    try:
        if snps_df is None or "chrom" not in snps_df.columns or "pos" not in snps_df.columns:
            return set()
        is_y = snps_df["chrom"].astype(str).str.strip().str.upper().isin(("Y", "24", "CHRY"))
        return {int(p) for p in snps_df.loc[is_y, "pos"].dropna()}
    except (AttributeError, KeyError, TypeError, ValueError):
        return set()


def _y_tree_block_row(rec, p: int, cols: list[str], start: int, end: int, new_rows: dict, have_rsids: set, have_y_pos: set | None, profile: dict,
                      min_dp: int) -> None:
    """A Y-tree position inside a reference block: a hom-reference row that carries the reference base (D8c).

    Only a block whose depth is KNOWN and at least the floor every other block is held to speaks here. The Y has one copy and a female file may carry blocks over it,
    and a vote that rules a branch out has to rest on a position that was actually covered; a block without a depth field gives no row, which leaves the position
    unread exactly as before this change."""
    if rec.rsid in have_rsids or rec.rsid in new_rows or (have_y_pos and p in have_y_pos):
        return
    depth = _block_depth(cols)
    if depth is None or depth < min_dp:
        profile["y_tree_block_below_depth_floor"] = profile.get("y_tree_block_below_depth_floor", 0) + 1
        return
    new_rows[rec.rsid] = {"chrom": "Y", "pos": p, "genotype": None, "alt_dosage": 0, "source": "wgs_refblock", "depth": depth,
                          "block_span": f"{start}-{end}", "ref_base": rec.ref}


def _write_y_tree_row(rec, cols: list[str], pos: int, ref: str, alt: str, new_rows: dict, have_rsids: set, have_y_pos: set | None, profile: dict) -> None:
    """An explicit record at a Y-tree position: one row when it is a clean single-allele SNV call, nothing otherwise (D8c).

    Held to a stricter rule than the curated registry's records, because there are 72,000 positions here and a single derived vote moves the walk down the tree: the
    record's FILTER must be PASS or '.', and the call must be one allele (a heterozygous call on the Y is a mis-mapped read, not a genotype). No `wgs_unreconciled`
    marker is written for a record that cannot be read: that marker exists to stop a callable-region mask reading a curated locus as reference, and a Y-tree position
    has no such mask to guard against."""
    if rec.rsid in have_rsids or rec.rsid in new_rows or (have_y_pos and pos in have_y_pos):
        return
    if len(cols) > 6 and cols[6] not in ("PASS", ".", ""):
        profile["y_tree_filtered_records"] = profile.get("y_tree_filtered_records", 0) + 1
        return
    geno = vcf_gt_to_genotype(cols[9] if len(cols) > 9 else "", ref, alt, "Y", pos)
    if not geno or geno[0] != geno[1]:
        profile["y_tree_unreadable_records"] = profile.get("y_tree_unreadable_records", 0) + 1
        return
    # THE CALL IS NOT WRITTEN AS A `genotype`. Every generic reader of the frame (the sex rule among them: "male" needs more than 100 called chrY genotypes) counts a genotype, and a
    # woman's file can carry that many mis-mapped chrY calls; the Y call reads `y_call` and nothing else does.
    new_rows[rec.rsid] = {"chrom": "Y", "pos": pos, "genotype": None, "source": "wgs_ytree", "y_call": geno[0]}


def _admit_y_tree_rows(y_rows: dict, new_rows: dict, profile: dict) -> None:
    """Move the Y tree's rows into the back-fill only if the file has a Y worth reading (`core.y_reference.clears_the_floor`); otherwise leave the file as it was before the Y tree was back-filled."""
    if not y_rows:
        return
    from core.y_reference import MIN_MEGABASES, MIN_POSITIONS, clears_the_floor
    positions = [r["pos"] for r in y_rows.values()]
    if not clears_the_floor(positions):
        profile["y_tree_withheld"] = {"positions": len(positions), "megabases": len({p // 1_000_000 for p in positions}),
                                      "minimum_positions": MIN_POSITIONS, "minimum_megabases": MIN_MEGABASES}
        return
    new_rows.update(y_rows)
    profile["y_tree_refblock_rows"] = sum(1 for r in y_rows.values() if r["source"] == "wgs_refblock")
    profile["y_tree_explicit_rows"] = sum(1 for r in y_rows.values() if r["source"] == "wgs_ytree")


def _block_depth(cols) -> int | None:
    """A reference block's depth from its sample column: the lower of MIN_DP and DP, or None when neither reads."""
    if len(cols) < 10:
        return None
    ff = dict(zip(cols[8].split(":"), cols[9].split(":")))
    vals = []
    for k in ("MIN_DP", "DP"):
        try:
            vals.append(int(float(ff[k])))
        except (KeyError, ValueError):
            pass
    return min(vals) if vals else None


def _match_carrier_indel(cols: list[str], chrom: str, pos: int, ref: str, alt: str, rec, dose, profile: dict, *,
                         carrier_idx: dict, ref_fa, _classify) -> tuple:
    """(rec, dose) for an indel record matched to a carrier-panel indel; an ambiguous match is listed, never priced."""
    # An indel is matched on its normalized allele key, never on
    # position alone -- see _carrier_normkey_map.
    for _i, _a in enumerate(str(alt).split(","), start=1):
        if len(ref) == len(_a):
            continue                    # substitution
        for _can, _rec in carrier_idx.get((chrom, pos), ()):
            _lvl, _why = _classify(ref_fa, _can, chrom, pos,
                                   ref, _a)
            if _lvl.priceable:
                rec, dose = _rec, _alt_dosage(
                    cols[9] if len(cols) > 9 else "", _i)
                break
            if _lvl.name == "AMBIGUOUS":
                # Reported for resolution, never priced. A variant
                # that MIGHT be the target must not quietly acquire
                # its dollar value.
                profile.setdefault("ambiguous_carrier", []).append(
                    {"rsid": _rec.rsid,
                     "gene": getattr(_rec, "gene", ""),
                     "at": f"{chrom}:{pos} {ref}>{_a}",
                     "why": _why})
        if dose is not None:
            break
    return rec, dose


def _match_registry_indel(cols: list[str], chrom: str, pos: int, ref: str, alt: str, rec, dose, profile: dict,
                          unreconciled_overlap: dict, *, registry_indel_idx: dict, ref_fa, _classify) -> tuple:
    """(rec, dose) for an indel record matched to a curated registry indel; an unmatched overlap is kept as a marker."""
    # CURATED INDELS ARE MATCHED ON THE NORMALIZED ALLELE KEY.
    # Position alone is not identity for a length change: the same
    # event has several valid spellings, so an exact-position miss is
    # not evidence of absence. Whatever this record turns out to be,
    # its presence near a curated indel must stop the locus being
    # inferred absent later.
    for _i, _a in enumerate(str(alt).split(","), start=1):
        if len(ref) == len(_a):
            continue                      # substitution
        for _cans, _rec in registry_indel_idx.get((chrom, pos), ()):
            # "Already matched" must mean matched USEFULLY. The
            # exact-position back-fill above can claim a record --
            # setting `rec` -- without producing a dose, which is
            # exactly what happens for a registry entry written in
            # SPDI form: rs8176719 (the ABO O determinant) stores
            # `ref=''`, so no genotype string can be built from it.
            # Skipping on rsID alone then handed the record back
            # with `rec` set and `dose` None, and the branch below
            # wrote `wgs_unreconciled`. ABO could not resolve past
            # "A or O" on a 30x run for that reason alone.
            if (rec is not None and rec.rsid == _rec.rsid
                    and dose is not None):
                continue                  # already matched usefully
            matched = False
            if _cans:
                for _can in _cans:
                    _lvl, _why = _classify(ref_fa, _can, chrom,
                                           pos, ref, _a)
                    if _lvl.priceable:
                        rec, dose = _rec, _alt_dosage(
                            cols[9] if len(cols) > 9 else "", _i)
                        matched = True
                        profile["indel_canonical_matches"] = (
                            profile.get("indel_canonical_matches", 0) + 1)
                        break
            if matched:
                break
            # Not reconciled, but a variant of the right shape is
            # sitting on top of a curated indel. Record it so the
            # absence inference is blocked at that locus.
            unreconciled_overlap.setdefault(
                _rec.rsid, f"{chrom}:{pos} {ref}>{_a}")
        if dose is not None:
            break
    return rec, dose


def _write_backfill_row(rec, dose, cols: list[str], chrom: str, pos: int, ref: str, alt: str, new_rows: dict,
                        profile: dict) -> None:
    """The row for a curated record the file holds: its genotype or ALT dosage, else an unreadable-record marker."""
    sample = cols[9] if len(cols) > 9 else ""
    geno = vcf_gt_to_genotype(sample, ref, alt, chrom, pos)
    if isinstance(rec, _CoordRecord37) and len(cols) > 6 and \
            cols[6] not in ("PASS", ".", ""):
        # a record the caller itself filtered (LowQual, ...) is
        # seen, not typed: it becomes the unreadable marker below
        geno, dose = None, None
    if geno or dose is not None:
        row = {"chrom": chrom, "pos": pos,
               "genotype": geno, "source": "wgs"}
        if dose is not None:
            # `_dose` in risk/carrier.py counts one letter inside a
            # two-character genotype, which no indel can satisfy.
            # Carrying the ALT count explicitly is what makes
            # F508del -- a three-base deletion, and the commonest
            # cystic fibrosis allele -- detectable at all.
            row["alt_dosage"] = dose
        new_rows[rec.rsid] = row
    else:
        # A RECORD EXISTED HERE AND WE COULD NOT REPRESENT IT.
        # Writing nothing makes the locus indistinguishable from
        # one the file never mentioned -- and absence is exactly
        # what an external callable-region mask reads as confident
        # homozygous reference. So a representation failure would
        # become a confident WRONG call, which is strictly worse
        # than saying nothing.
        #
        # Reaching here means the position matched a curated entry
        # but the record could not be turned into a genotype: an
        # indel or MNV, a symbolic ALT, an explicit ./. no-call, a
        # malformed allele index, or a sites-only VCF with no
        # sample column. All of those are "we saw something and
        # could not read it", never "there was nothing".
        #
        # The marker row is in-band on purpose. Because
        # `resolve_locus` only consults a mask when the rsID is
        # absent from the frame, a row at this rsID makes that
        # branch unreachable by construction -- no coordination
        # between the two modules is required, and any future
        # consumer of absence inherits the protection.
        #
        # The source string must not contain "refblock":
        # `allele_dose` tests that as a substring and would grant
        # reference-block semantics to a record we failed to read.
        new_rows[rec.rsid] = {
            "chrom": chrom, "pos": pos, "genotype": None,
            "source": "wgs_unreconciled"}
        profile["unreconciled_records"] = (
            profile.get("unreconciled_records", 0) + 1)


def _mark_overlapping_unreconciled(unreconciled_overlap: dict, have_rsids: set, new_rows: dict,
                                   profile: dict) -> None:
    """Marker rows, at the registry coordinate, for curated indels a record overlapped without reconciling."""
    from core.rsid_coordinates import lookup as _lookup_coord
    for _rsid, _at in unreconciled_overlap.items():
        if _rsid in have_rsids or _rsid in new_rows:
            continue
        _c = _lookup_coord(_rsid)
        new_rows[_rsid] = {"chrom": getattr(_c, "chrom", "") if _c else "",
                           "pos": getattr(_c, "pos", 0) if _c else 0,
                           "genotype": None, "source": "wgs_unreconciled"}
        profile["unreconciled_records"] = profile.get("unreconciled_records", 0) + 1
        profile.setdefault("overlapping_unreconciled", []).append(
            {"rsid": _rsid, "record": _at})


def _merge_backfill_rows(snps_df: pd.DataFrame, new_rows: dict, profile: dict, build: str,
                         _log) -> pd.DataFrame:
    """The frame with the back-filled rows appended, columns aligned both ways (the input frame gains any new one)."""
    add = pd.DataFrame.from_dict(new_rows, orient="index")
    add.index.name = snps_df.index.name or "rsid"
    # Align in BOTH directions. Selecting `add[snps_df.columns]` alone
    # silently discarded any column the back-fill introduced -- which meant
    # `alt_dosage` never reached the frame, so every position resolved from
    # a reference block read as untested. The synthesized genotype string
    # that used to stand in for it survived only because `genotype` was
    # already a column, and it was the thing making a hom-reference
    # position report as affected.
    for c in snps_df.columns:
        if c not in add.columns:
            add[c] = None
    for c in add.columns:
        if c not in snps_df.columns:
            snps_df[c] = None
    # `pd.concat` returns a NEW frame and does not carry `.attrs` across,
    # so the assay stamp set at load is silently dropped here. Every
    # coverage sentence downstream then falls back to neutral wording --
    # or, before this was noticed, to array-era "chip gap" prose on a
    # whole genome. Re-stamp at the source rather than relying on each
    # caller to remember.
    _attrs = dict(getattr(snps_df, "attrs", {}) or {})
    snps_df = pd.concat([snps_df, add[snps_df.columns]])
    try:
        snps_df.attrs.update(_attrs)
    except AttributeError:     # a frame without `.attrs`
        pass
    _y_rows = sum(1 for k in new_rows if str(k).startswith("Y:"))
    profile["backfilled"] = len(new_rows) - _y_rows
    if profile["backfilled"] or not _y_rows:
        _log(f"  VCF back-fill: added {profile['backfilled']} curated registry "
             f"variant(s) that had no rsID in the file (build {build}).")
    if _y_rows:
        _log(f"  Y-tree back-fill: added {_y_rows} chrY row(s) at Y-tree positions ({profile.get('y_tree_explicit_rows', 0)} explicit calls, "
             f"{profile.get('y_tree_refblock_rows', 0)} reference-block positions; build {build}).")
    return snps_df


def _log_record_classes(profile: dict, _log) -> None:
    """Logs the record classes, the indel boundary and the profile (ACMG gene membership, never actionability)."""
    # GENE MEMBERSHIP IS NOT ACTIONABILITY. The previous wording --
    # "~9,904 in ACMG actionable genes (not yet interpreted)" -- reads as
    # 9,904 actionable variants. It is not. It counts every record falling
    # anywhere inside the coordinate span of a gene on the ACMG
    # secondary-findings list; the overwhelming majority are common, benign or
    # intronic. "Actionable" is a property of a CLASSIFIED VARIANT, never of
    # the gene it happens to sit in, and nothing here has been classified.
    _log(f"  VCF record classes: {profile['total_variants']:,} total · "
         f"{profile['reference_blocks']:,} reference blocks · "
         f"{profile['snv_records']:,} SNV · "
         f"{profile['indel_records']:,} indel · "
         f"{profile['multiallelic_records']:,} multiallelic")
    # L2 (2026-12-02): this said non-curated indels were "NOT screened by this build". They are: the ClinVar screen
    # (risk/clinical_variants.py) reads every record of the file and looks each insertion or deletion allele up by its
    # normalized key, as it does a substitution, and says how many it screened.
    _log(f"  Indels are not loaded into the SNP-centric dataframe (a "
         f"2-character genotype cannot represent one). Curated indels are "
         f"recovered by reference-aware back-fill; every indel, curated or "
         f"not, is screened against ClinVar by the clinical-variants screen.")
    _log(f"  VCF profile: {profile['total_variants']:,} records · "
         f"{profile['without_rsid']:,} without rsID · "
         f"{profile['acmg_gene_variants']:,} records located within "
         "ACMG-reportable gene regions (gene membership only — NOT a count "
         "of actionable, pathogenic or clinically classified variants).")


def _stamp_callset_attrs(snps_df: pd.DataFrame, profile: dict, _blocks_exclude_indels: bool,
                        _caller_name: str) -> None:
    """Stamps `.attrs`: whether the callset is variant-only, whether blocks exclude indels, and the caller's name."""
    # VARIANT-ONLY FLAG (2026-09-26): no reference block anywhere means an
    # absent position is not a homozygous-reference call. Consumers that
    # score over positions (polygenic panels) must not read the explicitly
    # recorded, mostly non-reference rows as the sample's burden.
    try:
        snps_df.attrs["variant_only_callset"] = profile.get("reference_blocks", 0) == 0
        snps_df.attrs["callable_bases"] = {k: int(profile.get(k, 0)) for k in ("block_bases_read", "block_bases_thin", "called_record_bases")}
        snps_df.attrs["refblock_excludes_indels"] = _blocks_exclude_indels
        snps_df.attrs["caller_name"] = _caller_name
    except AttributeError:     # no frame (`snps_df` may be None), or one without `.attrs`
        pass
