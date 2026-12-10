# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Variant watch: what a genome was checked for, and what changed when ClinVar did.

THE PROJECT'S ASK (2026-10-19): a whole genome is read once, but what its variants MEAN keeps changing as ClinVar reclassifies them. A
report that only lists today's pathogenic matches cannot tell its reader either (a) which genes it actually checked, or (b) that a
variant they carry was reclassified last month. This module adds both, without keeping a second copy of the genome:

  1. SITE COVERAGE, gene by gene. While the ClinVar screen streams the VCF it counts, for every ACMG secondary-findings gene, how many of
     ClinVar's known pathogenic sites the file actually reads (an explicit call, a reference block with depth >= the locus resolver's
     DEFAULT_MIN_BLOCK_DEPTH, or a declared callable region). "Checked, none found" is printed only where that count says so, and it is a
     statement about KNOWN pathogenic sites: a variant ClinVar has never seen is not covered by it.
  2. A DATED SNAPSHOT of every classified match (`variant_watch.json`, written beside the report, never in the repository) with the
     ClinVar release that answered, the engine commit and the input file's hash.
  3. AN ATTRIBUTED DIFF between two snapshots (`--compare`). Each change is labeled by its cause, because only one cause is news:
       CLINVAR_RECLASSIFIED  ClinVar changed the classification of a variant the person carries (either direction)
       CLINVAR_NEW_RECORD    a variant the person carries now has a ClinVar record in the screened classes
       CLINVAR_DROPPED       a matched record left the screened classes (reclassified to benign or uncertain outside the ACMG genes,
                             or withdrawn) -- a finding the person may have acted on, so it is reported, not hidden
       ENGINE_CHANGE         same ClinVar release (or the same record in both archived releases): this program reads the site differently
       INPUT_CHANGE          a different input file
       UNATTRIBUTED          the release changed and the earlier release's table was not archived, so ClinVar and engine changes
                             cannot be separated; also when a variant held in a WATCH table is compared and that release's watch table
                             was not archived (archives made before 2026-11-23 kept fewer of them), because the main table alone would
                             read the record as absent
     The weekly ClinVar refresh archives each release's distilled table (`archive_table`) so that a change can be checked against the
     record in both releases.

The person's VCF stays the permanent record; re-running against a newer release is the full reanalysis. `risk/reanalysis.py` re-checks a
saved snapshot against the current release without the genome, and says what that cannot see. Educational screening, not a clinical
test: a ClinVar pathogenic match must be confirmed in an accredited laboratory, and a downgrade should be discussed before any change.
"""
from __future__ import annotations

import bisect
import datetime as _dt
import gzip
import json
import shutil
import subprocess
from collections.abc import Mapping
from pathlib import Path
from typing import Any

from core.variant_norm import bare_chrom

SCHEMA = "variant_watch/1"
ARCHIVE_KEEP = 52            # about a year of weekly releases, ~6 MB each
#: The same year as the main table (2026-11-23, lane B, B6). It was a quarter, so for a snapshot 14 to 52 weeks old the
#: main table could answer and the watch table could not, and a watched variant's change went unattributed (`diff`,
#: `_watch_table_missing`). About 10 MB a build a week, so a year of both builds is about 1 GB of archive.
WATCH_ARCHIVE_KEEP = ARCHIVE_KEEP

#: Genes whose short-read calls are confounded by a pseudogene or paralog, so site coverage overstates what was checked. PMS2 has the
#: PMS2CL pseudogene (an ACMG SF gene); the others are not ACMG genes but are asked about by the same person.
PSEUDOGENE_CONFOUNDED = {"PMS2": "PMS2CL pseudogene: short reads cannot always place a variant in PMS2 rather than PMS2CL"}

_CHECKED_SHARE = 0.95
_PARTLY_SHARE = 0.50          # below this a gene is NOT checked: a few explicit calls in a variants-only file are not a check


_norm_chrom = bare_chrom  # one chromosome normalizer: `core.variant_norm.bare_chrom` (chr7 -> 7, chrM -> MT)


_CHROM_CODE = {**{str(i): i for i in range(1, 23)}, "X": 23, "Y": 24, "MT": 25}
_KIND_TEXT = {"U": "Uncertain_significance", "C": "Conflicting_classifications_of_pathogenicity"}


def _pcode(chrom: str, pos: int) -> int:
    return (_CHROM_CODE.get(str(chrom), 0) << 32) | int(pos)


def _alt_hash(ref: str, alt: str) -> int:
    import hashlib
    return int.from_bytes(hashlib.blake2b(f"{ref}>{alt}".encode(), digest_size=8).digest(), "little")


class WatchIndex:
    """The ClinVar WATCH table (uncertain and conflicting records in every gene) held compactly: about 1.5 million rows would cost
    hundreds of megabytes as dicts, so they live in sorted numpy arrays (position code, 64-bit hash of REF>ALT, kind, stars, gene index)
    with a one-byte-per-bucket prefilter, and `lookup` answers one normalized key in microseconds. A hash collision needs the same
    chromosome and position AND the same 64-bit REF>ALT hash."""

    _BUCKETS = 1 << 25

    def __init__(self, path):
        import array
        import numpy as np
        pc, ah, kind, stars, gi = (array.array("Q"), array.array("Q"), array.array("B"), array.array("B"), array.array("H"))
        genes: list[str] = []
        gidx: dict[str, int] = {}
        with gzip.open(path, "rt") as f:
            header = f.readline().rstrip("\n").split("\t")
            if header[:7] != ["chrom", "pos", "ref", "alt", "kind", "stars", "gene"]:
                raise ValueError("not a watch table")
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:
                    continue
                code = _CHROM_CODE.get(p[0], 0)
                if not code:
                    continue
                pc.append((code << 32) | int(p[1]))
                ah.append(_alt_hash(p[2], p[3]))
                kind.append(1 if p[4] == "U" else 2)
                stars.append(min(int(p[5] or 0), 4))
                g = p[6]
                if g not in gidx:
                    gidx[g] = len(genes)
                    genes.append(g)
                gi.append(gidx[g])
        order = np.argsort(np.frombuffer(pc, dtype=np.uint64), kind="stable")
        self._pc = np.frombuffer(pc, dtype=np.uint64)[order]
        self._ah = np.frombuffer(ah, dtype=np.uint64)[order]
        self._kind = np.frombuffer(kind, dtype=np.uint8)[order]
        self._stars = np.frombuffer(stars, dtype=np.uint8)[order]
        self._gi = np.frombuffer(gi, dtype=np.uint16)[order]
        self._genes = genes
        self._bits = bytearray(self._BUCKETS)
        for x in self._pc.tolist():
            self._bits[x & (self._BUCKETS - 1)] = 1
        self.rows = int(len(self._pc))

    def lookup(self, key):
        """(kind letter, stars, gene) for a normalized (chrom, pos, ref, alt) key, or None."""
        code = _CHROM_CODE.get(key[0], 0)
        if not code:
            return None
        x = (code << 32) | int(key[1])
        if not self._bits[x & (self._BUCKETS - 1)]:
            return None
        import numpy as np
        i = int(np.searchsorted(self._pc, np.uint64(x), side="left"))
        h = _alt_hash(key[2], key[3])
        n = self.rows
        while i < n and int(self._pc[i]) == x:
            if int(self._ah[i]) == h:
                return ("U" if self._kind[i] == 1 else "C", int(self._stars[i]), self._genes[int(self._gi[i])])
            i += 1
        return None


_WATCH_CACHE: dict = {}


def load_watch_index(build: str):
    """The watch index for a build, or None if its table was never built. Cached by file identity."""
    from risk.clinical_variants import CLINVAR_DIR
    path = CLINVAR_DIR / f"clinvar_watch_{build}.tsv.gz"
    if not path.exists():
        return None
    st = path.stat()
    ident = (str(path), st.st_mtime_ns, st.st_size)
    if _WATCH_CACHE.get("ident") != ident:
        _WATCH_CACHE["ident"], _WATCH_CACHE["index"] = ident, WatchIndex(path)
    return _WATCH_CACHE["index"]


def _fmt(format_field: str, sample: str) -> dict:
    if not format_field or not sample:
        return {}
    return dict(zip(format_field.split(":"), sample.split(":")))


def _int(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def _block_depth(f: Mapping[str, str]) -> int | None:
    """A reference block's depth: its MIN_DP when the file states one, else its DP. A stated MIN_DP of 0 means a base inside the
    block was not read, so it is never replaced by the block's DP."""
    dp = _int(f.get("MIN_DP"))
    return dp if dp is not None else _int(f.get("DP"))


class SiteCoverage:
    """Marks which known pathogenic ClinVar sites, per gene, a VCF actually reads. Built from the distilled ClinVar table so it costs no
    second pass over the genome: `observe` is called on each VCF record inside the ClinVar screen's own loop."""

    def __init__(self, table: dict, genes, mask=None, min_block_depth: int | None = None, blocks_exclude_indels: bool = False):
        if min_block_depth is None:
            from core.locus_resolution import DEFAULT_MIN_BLOCK_DEPTH as min_block_depth
        self.min_depth = min_block_depth
        #: RC7 D-A-202 (2026-12-02): a block from a caller that reassembles locally (core.evidence, from the file's header) speaks to
        #: indels too, as the curated rows already read it (core.genome_input); with it a block at depth reads an indel position.
        self.blocks_exclude_indels = bool(blocks_exclude_indels)
        self.mask = mask
        genes = set(genes)
        by_chrom: dict[str, dict[int, str]] = {}
        #: positions where at least one known pathogenic site is an insertion or deletion: a reference block or an SNV-only mask does
        #: not vouch for indel absence (core.callable_regions), so those positions are read only by an explicit call there
        self._indel: dict[str, set[int]] = {}
        #: every known pathogenic allele at each position, for the alignment's reads (`read_from_alignment`)
        self._alleles: dict[str, dict[int, list[tuple[str, str]]]] = {}
        for (chrom, pos, ref, alt), rec in table.items():
            if rec.get("is_vus") or rec.get("gene") not in genes:
                continue
            c = _norm_chrom(chrom)
            by_chrom.setdefault(c, {})[int(pos)] = rec["gene"]
            self._alleles.setdefault(c, {}).setdefault(int(pos), []).append((ref, alt))
            if len(ref) != 1 or len(alt) != 1:
                self._indel.setdefault(c, set()).add(int(pos))
        self._pos = {c: sorted(d) for c, d in by_chrom.items()}
        self._gene = by_chrom
        self._covered: dict[str, set[int]] = {c: set() for c in by_chrom}
        self.sites = {}
        for d in by_chrom.values():
            for g in d.values():
                self.sites[g] = self.sites.get(g, 0) + 1
        self.saw_reference_blocks = False
        self.reads: dict | None = None                  # what the alignment's reads settled, when `read_from_alignment` ran
        self._by_reads: dict[str, dict[int, dict]] = {}

    def _mark_range(self, chrom: str, start: int, end: int, snv_only: bool = False):
        ps = self._pos.get(chrom)
        if not ps:
            return
        i = bisect.bisect_left(ps, start)
        cov = self._covered[chrom]
        indel = self._indel.get(chrom, ())
        while i < len(ps) and ps[i] <= end:
            if not (snv_only and ps[i] in indel):
                cov.add(ps[i])
            i += 1

    def observe(self, cols: list[str]):
        chrom = _norm_chrom(cols[0])
        if chrom not in self._pos:
            return
        pos = _int(cols[1])
        if pos is None:
            return
        alts = cols[4].split(",")
        f = _fmt(cols[8] if len(cols) > 8 else "", cols[9] if len(cols) > 9 else "")
        gt = f.get("GT", "")
        if not gt or "." in gt.replace("|", "/").split("/"):
            return
        symbolic_only = all(a in ("<NON_REF>", "<*>", ".", "") for a in alts)
        if symbolic_only:
            end = pos
            for kv in cols[7].split(";"):
                if kv.startswith("END="):
                    end = _int(kv[4:]) or pos
            dp = _block_depth(f)
            if dp is None or dp < self.min_depth:
                return
            self.saw_reference_blocks = True
            self._mark_range(chrom, pos, end, snv_only=not self.blocks_exclude_indels)
        else:
            self._mark_range(chrom, pos, pos + max(0, len(cols[3]) - 1))

    def _mask_reads(self, chrom: str, p: int) -> bool:
        if self.mask is None or not self.mask.covers(chrom, p):
            return False
        return self.mask.vouches_for_indels if p in self._indel.get(chrom, ()) else self.mask.vouches_for_snvs

    def _callset_reads(self, chrom: str, p: int) -> bool:
        return p in self._covered[chrom] or self._mask_reads(chrom, p)

    def read_from_alignment(self, read_source, build: str, *, identity: str | None = None, log=None) -> None:
        """Ask the alignment's reads about every known pathogenic position the callset left unread (the author, 2026-12-02: "this is
        all in the bam so it should be there").

        A variants-only file writes a record only where the person differs from the reference, so its silence at a site is not a
        reading. The reads are: `core.reads.assess_sites` holds each position to the rule every read-level screen in this program
        uses (`assess_site`): at least half the reads there confidently placed (MQ>=50), at least 10 usable reads (MQ>=50, base
        quality >= 15), 20 for an insertion or deletion, and no known pathogenic allele carried by 3 or more reads making 15% or more
        of them. A position counts as read only when EVERY known pathogenic allele at it screens negative; one the reads show is
        reported, never counted as read; one they cannot settle stays unread with its depth. Nothing is inferred where the reads are
        thin, and the callset's own readings are never overridden."""
        import time
        from types import SimpleNamespace

        from core.reads import assess_sites
        rbuild = str(getattr(read_source, "build", "") or "").lower()
        if rbuild not in ("grch37", "grch38") or rbuild != str(build or "").lower():
            self.reads = {"available": False, "reason": f"the alignment's build ({rbuild or 'not known'}) is not the ClinVar table's ({build})"}
            return
        todo = []
        for chrom, ps in self._pos.items():
            for p in ps:
                if not self._callset_reads(chrom, p):
                    todo.append((chrom, p, [SimpleNamespace(ref=r, alt=a, vclass=("snv" if len(r) == len(a) else
                                                                                 "insertion" if len(a) > len(r) else "deletion"))
                                           for r, a in self._alleles[chrom][p]]))
        t0 = time.monotonic()
        got = assess_sites(read_source, todo)
        seconds = round(time.monotonic() - t0, 1)
        tally = {"screened_negative": 0, "alternate_observed": 0, "not_assessable": 0, "not_covered": 0}
        for chrom, p, recs in todo:
            res = got.get((chrom, p)) or []
            states = {r["state"] for r in res}
            if "alternate_observed" in states:
                state = "alternate_observed"
            elif res and states == {"screened_negative"}:
                state = "screened_negative"
            elif "not_assessable" in states:
                state = "not_assessable"
            else:
                state = "not_covered"
            tally[state] += 1
            entry = {"state": state, "effective_depth": (res[0].get("effective_depth") if res else None)}
            if state == "alternate_observed":
                entry["alleles"] = [{"ref": rec.ref, "alt": rec.alt, "reason": r["reason"]}
                                    for rec, r in zip(recs, res, strict=True) if r["state"] == "alternate_observed"]
            elif state != "screened_negative":
                entry["reason"] = next((r["reason"] for r in res if r["state"] == state), "")
            self._by_reads.setdefault(chrom, {})[p] = entry
        self.reads = {"available": True, "build": rbuild, "identity": identity or "", "positions_asked": len(todo), "states": tally,
                      "seconds": seconds,
                      "rule": ("a known pathogenic position the callset left unread is read from the alignment when at least half its reads "
                               "are confidently placed (MQ>=50), at least 10 usable reads cover it (MQ>=50, base quality >= 15; 20 for an "
                               "insertion or deletion) and no known pathogenic allele there is carried by 3 or more reads making 15% or "
                               "more of them")}
        if log:
            log(f"  Site coverage from the reads: {tally['screened_negative']:,} of {len(todo):,} positions the callset left silent read as "
                f"reference, {tally['alternate_observed']} show a known pathogenic allele, {seconds}s")

    def result(self) -> dict:
        covered: dict[str, int] = {}
        by_reads: dict[str, int] = {}
        observed: dict[str, list] = {}
        unread_depths: dict[str, list] = {}
        for chrom, cov in self._covered.items():
            g = self._gene[chrom]
            rd = self._by_reads.get(chrom, {})
            for p in self._pos[chrom]:
                if p in cov or self._mask_reads(chrom, p):
                    covered[g[p]] = covered.get(g[p], 0) + 1
                elif p in rd:
                    e = rd[p]
                    if e["state"] == "screened_negative":
                        by_reads[g[p]] = by_reads.get(g[p], 0) + 1
                    elif e["state"] == "alternate_observed":
                        observed.setdefault(g[p], []).append({"chrom": chrom, "pos": p, "alleles": e["alleles"]})
                    else:
                        unread_depths.setdefault(g[p], []).append(float(e.get("effective_depth") or 0.0))
        genes = {}
        for g, n in sorted(self.sites.items()):
            row = {"pathogenic_sites": n, "sites_read": covered.get(g, 0) + by_reads.get(g, 0)}
            if self.reads and self.reads.get("available"):
                d = unread_depths.get(g, [])
                row.update(sites_read_vcf=covered.get(g, 0), sites_read_bam=by_reads.get(g, 0), reads_show_allele=observed.get(g, []),
                           unread_by_reads=len(d), unread_median_depth=(round(float(sorted(d)[len(d) // 2]), 1) if d else None))
            genes[g] = row
        out = {"genes": genes,
               "reference_blocks_seen": self.saw_reference_blocks,
               "blocks_read_indels": self.blocks_exclude_indels,
               "callable_mask": None if self.mask is None else self.mask.provenance(),
               "min_block_depth": self.min_depth,
               "rule": ("a site is read by an explicit genotype call at it, by a reference block with depth >= min_block_depth (single-base "
                        "sites only), or by a declared callable region that vouches for its variant class")}
        if self.reads is not None:
            out["reads"] = self.reads
            if self.reads.get("available"):
                out["rule"] += "; a site the callset left unread is then read from the alignment: " + self.reads["rule"]
        return out


# ── what a later re-check needs without the genome (2026-11-23, lane B, B8) ──────────────────────────────────────────────────────
#: Written into the run folder by the variant-watch writer (pipeline/common.py), read by risk/reanalysis.py. Both are AS SENSITIVE
#: AS THE GENOME: they stay in the run folder, are ignored by git, are refused by the privacy guard, and are never exported.
CARRIED_NAME = "carried_variants.tsv.gz"
READABLE_NAME = "readable_intervals.bed.gz"
CARRIED_HEADER = ("# GENOMELENS CARRIED VARIANTS. AS SENSITIVE AS THE GENOME: every allele the input file says this person carries. "
                  "Keep it in the run folder; never commit, share or export it.\n"
                  "# chrom\tpos\tref\talt\tzygosity  (ClinVar's normalized key; a re-check reads it in place of the genome)\n")
READABLE_HEADER = ("# GENOMELENS READABLE INTERVALS. AS SENSITIVE AS THE GENOME: where the input file reads this person's genome. "
                   "Keep it in the run folder; never commit, share or export it.\n"
                   "# BED, 0-based half-open: explicit genotype calls and reference blocks with depth >= {depth}. It shows the absence "
                   "of a single-base variant only, never of an insertion or deletion.\n")


class CarriedRecord:
    """What the screen's one pass kept for a later re-check: the carried alleles and the readable stretches, gzip-compressed, until
    the variant-watch writer moves them into the run folder. Its repr and str give counts only, so a result serialized by mistake
    (a JSON payload written with `default=str`) never prints a genotype."""

    __slots__ = ("carried_gz", "min_block_depth", "n_carried", "n_intervals", "readable_gz")

    def __init__(self, carried_gz: bytes, readable_gz: bytes | None, n_carried: int, n_intervals: int, min_block_depth: int):
        self.carried_gz, self.readable_gz = carried_gz, readable_gz
        self.n_carried, self.n_intervals, self.min_block_depth = n_carried, n_intervals, min_block_depth

    def __repr__(self) -> str:
        return f"CarriedRecord(n_carried={self.n_carried}, n_intervals={self.n_intervals}; content not shown)"

    __str__ = __repr__


class CarriedRecorder:
    """Fed by the ClinVar screen's own loop, so the genome is still read once: `carried` for every allele the sample carries,
    `observe` for every record. Readable stretches are merged as they come (a gVCF is sorted within each contig), and are kept
    only when the file has reference blocks: a variants-only file shows absence nowhere, so it gets no interval file."""

    def __init__(self, min_block_depth: int | None = None):
        import io
        if min_block_depth is None:
            from core.locus_resolution import DEFAULT_MIN_BLOCK_DEPTH as min_block_depth
        self.min_depth = int(min_block_depth)
        self._cbuf, self._rbuf = io.BytesIO(), io.BytesIO()
        self._cgz = gzip.GzipFile(fileobj=self._cbuf, mode="wb", mtime=0)
        self._rgz = gzip.GzipFile(fileobj=self._rbuf, mode="wb", mtime=0)
        self._open: list | None = None              # [chrom, start, end], 1-based inclusive
        self.n_carried = self.n_intervals = 0
        self.saw_blocks = False

    def carried(self, key: tuple, zygosity: str) -> None:
        self._cgz.write(f"{key[0]}\t{key[1]}\t{key[2]}\t{key[3]}\t{zygosity}\n".encode())
        self.n_carried += 1

    def _flush(self) -> None:
        if self._open is not None:
            c, a, b = self._open
            self._rgz.write(f"{c}\t{a - 1}\t{b}\n".encode())
            self.n_intervals += 1
            self._open = None

    def _read(self, chrom: str, start: int, end: int) -> None:
        o = self._open
        if o is not None and o[0] == chrom and start <= o[2] + 1:
            o[2] = max(o[2], end)
            return
        self._flush()
        self._open = [chrom, start, end]

    def observe(self, cols: list[str]) -> None:
        pos = _int(cols[1])
        if pos is None:
            return
        f = _fmt(cols[8] if len(cols) > 8 else "", cols[9] if len(cols) > 9 else "")
        gt = f.get("GT", "")
        if not gt or "." in gt.replace("|", "/").split("/"):
            return
        chrom = _norm_chrom(cols[0])
        if all(a in ("<NON_REF>", "<*>", ".", "") for a in cols[4].split(",")):
            end = pos
            for kv in cols[7].split(";"):
                if kv.startswith("END="):
                    end = _int(kv[4:]) or pos
            dp = _block_depth(f)
            if dp is None or dp < self.min_depth:
                return
            self.saw_blocks = True
            self._read(chrom, pos, end)
        else:
            self._read(chrom, pos, pos + max(0, len(cols[3]) - 1))

    def finish(self) -> CarriedRecord:
        self._flush()
        self._cgz.close()
        self._rgz.close()
        return CarriedRecord(self._cbuf.getvalue(), self._rbuf.getvalue() if self.saw_blocks else None, self.n_carried,
                             self.n_intervals if self.saw_blocks else 0, self.min_depth)


def gene_status(cvr: Mapping[str, Any]) -> list[dict]:
    """One row per ACMG secondary-findings gene: what was found, and how much of the gene's known pathogenic sites the file read."""
    from risk.clinical_variants import _ACMG_SF_INHERITANCE
    cov = ((cvr.get("site_coverage") or {}).get("genes")) or {}
    blocks_seen = bool((cvr.get("site_coverage") or {}).get("reference_blocks_seen"))
    indels_by_blocks = bool((cvr.get("site_coverage") or {}).get("blocks_read_indels"))
    plp = {}
    for f in cvr.get("findings") or []:
        plp.setdefault(f["gene"], []).append(f)
    vus = {}
    for f in cvr.get("vus_in_acmg") or []:
        vus.setdefault(f["gene"], []).append(f)
    rows = []
    for gene in sorted(_ACMG_SF_INHERITANCE):
        c = cov.get(gene, {"pathogenic_sites": 0, "sites_read": 0})
        n, r = c["pathogenic_sites"], c["sites_read"]
        share = (r / n) if n else None
        with_reads = "sites_read_bam" in c                    # the alignment's reads were asked (`SiteCoverage.read_from_alignment`)
        src = f" (VCF {c['sites_read_vcf']:,} / BAM {c['sites_read_bam']:,})" if with_reads else ""
        seen = c.get("reads_show_allele") or []
        if gene in plp:
            state = "PATHOGENIC_MATCHED"
            text = "ClinVar pathogenic or likely pathogenic variant matched: confirm in an accredited laboratory"
        elif seen:
            state = "READS_SHOW_ALLELE"
            where = "; ".join(f"{s_['chrom']}:{s_['pos']:,} {a['ref']}>{a['alt']}" for s_ in seen[:3] for a in s_["alleles"][:1])
            text = (f"the alignment's reads show a known pathogenic allele at {len(seen)} site(s) the callset did not call ({where}"
                    f"{'; more in the snapshot' if len(seen) > 3 else ''}): not a finding until a variant caller or an accredited "
                    "laboratory confirms it")
        elif gene in vus:
            state = "UNCERTAIN_ONLY"
            text = "only a variant of uncertain significance matched: not actionable, watched for reclassification"
        elif share is None:
            state = "NO_KNOWN_SITES"
            text = "no ClinVar pathogenic sites in the table for this gene"
        elif share >= _CHECKED_SHARE:
            state = "CHECKED_NONE_FOUND"
            text = f"{r:,} of {n:,} known pathogenic sites read{src}; none carries a pathogenic allele"
        elif share >= _PARTLY_SHARE:
            state = "PARTLY_CHECKED"
            text = f"only {r:,} of {n:,} known pathogenic sites read{src}; no pathogenic allele among them"
        elif with_reads:
            state = "NOT_CHECKED"
            text = f"{r:,} of {n:,} known pathogenic sites read{src}: the rest are thinly covered or poorly mapped in the alignment too"
        elif blocks_seen:
            # THE STATED CAUSE FOLLOWS THE FILE (RC7 D-A-202): with reference blocks read, the unread sites are where the blocks are
            # thin, absent or (for indels, from a caller that does not reassemble) silent, not a variants-only file.
            state = "NOT_CHECKED"
            text = (f"{r:,} of {n:,} known pathogenic sites read: this file's reference blocks do not cover the rest at adequate depth"
                    + ("" if indels_by_blocks else ", and its caller's blocks do not speak to insertions or deletions, which most of "
                       "this gene's known pathogenic sites are") + "; the alignment given with --bam would read them")
        else:
            state = "NOT_CHECKED"
            text = (f"{r:,} of {n:,} known pathogenic sites read: this file does not show what is absent here (a variants-only file "
                    "needs its gVCF, with reference blocks, or a callable-regions BED)")
        if with_reads and state in ("PARTLY_CHECKED", "NOT_CHECKED", "CHECKED_NONE_FOUND") and c.get("unread_by_reads"):
            text += (f"; {c['unread_by_reads']:,} site(s) the reads could not settle (median usable depth "
                     f"{c['unread_median_depth']:g}x, against a floor of 10x, 20x for an insertion or deletion)")
        row = {"gene": gene, "state": state, "text": text, "pathogenic_sites": n, "sites_read": r,
               "share_read": None if share is None else round(share, 4)}
        if with_reads:
            row.update(sites_read_vcf=c["sites_read_vcf"], sites_read_bam=c["sites_read_bam"], reads_show_allele=seen)
        if gene in PSEUDOGENE_CONFOUNDED:
            row["caveat"] = PSEUDOGENE_CONFOUNDED[gene]
        rows.append(row)
    return rows


def smn_statement(cvr: Mapping[str, Any]) -> dict:
    cn = cvr.get("copy_number")
    if not cn:
        return {"state": "NOT_ASSESSED",
                "text": ("SMN1 copy number not assessed: no DRAGEN SMN caller file was found beside the VCF or given with --smn-calls. A "
                         "small-variant VCF cannot see the SMN1 deletion behind most spinal muscular atrophy, so carrier status is unknown.")}
    # THE ENGINE'S READING IS `{"SMN1": {"copies": N, "caller": ...}}` (core.smn_calls.SmnCall.engine_reading), the shape stage 12 puts on the result. This read the
    # flat key `smn1_cn`, which only a hand-built dict has, so every called SMN1 (a one-copy carrier included) was stated as "no call". The flat shape is still read.
    reading = cn.get("SMN1") if isinstance(cn, dict) and isinstance(cn.get("SMN1"), dict) else None
    if reading is not None:
        smn1, caller = reading.get("copies"), str(reading.get("caller") or "")
    else:
        smn1, caller = (cn.get("smn1_cn") if isinstance(cn, dict) else None), ""
    who = "the provider's DRAGEN SMN caller" if not caller or caller.upper().startswith("DRAGEN") else f"{caller}, run on the reads of this alignment"
    return {"state": "ASSESSED", "smn1_copy_number": smn1, "reading": cn,
            "text": (f"SMN1 copy number from {who}: " + ("no call" if smn1 is None else str(smn1)))}


def _same_record(a: dict | None, b: dict | None) -> bool:
    """Whether two table records say the same thing. The watch table spells every uncertain record the plain way ("Uncertain_significance")
    and the main table keeps ClinVar's own string (a few read "Uncertain_significance/Uncertain_risk_allele"), so an uncertain variant that
    moves from one table to the other when the distill rule changes (ACMG SF v3.3, 2026-11-23) must not read as ClinVar having changed its
    mind."""
    if a == b:
        return True
    if not a or not b:
        return False
    plain = lambda r: {**r, "significance": ("Uncertain_significance" if r.get("is_vus") and "Uncertain_significance" in str(r.get("significance"))   # noqa: E731
                                              else r.get("significance"))}
    return plain(a) == plain(b)


def _same_but_for_the_gene(a: dict | None, b: dict | None) -> bool:
    """Whether two table records differ ONLY in the gene they are counted for (ledger E-415; the coordinator's ruling (c) of 26 November 2026). ClinVar did not change its mind about such a record: the
    program now reads the site differently (E-409 puts a variant on the gene its transcript names say), so a reanalysis must call it ENGINE_CHANGE, not CLINVAR_RECLASSIFIED news. `_same_record` still
    treats a different gene as a different record (the weekly sweep's own check pins that)."""
    if not a or not b or a.get("gene") == b.get("gene"):
        return False
    return _same_record({**a, "gene": None}, {**b, "gene": None})


# ── snapshot ──────────────────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _engine_commit() -> str:
    root = Path(__file__).resolve().parent.parent
    if not (root / ".git").exists():
        # an installed copy: no repository of its own, so the commit it was built from (core/build_stamp.py)
        from core.build_stamp import code_commit
        sha, dirty = code_commit()
        return sha + ("-dirty" if dirty else "")
    try:
        sha = subprocess.run(["git", "-C", str(root), "rev-parse", "--short=12", "HEAD"], capture_output=True, text=True,
                             timeout=5).stdout.strip() or "unknown"
        # uncommitted engine code is a different engine: mark it, so a diff never calls two different programs "the same engine"
        dirty = subprocess.run(["git", "-C", str(root), "status", "--porcelain", "--untracked-files=no", "--", "*.py"],
                               capture_output=True, text=True, timeout=5).stdout.strip()
        return sha + ("-dirty" if dirty else "")
    except (OSError, subprocess.SubprocessError, UnicodeDecodeError):
        return "unknown"


def _release(build: str, directory=None) -> dict:
    from risk.clinical_variants import CLINVAR_DIR
    meta = Path(directory or CLINVAR_DIR) / f"clinvar_plp_{build}.meta.json"
    try:
        m = json.loads(meta.read_text())
    except (OSError, ValueError):
        return {"build": build, "source_last_modified": None, "distilled": None, "tag": None}
    return {"build": build, "source_last_modified": m.get("source_last_modified"), "distilled": m.get("distilled"),
            "rows": m.get("rows"), "tag": release_tag(m.get("source_last_modified"))}


def release_tag(source_last_modified) -> str | None:
    """A sortable tag for a ClinVar release from the server's Last-Modified header, e.g. 'Mon, 12 Oct 2026 22:23:38 GMT' -> '20261012'."""
    if not source_last_modified:
        return None
    for fmt in ("%a, %d %b %Y %H:%M:%S %Z", "%Y-%m-%dT%H:%M:%S"):
        try:
            return _dt.datetime.strptime(source_last_modified, fmt).strftime("%Y%m%d")
        except ValueError:
            continue
    return None


def _key(f: dict) -> str:
    """The ClinVar table's own normalized key (risk.clinical_variants.norm_key), so an indel in a snapshot and in an archived table agree."""
    from risk.clinical_variants import norm_key
    c, p, r, a = norm_key(str(f["chrom"]), int(f["pos"]), str(f["ref"]), str(f["alt"]))
    return f"{c}:{p}:{r}:{a}"


def snapshot(cvr: Mapping[str, Any], build: str, input_hash: str | None) -> dict:
    """Everything a later run needs to say what changed and why, and nothing more: classified matches (pathogenic, uncertain in ACMG
    genes, and zero-star records), never the genome."""
    matches = {}
    for kind, items in (("pathogenic", cvr.get("findings") or []), ("uncertain_acmg", cvr.get("vus_in_acmg") or []),
                        ("zero_star", cvr.get("zero_star_noted") or []),
                        ("watch_uncertain", [h for h in (cvr.get("watchlist") or {}).get("items") or [] if h["kind"] == "U"]),
                        ("watch_conflicting", [h for h in (cvr.get("watchlist") or {}).get("items") or [] if h["kind"] == "C"])):
        for f in items:
            matches[_key(f)] = {"kind": kind, "gene": f.get("gene"), "stars": f.get("stars"),
                                "significance": f.get("significance") or _KIND_TEXT.get(f.get("kind")),
                                "condition": f.get("condition"), "zygosity": f.get("zygosity"), "category": f.get("category")}
    return {"schema": SCHEMA, "generated": _dt.datetime.now().isoformat(timespec="seconds"), "clinvar": _release(build),
            "engine_commit": _engine_commit(), "input_hash": input_hash, "matches": matches, "gene_status": gene_status(cvr),
            "smn": smn_statement(cvr)}


# ── the ClinVar archive ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
def archive_dir() -> Path:
    from risk.clinical_variants import CLINVAR_DIR
    return CLINVAR_DIR / "archive"


def archive_table(build: str, log=print, directory=None) -> Path | None:
    """Copy the current distilled table and its sidecar to archive/, named by release, before the weekly refresh overwrites them. Keeps
    the newest ARCHIVE_KEEP releases per build. `directory` is the ClinVar folder being refreshed (setup passes its own); it defaults
    to the live one, and the archive always sits inside the folder that is archived, so a refresh in one folder never writes to another."""
    from risk.clinical_variants import CLINVAR_DIR
    CLINVAR_DIR = Path(directory or CLINVAR_DIR)
    src = CLINVAR_DIR / f"clinvar_plp_{build}.tsv.gz"
    meta = CLINVAR_DIR / f"clinvar_plp_{build}.meta.json"
    if not src.exists() or not meta.exists():
        return None
    tag = _release(build, CLINVAR_DIR).get("tag")
    if not tag:
        return None
    d = CLINVAR_DIR / "archive"
    d.mkdir(parents=True, exist_ok=True)
    dst = d / f"clinvar_plp_{build}_{tag}.tsv.gz"
    if not dst.exists():
        shutil.copy2(src, dst)
        shutil.copy2(meta, d / f"clinvar_plp_{build}_{tag}.meta.json")
        if log:
            log(f"  {build}: archived ClinVar release {tag} for reanalysis")
    watch = CLINVAR_DIR / f"clinvar_watch_{build}.tsv.gz"
    wdst = d / f"clinvar_watch_{build}_{tag}.tsv.gz"
    if watch.exists() and not wdst.exists():
        shutil.copy2(watch, wdst)
    for pattern, keep in ((f"clinvar_plp_{build}_*.tsv.gz", ARCHIVE_KEEP), (f"clinvar_watch_{build}_*.tsv.gz", WATCH_ARCHIVE_KEEP)):
        kept = sorted(d.glob(pattern))
        for old in kept[:-keep]:
            old.unlink(missing_ok=True)
            (d / old.name.replace(".tsv.gz", ".meta.json")).unlink(missing_ok=True)
    return dst


def _lookup(paths, keys: set[str], *, detail: bool = False) -> dict[str, dict]:
    """The record of each key in a release: its main table first, then its watch table, because a variant reclassified between
    uncertain and pathogenic MOVES between the two files from one release to the next.

    `detail=True` (risk/reanalysis.py) also returns which table answered and the main table's condition text, which re-labeling needs
    and `diff` must not see: `diff` compares these dicts with ==, so a condition reworded with no change in classification would read
    as a ClinVar change."""
    out: dict[str, dict] = {}
    if not keys:
        return out
    for path in ([paths] if isinstance(paths, Path) else (paths or [])):
        if path is None or not Path(path).exists():
            continue
        with gzip.open(path, "rt") as f:
            header = (next(f, "") or "").rstrip("\n").split("\t")
            watch = len(header) > 4 and header[4] == "kind"
            for line in f:
                p = line.rstrip("\n").split("\t")
                if len(p) < 7:
                    continue
                k = f"{p[0]}:{p[1]}:{p[2]}:{p[3]}"
                if k in keys and k not in out:
                    if watch:
                        out[k] = {"significance": _KIND_TEXT.get(p[4]), "stars": _int(p[5]), "gene": p[6], "is_vus": True}
                        if detail:
                            out[k].update(table="watch", kind=p[4], condition=None)
                    elif len(p) >= 10:
                        out[k] = {"significance": p[4], "stars": _int(p[5]), "gene": p[6], "is_vus": p[9] == "1"}
                        if detail:
                            out[k].update(table="main", condition=p[7])
    return out


def table_for(build: str, tag: str | None) -> Path | None:
    """The distilled main table of a release: the live table if it is that release, else its archived copy, else None."""
    from risk.clinical_variants import CLINVAR_DIR
    if not tag:
        return None
    if _release(build).get("tag") == tag:
        return CLINVAR_DIR / f"clinvar_plp_{build}.tsv.gz"
    p = archive_dir() / f"clinvar_plp_{build}_{tag}.tsv.gz"
    return p if p.exists() else None


def watch_table_for(build: str, tag: str | None) -> Path | None:
    """The watch table of a release (live if current, else archived), or None when that release has none."""
    from risk.clinical_variants import CLINVAR_DIR
    if not tag:
        return None
    if _release(build).get("tag") == tag:
        p = CLINVAR_DIR / f"clinvar_watch_{build}.tsv.gz"
    else:
        p = archive_dir() / f"clinvar_watch_{build}_{tag}.tsv.gz"
    return p if p.exists() else None


# ── the attributed diff ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
_RANK = {"pathogenic": 2, "uncertain_acmg": 1, "watch_uncertain": 1, "watch_conflicting": 1, "zero_star": 0}


def _direction(a: dict | None, b: dict | None) -> str:
    if a is None:
        return "NEW_MATCH"
    if b is None:
        return "NO_LONGER_MATCHED"
    ra, rb = _RANK.get(a["kind"], 0), _RANK.get(b["kind"], 0)
    if rb > ra:
        return "UPGRADED"
    if rb < ra:
        return "DOWNGRADED"
    if a["kind"] != b["kind"]:
        return "RECLASSIFIED_SAME_TIER"          # e.g. uncertain -> conflicting
    if (a.get("stars") or 0) != (b.get("stars") or 0):
        return "REVIEW_STARS_CHANGED"
    return "SIGNIFICANCE_TEXT_CHANGED"


def _watch_table_missing(a: dict | None, b: dict | None, old_w, new_w) -> bool:
    """Whether a record this change depends on lives in a watch table that is not on disk. Archives made before 2026-11-23 kept watch
    tables for fewer releases than main tables, and a run made before the watch table existed has none, so the main table can answer
    while the watch table cannot; read alone, the main
    table returns None for a watch-table record, which would label an uncertain variant now pathogenic CLINVAR_NEW_RECORD, and an
    uncertain variant now benign ENGINE_CHANGE (both sides None). A side needs its watch table when its own entry came from one, or
    when it has no entry and the other side's did."""
    wa = a is not None and str(a.get("kind") or "").startswith("watch_")
    wb = b is not None and str(b.get("kind") or "").startswith("watch_")
    return bool(((wa or (a is None and wb)) and old_w is None) or ((wb or (b is None and wa)) and new_w is None))


def diff(prev: dict, curr: dict) -> dict:
    """Attributed changes between two variant-watch snapshots (see the module docstring for the labels)."""
    pm, cm = prev.get("matches") or {}, curr.get("matches") or {}
    changed = sorted(k for k in set(pm) | set(cm)
                     if pm.get(k, {}).get("kind") != cm.get(k, {}).get("kind")
                     or pm.get(k, {}).get("stars") != cm.get(k, {}).get("stars")
                     or pm.get(k, {}).get("significance") != cm.get(k, {}).get("significance"))
    pr, cr = prev.get("clinvar") or {}, curr.get("clinvar") or {}
    same_input = prev.get("input_hash") == curr.get("input_hash") and prev.get("input_hash") not in (None, "n/a")
    same_release = pr.get("tag") is not None and pr.get("tag") == cr.get("tag")
    build = cr.get("build") or pr.get("build") or "grch38"
    old_t, new_t = table_for(build, pr.get("tag")), table_for(build, cr.get("tag"))
    old_w, new_w = watch_table_for(build, pr.get("tag")), watch_table_for(build, cr.get("tag"))
    keys = set(changed)
    old_rec = _lookup([old_t, old_w], keys) if (old_t and not same_release) else {}
    new_rec = _lookup([new_t, new_w], keys) if (new_t and not same_release) else {}
    rows = []
    for k in changed:
        a, b = pm.get(k), cm.get(k)
        if not same_input:
            cause = "INPUT_CHANGE"
        elif same_release:
            cause = "ENGINE_CHANGE"
        elif old_t is None or new_t is None or _watch_table_missing(a, b, old_w, new_w):
            cause = "UNATTRIBUTED"
        else:
            ro, rn = old_rec.get(k), new_rec.get(k)
            if _same_record(ro, rn) or _same_but_for_the_gene(ro, rn):
                cause = "ENGINE_CHANGE"
            elif ro is None:
                cause = "CLINVAR_NEW_RECORD"
            elif rn is None:
                cause = "CLINVAR_DROPPED"
            else:
                cause = "CLINVAR_RECLASSIFIED"
        g = (b or a or {}).get("gene")
        rows.append({"variant": k, "gene": g, "cause": cause, "direction": _direction(a, b),
                     "from": None if a is None else {x: a.get(x) for x in ("kind", "significance", "stars")},
                     "to": None if b is None else {x: b.get(x) for x in ("kind", "significance", "stars")}})
    gs_prev = {r["gene"]: r["state"] for r in prev.get("gene_status") or []}
    gs_curr = {r["gene"]: r["state"] for r in curr.get("gene_status") or []}
    gene_changes = [{"gene": g, "from": gs_prev.get(g), "to": gs_curr.get(g)} for g in sorted(set(gs_prev) | set(gs_curr))
                    if gs_prev.get(g) != gs_curr.get(g)]
    return {"schema": SCHEMA, "prev": {"generated": prev.get("generated"), "clinvar": pr.get("tag"), "engine": prev.get("engine_commit")},
            "curr": {"generated": curr.get("generated"), "clinvar": cr.get("tag"), "engine": curr.get("engine_commit")},
            "same_input": same_input, "same_release": same_release,
            "archived_tables": {"prev": None if old_t is None else old_t.name, "curr": None if new_t is None else new_t.name},
            "changes": rows, "news": [r for r in rows if r["cause"].startswith("CLINVAR_")], "gene_status_changes": gene_changes}


def render_text(d: dict) -> str:
    out = [f"Variant watch: ClinVar {d['prev']['clinvar']} -> {d['curr']['clinvar']}, engine {d['prev']['engine']} -> {d['curr']['engine']}"]
    if not d["changes"]:
        out.append("  No classified variant you carry changed.")
    for r in d["changes"]:
        fr = "-" if r["from"] is None else f"{r['from']['significance']} ({r['from']['stars']}*)"
        to = "-" if r["to"] is None else f"{r['to']['significance']} ({r['to']['stars']}*)"
        out.append(f"  [{r['cause']}] {r['gene']} {r['variant']}: {r['direction']}  {fr} -> {to}")
    if d["news"]:
        out.append("  Changes labeled CLINVAR_* are ClinVar's own; confirm any new pathogenic finding in an accredited laboratory, and "
                   "discuss a downgrade before changing anything you did because of it.")
    return "\n".join(out)


if __name__ == "__main__":
    import argparse
    ap = argparse.ArgumentParser(prog="python3 -m risk.variant_watch",
                                 description="Diff two variant_watch.json snapshots and say which changes are ClinVar's own.")
    ap.add_argument("previous")
    ap.add_argument("current")
    ap.add_argument("--json", action="store_true", help="print the diff as JSON")
    a = ap.parse_args()
    res = diff(json.loads(Path(a.previous).read_text()), json.loads(Path(a.current).read_text()))
    print(json.dumps(res, indent=2) if a.json else render_text(res))
