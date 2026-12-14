# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The optional archaic-segment table (Sprime calls, Browning et al. 2018) and a person's alleles at it. Population-history information only.

Layer: ancestry. The table is an optional pack: `python setup.py --archaic` builds `reference/archaic/sprime_grch37.npz` from the published Sprime results
(`tools/builders/build_sprime_archaic.py`; CC BY 4.0, GRCh37 coordinates, 1000 Genomes populations and Papuans). WITHOUT THE FILE NOTHING HERE ANSWERS: `analyze` returns None,
`ancestry/deep.py` adds no key to its result and the report is what it was, byte for byte. Everything runs on this machine; nothing is downloaded or sent at analysis time.

WHAT IT COUNTS. The table lists variants that the Sprime method called as putatively introgressed (from Neanderthals, Denisovans or both; the method does not say which) in at
least one of twenty reference populations, with the introgressed allele of each site. For a person it reports the number of those alleles the file carries at the sites it reads,
and, per region (the union of the called segments), how many of the sites read carry one. A SITE THE FILE DOES NOT READ IS UNREAD, never zero: the count is over the sites read, which
is reported beside it. This is a descriptive tally, not an ancestry percentage, a ranking of populations, a trait or a health result, and it is not comparable between files that read
different numbers of sites.

WHICH SEQUENCED ARCHAIC GENOME SHARES THEM. The dataset compares each called allele with two sequenced archaic genomes (its NMATCH and DMATCH columns): "match" when the Altai
Neanderthal (or the Altai Denisovan) genome carries that allele at the site, "mismatch" when it does not, "notcomp" when that genome is filtered there for quality. A table of format 2
(`tools/builders/build_sprime_archaic.py`) keeps both, and the count above is split by them (`MATCH_GROUPS`): the Neanderthal genome only (match, mismatch), the Denisovan genome only
(mismatch, match), both (match, match), neither (mismatch, mismatch), and not comparable, where at least one of the two genomes has no "match" or "mismatch" (notcomp, no value, or
files that disagree). A split is made only where both genomes were compared, so a "match" beside a "notcomp" is not comparable, not "only". The groups add up to the count. A match is
a shared allele at one site, not proof of which archaic population an allele came from. A table of format 1 has no match codes: it is still read, and the result says that rebuilding
it adds the split.

THE BUILD. The table is GRCh37 only. A file of another build, or one whose build is not known, is not read and the result says so; no coordinate is moved to another build (that would
need a liftover chain, whose license terms are an open question in `docs/USE-RIGHTS.md`, B10).

READING A PERSON. A genotype frame (a chip, or a whole-genome file read to its rows) is matched on chromosome and position, with `ancestry/pc_panel.dosage_from_frame` (a file on the
other strand is recognized; the table holds no A/T or C/G site, so that is never a guess). When the frame holds almost none of the table's sites (a whole-genome file read to the curated rsIDs),
the run's own indexed callset is asked through the evidence layer (`ancestry/pc_callset.py`); a variants-only callset, which cannot tell homozygous reference from not covered, is not
read. A callset is read at a thinned subset of the table (`CALLSET_MAX_SITES`), spread evenly along it, so a whole-genome read stays a matter of seconds.
"""
from __future__ import annotations

import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd

from core.paths import reference_dir

PACK_NAME = "sprime_grch37.npz"
PACK_BUILD = "grch37"
_BASES = np.array(list("ACGT"))
_GRCH37 = ("grch37", "hg19", "b37")
_GRCH38 = ("grch38", "hg38", "b38")

#: the fewest sites a person must be read at for a count to be shown
MIN_SITES_READ = 200
#: a frame that reads fewer sites than this is a whole-genome file reduced to curated rsIDs: the callset is asked instead
FRAME_ENOUGH = 5_000
#: the most table sites a callset is asked about (point lookups are slow on a whole genome); the subset is spread evenly along the table
CALLSET_MAX_SITES = 120_000
#: a region is assessed when at least this many of its sites were read, and shown as "most sites carry" when this share of them carry at least one archaic-matching allele
REGION_MIN_READ = 10
REGION_CARRY_SHARE = 0.75
REGIONS_SHOWN = 10
#: the match groups of the split, in the order the report lists them, from a site's NMATCH and DMATCH codes (the builder's MATCH_CODES: 1 match, 2 mismatch; 0, 3 and 4 are
#: no value, notcomp and files that disagree, all not comparable)
MATCH_GROUPS = ("neanderthal_only", "denisovan_only", "both", "neither", "not_comparable")
_MATCH, _MISMATCH = 1, 2
#: the one line a format-1 table (no match codes) adds under its count
REBUILD_NOTE = ("This table was built before the archaic-genome match columns were read. Rebuilding it (`python setup.py --archaic --archaic-from <the downloaded folder or zip>`) "
                "adds a split of these alleles by whether the Altai Neanderthal and Altai Denisovan genomes carry them.")
NO_COLUMNS_NOTE = ("The files this table was built from have no NMATCH or DMATCH column, so these alleles are not split by whether the Altai Neanderthal and Altai Denisovan "
                   "genomes carry them.")


def default_path() -> Path:
    return reference_dir() / "archaic" / PACK_NAME


@dataclass
class ArchaicPack:
    """The installed table as read from its file."""
    meta: dict[str, Any]
    chrom: np.ndarray
    pos: np.ndarray
    ref: np.ndarray                     # indexes into ACGT
    alt: np.ndarray
    intro: np.ndarray                   # 0: the introgressed allele is REF; 1: it is ALT
    pops: np.ndarray                    # bit mask of the populations that called the site
    score: np.ndarray
    region: np.ndarray                  # region number of each site, -1 for none
    region_chrom: np.ndarray
    region_start: np.ndarray
    region_end: np.ndarray
    region_n: np.ndarray
    region_pops: np.ndarray
    region_score: np.ndarray
    nmatch: np.ndarray | None = None    # per site, the Altai Neanderthal's NMATCH code (1 match, 2 mismatch, 3 notcomp, 0 no value, 4 files disagree); None in a format-1 table
    dmatch: np.ndarray | None = None    # the same for the Altai Denisovan (DMATCH)
    _tables: dict = field(default_factory=dict, repr=False)

    @property
    def n_snps(self) -> int:
        return len(self.chrom)

    def position_table(self, build: str) -> pd.DataFrame:
        """The sites as (chrom, pos, ref, alt, index). Empty for any build but GRCh37: the table is not lifted."""
        if str(build).lower() not in _GRCH37:
            return pd.DataFrame({"chrom": [], "pos": [], "ref": [], "alt": [], "index": []})
        if "t" not in self._tables:
            self._tables["t"] = pd.DataFrame({"chrom": self.chrom.astype(int), "pos": self.pos.astype(int), "ref": _BASES[self.ref], "alt": _BASES[self.alt], "index": np.arange(self.n_snps)})
        return self._tables["t"]


class _View:
    """A thinned view of a pack, in the shape `pc_callset.callset_dosage` reads (`n_snps`, `position_table`)."""

    def __init__(self, pack: ArchaicPack, idx: np.ndarray):
        self.pack, self.idx = pack, idx
        self.n_snps = len(idx)

    def position_table(self, build: str) -> pd.DataFrame:
        t = self.pack.position_table(build).iloc[self.idx].copy()
        t["index"] = np.arange(len(t))
        return t


_CACHE: dict[tuple[str, int], ArchaicPack] = {}


def load(path: Path | None = None) -> ArchaicPack | None:
    """The installed table, or None when there is none (nothing then changes anywhere). Cached per file and modification time."""
    p = Path(path) if path else default_path()
    if not p.exists():
        return None
    key = (str(p), p.stat().st_mtime_ns)
    if key not in _CACHE:
        with np.load(p, allow_pickle=False) as z:
            _CACHE.clear()
            _CACHE[key] = ArchaicPack(meta=json.loads(str(z["meta"])), chrom=z["chrom"], pos=z["pos"], ref=z["ref"], alt=z["alt"], intro=z["intro"], pops=z["pops"], score=z["score"],
                                      region=z["region"], region_chrom=z["region_chrom"], region_start=z["region_start"], region_end=z["region_end"], region_n=z["region_n"],
                                      region_pops=z["region_pops"], region_score=z["region_score"],
                                      nmatch=z["nmatch"] if "nmatch" in z.files else None, dmatch=z["dmatch"] if "dmatch" in z.files else None)     # absent in format 1
    return _CACHE[key]


def _norm_build(value: Any) -> str:
    b = str(value or "").strip().lower()
    return "grch37" if b in _GRCH37 else "grch38" if b in _GRCH38 else ""


def _thin(n: int, limit: int) -> np.ndarray:
    """At most `limit` of `n` positions, spread evenly (the same ones every time)."""
    return np.arange(n) if n <= limit else np.unique(np.linspace(0, n - 1, limit).astype(np.int64))


def archaic_dose(alt_dose: np.ndarray, intro: np.ndarray) -> np.ndarray:
    """Copies of the introgressed allele from copies of ALT: ALT's count where ALT is the introgressed allele, 2 minus it where REF is. NaN stays NaN."""
    return np.where(intro == 1, alt_dose, 2.0 - alt_dose)


def read_dosage(pack: ArchaicPack, snps_df: pd.DataFrame, build: str) -> tuple[np.ndarray, str, str, int]:
    """ALT counts at the table's sites for one person, NaN where unread. Returns (dosage, where it was read from, a reason when nothing could be read, the number of table sites asked about).

    A CHIP or other genotype frame is read at the table's sites directly (a site the chip does not hold is unread). A SEQUENCING frame is never counted from its rows: a variants-only file has a row
    only where the person differs from the reference, and a reference block matches only at its first position, so the tally over its rows would be over the carriers' sites alone. A sequencing
    run is read through its own indexed callset (`ancestry/pc_callset.py`, reference blocks make homozygous reference known) at an evenly spaced subset of the table, or not read."""
    from ancestry import (  # imported here: a run with no table installed never loads them
        pc_callset,
        pc_panel,
    )
    sequencing = _is_sequencing(snps_df)
    n_frame = 0
    if not sequencing:
        dos = pc_panel.dosage_from_frame(pack, snps_df, build)         # type: ignore[arg-type]   # the pack has the panel's `position_table`/`n_snps`
        n_frame = int(np.sum(~np.isnan(dos)))
        if n_frame >= FRAME_ENOUGH or not _callset_available():
            return dos, "genotype file", "", pack.n_snps
    else:
        dos = np.full(pack.n_snps, np.nan)
    reason = ""
    try:
        from core.evidence import active_reader
        reader = active_reader()
        path = getattr(reader, "path", None)
        if reader is not None and path and getattr(reader, "available", False):
            callset_build = pc_callset.callset_build(str(path))
            if callset_build == PACK_BUILD:
                idx = _thin(pack.n_snps, CALLSET_MAX_SITES)
                got = pc_callset.callset_dosage(_View(pack, idx), str(path), PACK_BUILD)       # type: ignore[arg-type]
                if got.usable and (sequencing or got.n_read > n_frame):
                    full = np.full(pack.n_snps, np.nan)
                    full[idx] = got.dosage
                    return full, "sequencing callset", "", len(idx)
                reason = got.reason or "too few of the table's sites could be read from the callset"
            else:
                named = {"grch38": "GRCh38"}.get(callset_build, "a build its header does not name")
                reason = f"the sequencing file is on {named}, not GRCh37, and no coordinates are moved between builds"
    except Exception as exc:        # an addition to a run: its failure is "not read", with the reason, never a crash
        reason = f"the callset could not be read ({type(exc).__name__})"
    if sequencing:
        return (dos, "genotype file", (reason + "; " if reason else "") + "a sequencing file read only to its rows cannot tell homozygous reference from not covered", pack.n_snps)
    return dos, "genotype file", reason, pack.n_snps


def _callset_available() -> bool:
    """Whether the run has an indexed callset to ask (the evidence layer's active reader)."""
    try:
        from core.evidence import active_reader
        reader = active_reader()
        return reader is not None and bool(getattr(reader, "path", None)) and bool(getattr(reader, "available", False))
    except (ImportError, AttributeError, TypeError):       # no evidence layer, or a reader of another shape: no callset to ask
        return False


def _is_sequencing(snps_df: pd.DataFrame) -> bool:
    """True for a frame made from a sequencing callset (stamped `wgs`, or flagged variants-only); a chip's absent sites are simply not on the chip."""
    from core import assay
    attrs = getattr(snps_df, "attrs", None) or {}
    return assay.assay_of(snps_df) == assay.WGS or bool(attrs.get("variant_only_callset"))


def analyze(snps_df: pd.DataFrame, build: Any = None, path: Path | None = None) -> dict | None:
    """The person's archaic-matching alleles at the installed table, or None when no table is installed (the caller then adds nothing)."""
    p = Path(path) if path else default_path()
    if not p.exists():
        return None
    try:
        pack = load(p)
    except Exception as exc:        # a damaged file is reported, not allowed to take the deep-ancestry section with it
        return {"available": False, "pack_installed": True,
                "reason": f"The installed archaic-segment table could not be read ({type(exc).__name__}); rebuild it with `python setup.py --archaic`."}
    if pack is None:
        return None
    b = _norm_build(build) or _norm_build((getattr(snps_df, "attrs", None) or {}).get("build"))
    base = {"pack_installed": True, "build": b or "unknown", "citation": pack.meta.get("citation", ""), "attribution": pack.meta.get("attribution", "")}
    if b != PACK_BUILD:
        what = "is on GRCh38" if b == "grch38" else "is on a genome build that could not be determined"
        return {"available": False, **base, "reason": f"The installed archaic-segment table is on GRCh37 only and this file {what}, so it was not read. No coordinates are moved between builds."}
    dosage, where, why, asked = read_dosage(pack, snps_df, b)
    read = ~np.isnan(dosage)
    n_read = int(read.sum())
    if n_read < MIN_SITES_READ:
        return {"available": False, **base, "n_sites_in_table": pack.n_snps, "n_sites_read": n_read,
                "reason": ("Too few of the table's sites could be read in this file (" + f"{n_read:,} of {pack.n_snps:,}" + ") for a count to mean anything."
                           + (f" {why[:1].upper()}{why[1:]}{'' if why.endswith('.') else '.'}" if why else ""))}
    d = np.where(read, archaic_dose(dosage, pack.intro), 0.0)
    total = int(d.sum())
    carrying = int((d >= 1).sum())
    homozygous = int((d >= 2).sum())
    regs = _regions(pack, d, read)
    return {
        "available": True, **base,
        "read_from": where,
        "n_sites_in_table": pack.n_snps, "n_sites_asked": asked, "n_sites_read": n_read,
        "n_archaic_alleles": total, "n_sites_carrying": carrying, "n_sites_homozygous": homozygous,
        "share_of_alleles": round(total / (2.0 * n_read), 4),
        "n_regions_in_table": len(pack.region_start), "n_regions_assessed": regs["assessed"], "n_regions_most_sites_carry": regs["carried"],
        "regions": regs["top"],
        "region_rule": {"min_sites_read": REGION_MIN_READ, "min_share_carrying": REGION_CARRY_SHARE, "shown": REGIONS_SHOWN},
        "n_populations_in_table": len(pack.meta.get("populations", [])),
        "built": pack.meta.get("built", ""),
        "genome_match": _genome_match(pack, d, read),
    }


def match_group(nmatch: np.ndarray, dmatch: np.ndarray) -> np.ndarray:
    """Each site's group, an index into MATCH_GROUPS, from its NMATCH and DMATCH codes. Only a site where both genomes were compared ("match" or "mismatch" for each) is split;
    every other site is not comparable."""
    n, d = np.asarray(nmatch), np.asarray(dmatch)
    group = np.full(len(n), MATCH_GROUPS.index("not_comparable"), dtype=np.int8)
    for name, (nc, dc) in (("neanderthal_only", (_MATCH, _MISMATCH)), ("denisovan_only", (_MISMATCH, _MATCH)), ("both", (_MATCH, _MATCH)), ("neither", (_MISMATCH, _MISMATCH))):
        group[(n == nc) & (d == dc)] = MATCH_GROUPS.index(name)
    return group


def _genome_match(pack: ArchaicPack, d: np.ndarray, read: np.ndarray) -> dict:
    """The person's archaic-matching alleles split by which sequenced archaic genome carries them, over the same sites read as the count (the groups add up to it); or, for a table
    that has no match codes, the reason, which the report shows as one line."""
    if pack.nmatch is None or pack.dmatch is None:
        return {"available": False, "reason": REBUILD_NOTE}
    with_column = (pack.meta.get("match") or {}).get("tables_with_column") or {}
    if not (with_column.get("NMATCH") and with_column.get("DMATCH")):
        return {"available": False, "reason": NO_COLUMNS_NOTE}
    g = match_group(pack.nmatch, pack.dmatch)[read]
    dose = d[read]
    k = len(MATCH_GROUPS)
    alleles = np.bincount(g, weights=dose, minlength=k)
    sites = np.bincount(g, minlength=k)
    carrying = np.bincount(g, weights=(dose >= 1).astype(float), minlength=k)
    return {"available": True, "archaic_genomes": {"NMATCH": "Altai Neanderthal", "DMATCH": "Altai Denisovan"}, "n_sites_read": int(read.sum()),
            "groups": {name: {"n_archaic_alleles": int(np.rint(alleles[i])), "n_sites_carrying": int(np.rint(carrying[i])), "n_sites_read": int(sites[i])}
                       for i, name in enumerate(MATCH_GROUPS)}}


def _regions(pack: ArchaicPack, d: np.ndarray, read: np.ndarray) -> dict:
    """Per region: sites read, sites carrying at least one archaic-matching allele, and the alleles carried."""
    n_regions = len(pack.region_start)
    inside = (pack.region >= 0) & read
    reg = pack.region[inside]
    n_read = np.bincount(reg, minlength=n_regions)
    n_carry = np.bincount(reg, weights=(d[inside] >= 1).astype(float), minlength=n_regions)
    n_allele = np.bincount(reg, weights=d[inside], minlength=n_regions)
    assessed = n_read >= REGION_MIN_READ
    share = np.divide(n_carry, n_read, out=np.zeros(n_regions), where=n_read > 0)
    carried = assessed & (share >= REGION_CARRY_SHARE)
    order = np.flatnonzero(carried)
    order = order[np.lexsort((pack.region_start[order], pack.region_chrom[order], -n_allele[order]))][:REGIONS_SHOWN]
    top = [{"chrom": int(pack.region_chrom[i]), "start": int(pack.region_start[i]), "end": int(pack.region_end[i]), "n_sites_in_table": int(pack.region_n[i]),
            "n_sites_read": int(n_read[i]), "n_sites_carrying": int(n_carry[i]), "n_archaic_alleles": int(n_allele[i]),
            "n_populations_called": int(bin(int(pack.region_pops[i])).count("1"))} for i in order]
    return {"assessed": int(assessed.sum()), "carried": int(carried.sum()), "top": top}
