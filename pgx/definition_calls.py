# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Named diplotypes for the PGx card genes from CPIC's own allele definitions, read at every defining position (lane B (2), 2026-12-04, ledger E-820 onward).

THE DEFECT (E-733, Lane E's fair comparison on 148 public GeT-RM genomes). The card genes are scored from a short list of rsIDs (`pgx/core.py`), so a carrier of an allele whose
defining site is not on that list reads as if the allele were absent: CYP3A5 *6 and *7 carriers read as non-expressors, and the card names no diplotype for several genes at all.

WHAT THIS DOES. `data/pgx_definitions/allele_definitions.json` (CC0, `tools/builders/build_pgx_allele_definitions.py`) lists every named allele CPIC defines and the variants that
define it. Each defining position is read from the callset (`core.evidence.EvidenceReader`) or, without one, from an explicit genotype row (single-base sites only). The allele pairs
that reproduce the genome's letters at every read position are the possible diplotypes, exactly as `pgx/drug_phenotypes.py` finds them; a pair is named when it is the only one,
and every pair is listed when there are several. An allele with a defining position this input did not read is named in `alleles_not_read` beside the call, never dropped silently.

SITES THAT ARE NOT ONE BASE. CPIC writes an insertion, a deletion or a repeat count relative to its reference allele's own text at that position ("A" and "AA", "del" and
"insCGGG", "TA(7)" and "TA(8)"), and a variant caller writes the same change anchored where it likes. Both are turned into the local GRCh38 sequence they produce (the
builder stores a window of GRCh38 around each such site), and the genome's two local sequences are compared with CPIC's. A site the reader cannot resolve into two sequences
(an unphased pair of records inside the window, a record running past it) is not read, and the alleles that need it are listed as not read.

Only the call changes. No recommendation text lives here: the card's drug rows read the phenotype as before.
"""
from __future__ import annotations

import itertools
import json
import logging
import re
from functools import cache, lru_cache
from pathlib import Path
from typing import Any

from core import variants_only as _VO
from core.provenance_labels import ESTIMATED

logger = logging.getLogger(__name__)

_PATH = Path(__file__).resolve().parents[1] / "data" / "pgx_definitions" / "allele_definitions.json"
#: The genes whose card takes its call from these definitions. One gene is added per measured step (the coordinator's order, 2026-12-04).
#: Names CPIC and GeT-RM still use for an allele PharmVar folded into another. NUDT15 *2 (c.415C>T with a GAGTCG repeat change) is documented by PharmVar as *3.002, a suballele of *3: CPIC's
#: current definition of *3 holds the repeat and the SNV, and *2 has no defining site left, so it is read as *3 and is not listed as unread (PharmVar NUDT15 gene page, the "*3.002" note).
FORMER_NAMES: dict[str, dict[str, str]] = {"NUDT15": {"*2": "*3"}}
#: Genes whose card keeps its own phenotype, coverage text and caveats exactly as they are (DPYD's activity score and its stated coverage limit, VKORC1's sensitivity), and only gains the
#: named pair CPIC's definitions give, so the card states a diplotype beside the call it already makes. Nothing the card says now is changed or replaced.
NAME_ONLY: tuple[str, ...] = ("DPYD", "VKORC1")
#: Genes whose CPIC alleles are single variants, so one chromosome can carry several of them (DPYD: c.85T>C beside c.1627A>G). A candidate chromosome here may be a combination of alleles
#: that touch different positions, named "A + B". More than MAX_COMBINED_ALLELES present at once: no combination is tried (bounded work), and the call says so.
COMBINE_ALLELES: tuple[str, ...] = ("DPYD",)
MAX_COMBINED_ALLELES = 7
#: how the same-phenotype rule reads a gene whose card score adds copies whichever chromosome carries them (DPYD)
PHASE_FREE = "the DPYD activity score does not depend on phase"
ENABLED: tuple[str, ...] = ("CYP3A5", "CYP2C19", "TPMT", "CYP2C9", "NUDT15", "UGT1A1", "SLCO1B1")
_IUPAC = {"R": "AG", "Y": "CT", "S": "CG", "W": "AT", "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}
_REPEAT = re.compile(r"^([ACGT]+)\((\d+)\)$")


_EXTRA_PATH = _PATH.with_name("extra_genes_allele_definitions.json")      # the drug genes the card does not score (lane A, E-842): same schema, own builder


_PUBLISHED_PATH = _PATH.with_name("published_genes_allele_definitions.json")      # drug genes CPIC defines no alleles for, read from their primary papers (lane A, E-846)


@lru_cache(maxsize=1)
def _data() -> dict:
    try:
        main = json.loads(_PATH.read_text())
    except (OSError, ValueError):
        return {}
    genes = dict(main.get("genes") or {})
    for path in (_EXTRA_PATH, _PUBLISHED_PATH):
        try:
            genes.update(json.loads(path.read_text()).get("genes") or {})
        except (OSError, ValueError):
            continue
    return {**main, "genes": genes}


def genes() -> dict:
    return _data().get("genes") or {}


def provenance() -> dict:
    return _data().get("provenance") or {}


def _reference_name(gene: str) -> str:
    return next(n for n, a in genes()[gene]["alleles"].items() if a["reference"])


# ── tokens: what each allele carries at each position ─────────────────────────────────────────────────────────────────────────
def _edit(window: str, off: int, text: str, ref_text: str) -> set[str] | None:
    """The local sequences CPIC's `text` at window offset `off` stands for, given the reference allele's `ref_text` there. None when the text is not understood."""
    if " or " in text:
        out: set[str] = set()
        for part in text.split(" or "):
            got = _edit(window, off, part.strip(), ref_text)
            if got is None:
                return None
            out |= got
        return out
    if text == ref_text:
        return {window}
    m, mr = _REPEAT.match(text), _REPEAT.match(ref_text)
    if m and mr and m.group(1) == mr.group(1):
        unit, n, k = m.group(1), int(m.group(2)), int(mr.group(2))
        if n >= k:
            return {window[:off] + unit * (n - k) + window[off:]}
        cut = len(unit) * (k - n)
        return {window[:off] + window[off + cut:]} if window[off:off + cut] == unit * (k - n) else None
    if text.startswith("del"):
        gone = text[3:] or (ref_text if ref_text not in ("del", "") else "")
        if not gone or window[off:off + len(gone)] != gone:
            return None
        return {window[:off] + window[off + len(gone):]}
    if text.startswith("ins"):
        add = text[3:]
        return {window[:off + 1] + add + window[off + 1:]} if add and set(add) <= set("ACGT") else None
    if set(text) <= set("ACGT"):
        span = len(ref_text) if ref_text and set(ref_text) <= set("ACGT") else 1
        return {window[:off] + text + window[off + span:]}
    return None


@cache
def _tokens(gene: str) -> tuple[dict[int, frozenset], dict[str, dict[int, frozenset]], set[str], dict[int, str]]:
    """(reference token per position, each other allele's tokens at ITS positions, alleles that cannot be read from any input, the kind of each position: 'base' or 'sequence')."""
    g = genes()[gene]
    ref_name = _reference_name(gene)
    ref_text = {s["position"]: s["allele"] for s in g["alleles"][ref_name]["sites"]}
    ref_by_name = {(s["position"], s.get("name")): s["allele"] for s in g["alleles"][ref_name]["sites"]}          # two variants can share one anchor position (CFTR F311L and F311del): each is compared with the reference text written for it
    ref_all: dict[int, set[str]] = {}
    for s in g["alleles"][ref_name]["sites"]:
        ref_all.setdefault(s["position"], set()).add(s["allele"])
    windows = {int(p): w for p, w in (g.get("reference_windows") or {}).items()}
    kind = {p: ("sequence" if p in windows else "base") for a in g["alleles"].values() for p in (s["position"] for s in a["sites"])}
    ref_tok: dict[int, frozenset] = {}
    own: dict[str, dict[int, frozenset]] = {}
    unreadable: set[str] = set()
    for p, k in kind.items():
        base = g["grch38_reference"].get(str(p), "")
        if k == "base":
            ref_tok[p] = frozenset(_IUPAC.get(ref_text.get(p, base), ref_text.get(p, base)))
        else:
            w = windows[p]
            got = set()
            for rt in sorted(ref_all.get(p) or {""}):
                got |= _edit(w["seq"], p - w["start"], rt, rt) or set()
            ref_tok[p] = frozenset(got)
    for name, a in g["alleles"].items():
        if name == ref_name:
            continue
        own[name] = {}
        if not a["sites"]:
            unreadable.add(name)
        for s in a["sites"]:
            p, t = s["position"], s["allele"]
            if kind[p] == "base":
                if len(t) != 1 or t not in "ACGT" + "".join(_IUPAC):
                    unreadable.add(name)
                    continue
                own[name][p] = frozenset(_IUPAC.get(t, t))
            else:
                w = windows[p]
                got = _edit(w["seq"], p - w["start"], t, ref_by_name.get((p, s.get("name")), ref_text.get(p, "")))
                if not got:
                    unreadable.add(name)
                    continue
                own[name][p] = frozenset(got)
    return ref_tok, own, unreadable, kind


# ── reading the genome ─────────────────────────────────────────────────────────────────────────────────────────────────────
def _reader_build(reader: Any) -> str | None:
    """'grch37' or 'grch38' for a reader (a reader that states no assembly is a GRCh38 one), None for any other build or no reader."""
    from core.position_resolver import norm_build
    return norm_build(getattr(reader, "assembly", "grch38")) if reader is not None else None


def _bases_at(reader: Any, chrom: str, pos: int, ref: str, alts: list[str], gene: str | None = None) -> list[str] | None:
    """The genome's letters at one single-base defining position, in the definitions' own plus-strand terms: at the position of the reader's build (`core.position_resolver.cpic_site`: GRCh37 position, hs37d5 base, strand), nothing where a site did not lift."""
    from pgx.drug_phenotypes import _letters_from_reader, _read_site
    if gene is None:
        return _letters_from_reader(reader, chrom, pos, ref, alts)
    return _read_site(reader, gene, pos, ref, ref, alts, set(alts), chrom)


# A variants-only whole-genome VCF writes a record only where this genome differs from the reference, so a defining site with no record is most likely reference. That is an ESTIMATE, not a read:
# nothing in the file (no reference block, no depth) confirms it. It is made only for a sequence-scope input (never an array, an exome, a panel or an excerpt), when the FILE shows genome-wide calling
# (autosomal records on several chromosomes, passing the caller's filter, at usable depth), when the gene's region holds at least a few records, and never where the file has reference blocks (a gVCF's
# absent site is a site it did not cover). The test is the file's, not the gene's variant density: a gene with few variants (CYP3A5, CYP2C9) is no less called for being quiet.
ASSUME_MIN_GENE_RECORDS = 3
ASSUME_FLANK = 20_000
_ASSUME_CACHE: dict[tuple, str | None] = {}
_AUTOSOMES = _VO.AUTOSOMES


def _assumption_blocker(reader: Any, snps_df: Any, gene: str, kind: dict) -> str | None:
    """None when absent defining sites of this gene may be read as reference (a whole-genome variants-only VCF, called genome-wide, with records in this gene's region); else the reason they may not."""
    if gene == "DPYD":
        return "DPYD is never read as reference from an absent record (owner, 2026-12-06: \"Keep not determined\")"
    why = _VO.scope_blocker(snps_df)
    if why:
        return why
    g = genes()[gene]
    if str(g["chrom"]).replace("chr", "") not in _AUTOSOMES:
        return "the gene is not on an autosome"
    why = _VO.file_blocker(reader)
    if why:
        return why
    key = (getattr(reader, "path", id(reader)), gene)
    if key in _ASSUME_CACHE:
        return _ASSUME_CACHE[key]
    win = _gene_window(reader, gene, kind, g["chrom"])
    recs = _records(reader, *win) if win else None
    if recs is None:
        out = "the region could not be read from the file"
    elif any(not [a for a in (r.alts or ()) if not a.startswith("<")] for r in recs):
        out = "the gene's region carries reference blocks, so a site with no record was not covered"
    elif len(recs) < ASSUME_MIN_GENE_RECORDS:
        out = f"only {len(recs)} variant record(s) in this gene's region: it does not look called"
    else:
        out = None
    _ASSUME_CACHE[key] = out
    return out


def _site_in_build(reader: Any, gene: str, p: int, b38: str, alts: list[str], chrom: str) -> tuple | None:
    """A single-base defining site in the reader's build: (chrom, position, reference letter, alternate letters, the build's reference base in the definitions' own terms), or None where it did not lift
    or the build is not GRCh38 or GRCh37. GRCh37 goes to the lifted position (`core.position_resolver.cpic_site`), never the GRCh38 one."""
    from core.position_resolver import cpic_site, from_grch38_letter, norm_build, to_grch38_letters
    b = norm_build(getattr(reader, "assembly", "grch38"))
    if b == "grch38":
        return chrom, p, b38, list(alts), b38
    if b != "grch37":
        return None
    site = cpic_site(gene, p, "grch37")
    if site is None or site.window is not None:
        return None
    base38 = to_grch38_letters(site, site.ref)
    if base38 is None or len(base38) != 1 or base38 not in "ACGT":
        return None
    alts37 = sorted(({b38} | set(alts)) - {base38})
    return site.chrom, site.pos, from_grch38_letter(site, base38), [from_grch38_letter(site, x) for x in alts37], base38


def _absent_site(reader: Any, gene: str, p: int, b38: str, alts: list[str], chrom: str) -> str | None:
    """The build's reference base (in the definitions' terms) when the file has no record and no reference block at this site for any letter asked about, else None."""
    s = _site_in_build(reader, gene, p, b38, alts, chrom)
    if s is None:
        return None
    c, pos, ref, al, base38 = s
    return base38 if all(reader.at(c, pos, ref, a).evidence_source == "absent" for a in al) else None


def _gene_window(reader: Any, gene: str, kind: dict, chrom: str) -> tuple[str, int, int] | None:
    """The gene's defining span, padded, in the reader's build (GRCh37 through the lifted positions); None when the build is unsupported or nothing lifted."""
    from core.position_resolver import cpic_site, norm_build
    b = norm_build(getattr(reader, "assembly", "grch38"))
    if b == "grch38":
        return chrom, max(1, min(kind) - ASSUME_FLANK), max(kind) + ASSUME_FLANK
    if b != "grch37":
        return None
    sites = [x for x in (cpic_site(gene, p, "grch37") for p in kind) if x is not None]
    return (sites[0].chrom, max(1, min(x.pos for x in sites) - ASSUME_FLANK), max(x.pos for x in sites) + ASSUME_FLANK) if sites else None


def _records(reader: Any, chrom: str, start: int, end: int) -> list | None:
    vf = getattr(reader, "_vf", None)
    if vf is None:
        return None
    contig = next((c for c in (chrom, "chr" + chrom) if c in vf.header.contigs), None)
    if contig is None:
        return None
    return list(vf.fetch(contig, start - 1, end))


def _sequences_at(reader: Any, gene: str, pos: int, skip_snv: set[int]) -> list[str] | None:
    """The genome's two local sequences over the window of a sequence-kind position, or None when the callset does not settle them."""
    from core.position_resolver import cpic_site
    g = genes()[gene]
    w = g["reference_windows"][str(pos)]
    start, seq = w["start"], w["seq"]
    end = start + len(seq) - 1
    build = _reader_build(reader)
    if build is None:
        return None
    site = cpic_site(gene, pos, build, g["chrom"])
    if site is None:
        return None                                        # the site (or, on GRCh37, its whole window) did not lift: nothing is read there
    chrom, shift = g["chrom"], 0
    if build == "grch37":
        if site.window is None or site.window[1] != len(seq):
            return None
        chrom, shift = site.chrom, site.window[0] - start      # the window lifted with equal bases on the same strand: every offset in it is the same
    recs = _records(reader, chrom, start + shift, end + shift)
    if recs is None:
        return None
    variant = []
    for r in recs:
        alts = [a for a in (r.alts or ()) if not a.startswith("<")]
        if not alts:
            continue
        smp = r.samples[0]
        gt = smp.get("GT")
        if not gt or any(x is None for x in gt):
            return None
        if all(x == 0 for x in gt):
            continue
        if all(len(r.alleles[x]) == len(r.ref) for x in gt):
            continue                                       # a same-length change (a single base or a block of bases) cannot add, remove or repeat sequence; a defining one is read at its own position
        if r.pos - shift < start or r.pos - shift + len(r.ref) - 1 > end:
            return None
        variant.append((r.pos - shift, r.ref, [r.alleles[x] for x in gt], bool(getattr(smp, "phased", False)), smp.get("PS") if "PS" in smp else None))
    if not variant:
        here = seq[pos - start]
        ev = reader.at(chrom, pos + shift, here, next(x for x in "ACGT" if x != here))
        from core.findings import EvidenceState
        return [seq, seq] if ev.state == EvidenceState.NEGATIVE_WITH_ADEQUATE_EVIDENCE else None
    het = [v for v in variant if len(set(v[2])) > 1]
    if len(het) > 1 and not (all(v[3] for v in het) and len({v[4] for v in het}) == 1):
        return None                                        # two unphased changes in one window: which copy carries which is not known
    haps = []
    for i in (0, 1):
        s, shift = seq, 0
        for p, ref, alleles, _ph, _ps in sorted(variant):
            off = p - start + shift
            if s[off:off + len(ref)] != ref:
                return None
            alt = alleles[i] if i < len(alleles) else alleles[0]
            s = s[:off] + alt + s[off + len(ref):]
            shift += len(alt) - len(ref)
        haps.append(s)
    return haps


# ── per-call confidence ────────────────────────────────────────────────────────────────────────────────────────────────────
# Thresholds are the conventional ones for a germline short-read call (depth 20, genotype quality 30, a het allele fraction between 0.25 and 0.75); they were set before any
# measurement and are printed with the result so a reader can see which one moved a call down.
DEPTH_OK, DEPTH_LOW, GQ_OK, GQ_LOW, AF_LO, AF_HI = 20, 10, 30, 20, 0.25, 0.75


def _confidence(reader: Any, gene: str, observed: dict, kind: dict, n_positions: int, assumed: list | None = None) -> dict:
    """How well this genome's own reads support the letters the call rests on. Evidence quality only: whether the pair is resolved is the diplotype field's job."""
    g = genes()[gene]
    ref_tok, own, _u, _k = _tokens(gene)
    var_at: dict[int, set[str]] = {}
    for toks in own.values():
        for p, t in toks.items():
            if kind[p] == "base":
                var_at.setdefault(p, set()).update(t)
    depths, gqs, bad_filter, skew = [], [], [], []
    from core.position_resolver import cpic_site, from_grch38_letter, to_grch38_letters
    build = _reader_build(reader)
    for p in sorted(observed):
        if p in (assumed or ()):
            continue                       # no record here: read as reference, so there is no depth or quality to measure (said below)
        # the quality of the read is taken where the call was read: the site lifted to the reader's build, never the GRCh38 position on a GRCh37 callset
        site = cpic_site(gene, p, build, g["chrom"]) if build else None
        if site is None:
            continue
        chrom_p, pos_p = (site.chrom or g["chrom"]), site.pos
        if kind[p] != "base":
            rd = reader.region_depth(chrom_p, pos_p, pos_p) if reader is not None and getattr(reader, "available", False) else None
            if rd:
                depths.append((p, rd["mean_depth"]))
            continue
        b38 = g["grch38_reference"].get(str(p), "")
        if build == "grch37":
            b38 = to_grch38_letters(site, site.ref) or ""          # the hs37d5 base, in the definitions' orientation
        alts = sorted((set(ref_tok[p]) | var_at.get(p, set())) - {b38})
        if not b38 or not alts:
            continue
        try:
            ev = reader.at(chrom_p, pos_p, from_grch38_letter(site, b38), from_grch38_letter(site, alts[0]))
        except (ValueError, OSError, KeyError) as exc:
            logger.warning("read quality at %s:%s was not available (%s: %s)", g["chrom"], p, type(exc).__name__, exc)
            continue
        d = ev.min_block_depth if ev.min_block_depth is not None else ev.depth
        if d is not None:
            depths.append((p, d))
        if ev.genotype_quality is not None:
            gqs.append((p, ev.genotype_quality))
        if ev.filter_status not in (None, "PASS", "."):
            bad_filter.append(p)
        real = [a for a in ev.observed_alleles if not a.startswith("<")]
        if ev.zygosity == "het" and len(real) == 1 and ev.allele_depths and len(ev.allele_depths) >= 2 and ev.allele_depths[0] + ev.allele_depths[1] > 0:
            af = ev.allele_depths[1] / (ev.allele_depths[0] + ev.allele_depths[1])       # ref and the one alternate only: a gVCF's <NON_REF> column is not a read of either
            if not AF_LO <= af <= AF_HI:
                skew.append((p, round(af, 2)))
    reasons, tier = [], "High"
    def drop(to: str, why: str) -> None:
        nonlocal tier
        reasons.append(why)
        if {"High": 2, "Moderate": 1, "Low": 0}[to] < {"High": 2, "Moderate": 1, "Low": 0}[tier]:
            tier = to
    if depths:
        lo = min(d for _p, d in depths)
        if lo < DEPTH_LOW:
            drop("Low", f"depth {lo:g} at the thinnest defining position (below {DEPTH_LOW})")
        elif lo < DEPTH_OK:
            drop("Moderate", f"depth {lo:g} at the thinnest defining position (below {DEPTH_OK})")
    elif not assumed:
        drop("Moderate", "no read depth is recorded at the defining positions")
    if gqs:
        lo = min(q for _p, q in gqs)
        if lo < GQ_LOW:
            drop("Low", f"genotype quality {lo} at the weakest position (below {GQ_LOW})")
        elif lo < GQ_OK:
            drop("Moderate", f"genotype quality {lo} at the weakest position (below {GQ_OK})")
    if bad_filter:
        drop("Low", f"{len(bad_filter)} position(s) failed the caller's filter")
    if skew:
        drop("Moderate", f"heterozygous allele fraction outside {AF_LO}-{AF_HI} at {len(skew)} position(s): " + ", ".join(f"{p} ({f})" for p, f in skew))
    if len(observed) < n_positions:
        drop("Moderate", f"{n_positions - len(observed)} of {n_positions} defining positions were not read")
    if assumed:
        drop("Moderate", f"{len(assumed)} defining position(s) have no variant record and are read as reference (estimated, not confirmed by reference-block depth)")
    return {"tier": tier, "reasons": reasons or ["every defining position read at depth 20 or more, genotype quality 30 or more, passing the filter, with balanced heterozygous reads"],
            "min_depth": min((d for _p, d in depths), default=None), "min_genotype_quality": min((q for _p, q in gqs), default=None),
            "positions_read": len(observed), "positions": n_positions}


# ── read-backed phasing ────────────────────────────────────────────────────────────────────────────────────────────────────
def _phased_sites(reader: Any, gene: str, observed: dict, kind: dict) -> dict[int, dict[int, tuple[str, str]]]:
    """{phase set: {position: (letter on copy 1, letter on copy 2)}} for heterozygous single-base sites the caller wrote phased WITH a phase-set tag. A phased genotype with no
    tag, an unphased one and a site outside a block say nothing about the copies and are left out: nothing is carried across blocks or inferred from unphased genotypes."""
    g = genes()[gene]
    groups: dict[int, dict[int, tuple[str, str]]] = {}
    for p, letters in observed.items():
        if kind.get(p) != "base" or len(set(letters)) < 2:
            continue
        recs = _records(reader, g["chrom"], p, p)
        for r in recs or []:
            if r.pos != p or not r.samples:
                continue
            smp = r.samples[0]
            gt = smp.get("GT")
            ps = smp.get("PS") if "PS" in smp else None
            if not gt or len(gt) != 2 or any(x is None for x in gt) or not getattr(smp, "phased", False) or ps in (None, 0, ".") or gt[0] == gt[1]:
                continue
            a, b = r.alleles[gt[0]], r.alleles[gt[1]]
            if len(a) == 1 and len(b) == 1:
                groups.setdefault(int(ps), {})[p] = (a, b)
    return {k: v for k, v in groups.items() if len(v) >= 2}


# Read-backed phasing from the alignment (`core/read_phasing.py`): two heterozygous defining sites are linked only when fragments that span BOTH carry them (mapping quality 20, base
# quality 20, at least 3 informative fragments, at most 10% discordant, odds 100 to 1). Sites farther apart than a short fragment spans, indels, and anything the reads do not settle
# stay unlinked: candidates listed. Inference is within this one sample and nothing comes from frequency, from other people or from the genotypes alone.
_ALIGNMENT: dict[str, str | None] = {"path": None, "reference": None}
MAX_HET_SITES = 8                       # more heterozygous defining sites than this: pairwise phasing is not attempted (bounded read cost)


def set_alignment(path: str | None, reference: str | None = None) -> None:
    _ALIGNMENT.update(path=path, reference=reference)


# The program's ancestry call (1000 Genomes superpopulation), read only when a gene's own evidence leaves several pairs and the most likely one is named from published frequencies (`pgx/pair_estimate.py`).
_ANCESTRY: dict = {"set": False, "superpopulation": None, "cache": {}}


def set_ancestry(superpopulation: str | None) -> None:
    """The ancestry call to use for the frequency estimate: a 1000 Genomes superpopulation (EUR, AFR, EAS, SAS, AMR), or None for 'no ancestry call' (the average over CPIC's groups). Without a call to this, the
    ancestry is worked out once from the genome table when a gene needs it."""
    _ANCESTRY.update(set=True, superpopulation=superpopulation)


def _superpopulation(snps_df: Any) -> str | None:
    if _ANCESTRY["set"]:
        return _ANCESTRY["superpopulation"]
    if snps_df is None:
        return None
    key = id(snps_df)
    if key not in _ANCESTRY["cache"]:
        try:
            from ancestry.pca import analyze_ancestry
            r = analyze_ancestry(snps_df)
            ok = r.get("available") and r.get("primary_population") and not r.get("ancestry_call_suppressed") and not r.get("ambiguous")
            _ANCESTRY["cache"][key] = r["primary_population"] if ok else None      # an ambiguous or suppressed call is no call
        except Exception as exc:                               # a frequency estimate never stops a card: no ancestry call, global frequencies
            logger.warning("ancestry for the pair estimate was not worked out (%s: %s)", type(exc).__name__, exc)
            _ANCESTRY["cache"][key] = None
    return _ANCESTRY["cache"][key]


def _read_phased_sites(gene: str, observed: dict, kind: dict) -> tuple[dict[int, dict[int, tuple[str, str]]], dict]:
    """{component: {position: (letter on copy 1, letter on copy 2)}} for het single-base sites linked by spanning fragments, and a count of the pairs tried and linked."""
    path = _ALIGNMENT["path"]
    if not path:
        return {}, {}
    from core import read_phasing as RP
    from core.position_resolver import cpic_site, from_grch38_letter
    from core.read_build import bam_build
    g = genes()[gene]
    het = {p: sorted(set(v)) for p, v in observed.items() if kind.get(p) == "base" and len(set(v)) == 2 and all(len(x) == 1 for x in v)}
    # the alignment's own build decides where each site is: GRCh38 as written, GRCh37 lifted (a site that did not lift is left out), any other build not phased at all
    build = bam_build(path, _ALIGNMENT["reference"])
    where: dict[int, tuple[str, int, object]] = {}
    for p in het:
        site = cpic_site(gene, p, build, g["chrom"])
        if site is not None:
            where[p] = (site.chrom or g["chrom"], site.pos, site)
    het = {p: v for p, v in het.items() if p in where}
    sites = sorted(het)
    stats = {"pairs_tried": 0, "pairs_linked": 0}
    if len(sites) < 2 or len(sites) > MAX_HET_SITES:
        return {}, stats
    edges: dict[int, list[tuple[int, int]]] = {p: [] for p in sites}       # +1 = same-label letters on one copy (cis), -1 = opposite (trans)
    for i, p in enumerate(sites):
        for q in sites[i + 1:]:
            if q - p > RP.MAX_DISTANCE_BP:
                continue
            stats["pairs_tried"] += 1
            sp, sq = where[p], where[q]
            call = RP.phase_pair(path, RP.Site(sp[0], sp[1], from_grch38_letter(sp[2], het[p][0]), from_grch38_letter(sp[2], het[p][1])),
                                 RP.Site(sq[0], sq[1], from_grch38_letter(sq[2], het[q][0]), from_grch38_letter(sq[2], het[q][1])), reference=_ALIGNMENT["reference"])
            if call.known:
                stats["pairs_linked"] += 1
                stats["fragments_min"] = min(stats.get("fragments_min", call.n_fragments), call.n_fragments)      # the weakest link: the N of "Phased from your reads (N fragments)"
                sign = 1 if call.status == RP.CIS else -1
                edges[p].append((q, sign))
                edges[q].append((p, sign))
    groups: dict[int, dict[int, tuple[str, str]]] = {}
    seen: set[int] = set()
    for start in sites:
        if start in seen or not edges[start]:
            continue
        side = {start: 1}
        stack, bad = [start], False
        while stack and not bad:
            u = stack.pop()
            for v, sign in edges[u]:
                want = side[u] * sign
                if v not in side:
                    side[v] = want
                    stack.append(v)
                elif side[v] != want:
                    bad = True                                   # the links disagree about which copy carries which: nothing is taken from this component
                    break
        seen |= set(side)
        if not bad and len(side) >= 2:
            groups[start] = {p: ((het[p][0], het[p][1]) if s == 1 else (het[p][1], het[p][0])) for p, s in side.items()}
    return groups, stats


def _phase_filter(pairs: list, full: dict, groups: dict) -> list:
    """Pairs that stay after read-backed phasing: within one phase set the same copy must carry one allele's letters at every phased site, whichever copy that is."""
    keep = []
    for a, b in pairs:
        ok = True
        for sites in groups.values():
            fits = [all(x in full[first][p] and y in full[second][p] for p, (x, y) in sites.items()) for first, second in ((a, b), (b, a))]
            if not any(fits):
                ok = False
                break
        if ok:
            keep.append((a, b))
    return keep


def _frame_bases(snps_df: Any, rsid: str | None, ref: str, alts: list[str]) -> list[str] | None:
    from pgx.drug_phenotypes import _letters_from_frame
    return _letters_from_frame(snps_df, rsid, ref, alts)


# ── one gene ───────────────────────────────────────────────────────────────────────────────────────────────────────────────
def _combine_chromosomes(own: dict, full: dict, cands: list, observed: dict, ref_tok: dict, ref_name: str) -> tuple[list, str | None]:
    """For a gene whose alleles are single variants (DPYD), the candidate chromosomes that carry several of them at once, named "A + B"; adds each to `full`. Returns (candidates, a note when too many are present to try)."""
    present = [n for n in own if n in full and all(set(own[n][p]) & set(observed[p]) for p in own[n])]       # alleles whose own defining letters this genome carries, whatever else it carries
    cands = sorted(set(cands) | {ref_name} | set(present))
    if len(present) > MAX_COMBINED_ALLELES:
        return cands, f"{len(present)} alleles are present at once; combinations of them on one chromosome were not tried"
    for size in range(2, len(present) + 1):
        for combo in itertools.combinations(present, size):
            spots = [set(own[n]) for n in combo]
            if sum(len(x) for x in spots) != len(set().union(*spots)):
                continue                                    # two alleles that define the same position cannot sit on one chromosome
            name = " + ".join(sorted(combo, key=_order))
            full[name] = {**ref_tok, **{p: t for n in combo for p, t in own[n].items()}}
            cands.append(name)
    return cands, None


def _apply_phasing(gene: str, reader: Any, use_reader: bool, observed: dict, kind: dict, pairs: list, full: dict, out: dict) -> tuple[list, dict]:
    """Filter the candidate pairs by the file's own phase sets and by read-backed phasing; records what it did in `out` ("read_phasing", "phasing"). Returns the pairs that stand and the read-phasing stats."""
    phased = {}
    if use_reader and len(pairs) > 1:
        try:
            phased = _phased_sites(reader, gene, observed, kind)
        except (ValueError, OSError, KeyError, IndexError) as exc:
            logger.warning("phase sets of the %s call were not read (%s: %s)", gene, type(exc).__name__, exc)
    read_stats: dict = {}
    if use_reader and len(pairs) > 1 and _ALIGNMENT["path"]:
        try:
            from_reads, read_stats = _read_phased_sites(gene, observed, kind)
        except (ValueError, OSError, KeyError, IndexError) as exc:
            logger.warning("read-backed phasing of the %s call was not worked out (%s: %s)", gene, type(exc).__name__, exc)
            from_reads = {}
        out["read_phasing"] = read_stats
        phased = {**phased, **{-k: v for k, v in from_reads.items()}}        # a component from reads gets its own negative key: it never merges with a caller's phase set
    if phased:
        kept = _phase_filter(pairs, full, phased)
        out["phasing"] = {"phase_sets": len(phased), "phased_sites": sum(len(v) for v in phased.values()), "pairs_before": len(pairs), "pairs_after": len(kept),
                          **({"from_reads": read_stats} if read_stats else {})}
        if kept:                                           # never to empty: a filter that removes every pair is a conflict in the file, and the letters' own pairs stand
            pairs = kept
    return pairs, read_stats


def _observed_variants(observed: dict, assumed: list, ref_tok: dict, own: dict, rsid_at: dict) -> list[str]:
    """The defining sites the file itself carries a non-reference letter at (not read as reference): "*6 (rs75543815) A/T", the allele names whose definition holds that letter and the letters seen."""
    out = []
    for p in sorted(set(observed) - set(assumed)):
        letters = observed[p]
        if p not in ref_tok or not all(isinstance(x, str) and len(x) == 1 for x in letters) or set(letters) <= set(ref_tok[p]):
            continue
        names = sorted((n for n, toks in own.items() if p in toks and set(toks[p]) & set(letters)), key=_order)
        out.append(f"{'/'.join(names) or 'a defining site'} ({rsid_at.get(p) or p}) {'/'.join(sorted(letters))}")
    return out


def _assumed_field(assumed: list, n_read: int, rsid_at: dict, seen: list[str] | None = None) -> dict:
    """The record of the defining sites read as reference because a variants-only whole-genome VCF has no record there: positions, rsIDs, counts, the sites the file does carry a variant at, and the plain sentence."""
    return {"positions": sorted(assumed), "rsids": sorted({rsid_at[q] for q in assumed if rsid_at.get(q)}), "n": len(assumed), "of": n_read, "observed_variants": list(seen or ()),
            "statement": f"{len(assumed)} of {n_read} defining sites have no variant record in this whole-genome VCF and are read as reference; not confirmed by reference-block depth"}


def _read_base_site(gene: str, g: dict, p: int, ref_tok: dict, var_at: dict, rsid_at: dict, reader: Any, snps_df: Any, kind: dict, state: dict, use_reader: bool) -> list[str] | None:
    """The genome's letters at one single-base defining position: from the reader, else the genotype frame, else (a qualifying variants-only whole-genome VCF with no record there) the reference pair,
    recorded in `state["assumed"]` as an estimate."""
    b38 = g["grch38_reference"].get(str(p), "")
    if len(b38) != 1 or b38 not in "ACGT" or not var_at.get(p):
        return None
    alts = sorted((set(ref_tok[p]) | var_at[p]) - {b38})
    got = _bases_at(reader, g["chrom"], p, b38, alts, gene) if use_reader else None
    if got is None:
        got = _frame_bases(snps_df, rsid_at.get(p), b38, alts)
    if got is None and use_reader:
        if state["blocker"] is None and not state["known"]:
            state["blocker"], state["known"] = _assumption_blocker(reader, snps_df, gene, kind), True
        ref = _absent_site(reader, gene, p, b38, alts, g["chrom"]) if state["blocker"] is None else None
        if ref:
            state["assumed"].append(p)
            return [ref, ref]
    return got


def call_gene(gene: str, snps_df: Any = None, reader: Any = None) -> dict:
    """One gene's named diplotype (or the pairs that fit) from CPIC's definitions. Never raises for missing data: it says what it could not read."""
    g = genes().get(gene)
    if not g:
        return {"gene": gene, "diplotype": None, "reason": "no CPIC allele definitions are held for this gene"}
    ref_tok, own, unreadable, kind = _tokens(gene)
    ref_name = _reference_name(gene)
    rsid_at = {s["position"]: s["rsid"] for a in g["alleles"].values() for s in a["sites"]}
    var_at: dict[int, set[str]] = {}
    for toks in own.values():
        for p, t in toks.items():
            if kind[p] == "base":
                var_at.setdefault(p, set()).update(t)
    snv_sites = {p for p, k in kind.items() if k == "base"}
    use_reader = reader is not None and getattr(reader, "available", False)
    observed: dict[int, frozenset | tuple] = {}
    state: dict[str, Any] = {"blocker": None, "known": False, "assumed": []}
    for p in sorted(kind):
        got = (_read_base_site(gene, g, p, ref_tok, var_at, rsid_at, reader, snps_df, kind, state, use_reader) if kind[p] == "base"
               else _sequences_at(reader, gene, p, snv_sites) if use_reader else None)
        if got is not None:
            observed[p] = tuple(got)
    assumed = state["assumed"]
    read = set(observed)
    full = {ref_name: dict(ref_tok)}
    not_read = []
    for name, toks in own.items():
        if name in unreadable or not set(toks) <= read:
            not_read.append(name)
            continue
        full[name] = {**ref_tok, **toks}
    sites = sorted(read)
    cands = [n for n, f in full.items() if all(set(f[p]) & set(observed[p]) for p in sites if p in f)]
    combined_note = None
    if gene in COMBINE_ALLELES:
        cands, combined_note = _combine_chromosomes(own, full, cands, observed, ref_tok, ref_name)
    pairs = []
    for a, b in itertools.combinations_with_replacement(cands, 2):
        if all(any(sorted((x, y)) == sorted(observed[p]) for x in full[a][p] for y in full[b][p]) for p in sites):
            pairs.append((a, b))
    out: dict[str, Any] = {"gene": gene, "method": "CPIC allele definitions read at every defining position", "cpic_gene_version": g.get("cpic_gene_version"),
                           "source": "data/pgx_definitions/allele_definitions.json", "n_positions": len(kind), "n_positions_read": len(read),
                           "alleles_not_read": sorted((n for n in not_read if n not in FORMER_NAMES.get(gene, {})), key=_order)}
    if combined_note:
        out["combinations_not_tried"] = combined_note
    if assumed:
        out["reference_assumed"] = _assumed_field(assumed, len(read), rsid_at, _observed_variants(observed, assumed, ref_tok, own, rsid_at))
    pairs, read_stats = _apply_phasing(gene, reader, use_reader, observed, kind, pairs, full, out)
    if use_reader and read:
        try:
            out["confidence"] = _confidence(reader, gene, observed, kind, len(kind), assumed)
        except (ValueError, OSError, KeyError, IndexError) as exc:      # an addition: its failure leaves the call as it was
            logger.warning("the confidence of the %s call was not worked out (%s: %s)", gene, type(exc).__name__, exc)
    if not read:
        return {**out, "diplotype": None, "reason": "no defining position of this gene was read from this input"}
    if not pairs:
        return {**out, "diplotype": None, "reason": "the letters read match no pair of CPIC's defined alleles"}
    # NO TIE-BREAK (project, 2026-12-04). A single diplotype is named only when this genome's own evidence leaves exactly one pair: a defining site that separates the candidates, or read-backed
    # phasing that puts the changes on one copy. Several pairs that fit are all listed, each with CPIC's phenotype for it and the reason the call is open; when every pair gives the same
    # phenotype that is said plainly, because the phenotype is then known although the diplotype is not.
    table = g.get("diplotype_phenotype") or {}
    # CPIC's reference sequence (CYP2C19 names it *38) and its normal-function *1 are the same genotype at every site read: one pair, not two candidates.
    same = {ref_name: "*1"} if ref_name != "*1" and "*1" in g["alleles"] else {}
    named = sorted({_pair_name(gene, same.get(a, a), same.get(b, b)) for a, b in pairs}, key=lambda n: tuple(_order(x) for x in n.split("/")))
    out["pairs"] = named[:12]
    out["pair_results"] = {n: table.get(n, "") for n in out["pairs"]}
    out["cpic_results"] = sorted(set(out["pair_results"].values()))
    out["diplotype"] = named[0] if len(named) == 1 else None
    if len(named) > 1:                      # the evidence left several pairs: the most likely one is NAMED, estimated from published frequencies, and every pair stays listed
        from pgx.pair_estimate import estimate
        # DPYD's card activity score adds every variant copy whichever chromosome carries it, so no split of the same genotype changes its phenotype: the pairs a combined chromosome makes have no CPIC table row, and the
        # same-phenotype rule is applied on that basis (said on the card), not on a row that does not exist.
        said = {n: (PHASE_FREE if gene in COMBINE_ALLELES else table.get(n, "")) for n in named}
        est = estimate(gene, named, said, superpopulation=_superpopulation(snps_df), combine=gene in COMBINE_ALLELES,
                       allele_sites=_allele_sites(gene, {x for n in named for x in n.split("/")}))
        if est:
            out["estimated_pair"] = est
    if out.get("phasing") and out["phasing"]["pairs_before"] > 1 and len(named) == 1:
        out["resolved_by_phasing"] = True
        if read_stats.get("pairs_linked"):          # the reads linked sites, and that left one pair: said as read evidence, distinct from an estimate
            n = read_stats.get("fragments_min", 0)
            out["phased_from_reads"] = {"fragments": n, "label": f"Phased from your reads ({n} fragments)"}
    if len(named) > 1:
        out["unresolved_reason"] = (f"{len(named)} allele pairs fit the letters read and nothing in this file tells them apart ("
                                    + ("no separating site; the phase sets in this file do not separate them" if out.get("phasing") else "no separating site, no read-backed phasing") + ")"
                                    + (f"; every pair gives the same CPIC phenotype ({out['cpic_results'][0] or 'none listed'} either way), so the phenotype is known although the diplotype is not" if len(out["cpic_results"]) == 1 else ""))
    return out


def _allele_sites(gene: str, names: set[str]) -> dict[str, frozenset[str]] | None:
    """Each named allele as the set of its defining single-base sites ("position:alternate base"), the reference sequence and *1 as the empty set; None when an allele has a site that is not one base (the frequency model is used then)."""
    alleles = genes()[gene]["alleles"]
    ref_name = _reference_name(gene)
    out: dict[str, frozenset[str]] = {}
    for n in names:
        if n in ("Reference", ref_name) or (n == "*1" and ref_name != "*1"):
            out[n] = frozenset()
            continue
        a = alleles.get(n)
        if a is None or any(not (len(x["allele"]) == 1 and x["allele"] in "ACGT") and not re.fullmatch(r"[ACGT]+\(\d+\)", x["allele"]) for x in a["sites"]):
            return None
        out[n] = frozenset(f"{x['position']}:{x['allele']}" for x in a["sites"])
    return out


def _order(name: str) -> tuple:
    m = re.match(r"\*(\d+)(.*)", name)
    return (int(m.group(1)), m.group(2)) if m else (10**6, name)


def _pair_name(gene: str, a: str, b: str) -> str:
    """The pair as CPIC's diplotype table spells it, where the table holds it in one order."""
    table = genes()[gene].get("diplotype_phenotype") or {}
    for x, y in ((a, b), (b, a)):
        if f"{x}/{y}" in table:
            return f"{x}/{y}"
    x, y = sorted((a, b), key=_order)
    return f"{x}/{y}"


def card_fields(gene: str, gene_def: dict, result: dict, snps_df: Any = None) -> dict:
    """`_card_fields`, plus the Estimated label and the plain sentence where the call rests on defining sites read as reference because a variants-only whole-genome VCF has no record there."""
    out = _card_fields(gene, gene_def, result, snps_df)
    ra = (out.get("definition_call") or {}).get("reference_assumed")
    if out.get("definition_call_disagreed") or out.get("phenotype_estimated") or (ra and "cpic_result" in out):
        _estimate_headline(out, result)
    if not ra:
        return out
    dx = out.get("cpic_diplotype") or (out.get("definition_call") or {}).get("diplotype")
    pheno = out.get("phenotype") if "cpic_result" in out else None
    head = "Estimated" + (f" {dx}" if dx else "") + (f" ({pheno})" if pheno else "")
    if ra["n"] == ra["of"]:
        tail = "no variant record at the defining sites in a whole-genome VCF; not confirmed by reference-block depth"
    else:
        tail = ra["statement"]
    seen = ra.get("observed_variants") or []
    out["reference_estimate_line"] = (f"{head}: {tail}." + (f" Seen in the file: {'; '.join(seen)}." if seen else " No defining variant was seen in the file.")
                                      + " A gVCF or a targeted test would confirm it.")
    out["reference_estimate_label"] = ESTIMATED
    if "cpic_result" in out:
        out.update(phenotype_estimated=True, phenotype_label=ESTIMATED, diplotype_estimated=True)
    return out


def _estimate_headline(out: dict, result: dict) -> None:
    """The card's headline for a phenotype that comes from CPIC's definitions read at every site, where that is an estimate or differs from the scored panel's: its confidence is the definition call's own (never the
    panel's "high"), its note says what the phenotype rests on, and where the activity score still comes from the scored panel it says so beside the score, so score and phenotype are never presented as one source."""
    call = out.get("definition_call") or {}
    tier = str((call.get("confidence") or {}).get("tier") or "").lower()
    if tier:
        out["confidence"] = tier
    ra = call.get("reference_assumed")
    out["confidence_note"] = (f"Estimated from CPIC's definitions read at {call.get('n_positions_read')} of {call.get('n_positions')} defining sites"
                              + (f"; {ra['n']} have no variant record and are read as reference, not confirmed by reference-block depth" if ra else "")
                              + f". The scored panel alone typed {result.get('callable_variants')} of {result.get('total_variants')} sites.")
    if out.get("definition_call_disagreed") and result.get("activity_score") is not None:
        out["activity_score_source_line"] = (f"Activity score {result['activity_score']} is the scored panel's ({result.get('callable_variants')} of {result.get('total_variants')} sites); "
                                             "the phenotype above is CPIC's, from the definitions read at every defining site.")


def _card_fields(gene: str, gene_def: dict, result: dict, snps_df: Any = None) -> dict:
    """The fields the card takes from the definition call for an ENABLED gene: the named diplotype (or the pairs), the alleles not read, and CPIC's phenotype where the
    pairs agree on one. {} for a gene that is not enabled or when nothing was read."""
    if (gene not in ENABLED and gene not in NAME_ONLY) or result.get("is_binary"):
        return {}
    from core import evidence
    from pgx import cpic_tables
    try:
        call = call_gene(gene, snps_df, evidence.active_reader())
    except Exception as exc:                 # an addition to the card: its failure leaves the scored call as it was
        return {} if gene in NAME_ONLY else {"definition_call": {"gene": gene, "diplotype": None, "reason": f"the definition call failed ({type(exc).__name__})"}}
    out: dict[str, Any] = {"definition_call": call, "alleles_not_read": call.get("alleles_not_read", [])}
    if call.get("confidence"):
        out["call_confidence"] = call["confidence"]
    if call.get("phased_from_reads"):             # read evidence, distinct from an estimate: the fragments that span the sites put them on one copy or on two
        out["phased_from_reads"] = call["phased_from_reads"]
    if not call.get("pairs"):
        return {} if gene in NAME_ONLY else out
    # NEVER LESS THAN THE SCORED PANEL. An allele the card's own panel could name but this input left unread (a palindromic site on an array, a position the file lacks) would be
    # read as absent here, and a normal could replace the scored call. Then the call stays the scored one and the unread alleles are listed beside it.
    panel = {a for v in gene_def.get("variants", []) for a in re.split(r"[/ ]+", f"{v.get('cpic_allele') or ''} {v.get('star_allele') or ''}") if a.startswith("*")}
    if panel & set(call.get("alleles_not_read") or []):
        return {} if gene in NAME_ONLY else out
    if gene in NAME_ONLY:
        return {**_name_only(call, result), **(_dpyd_unscored(call, result, gene_def) if gene == "DPYD" else {}), **_reference_baseline(gene, gene_def, call, result)}
    if call.get("diplotype"):
        out["cpic_diplotype"] = call["diplotype"]
    else:
        out["alternatives"] = call["pairs"]
        out["alternatives_phenotypes"] = call["pair_results"]
        # shown through the card's existing "Phase not resolved" line, after any caveat that line already carried
        mine = call["unresolved_reason"] + ": " + "; ".join(f"{n} gives {r or 'no CPIC phenotype'}" for n, r in call["pair_results"].items())
        est = call.get("estimated_pair")
        if est:
            mine += " " + est["statement"]
        out["phase_caveat"] = (str(result["phase_caveat"]).rstrip() + " " if result.get("phase_caveat") else "") + mine       # an earlier caveat the card already prints stays, word for word
        # the single diplotype the five-site panel assembled (`pgx/cpic_tables.resolve`) and what hangs on it are withdrawn: this input cannot tell the listed pairs apart
        out.update(cpic_diplotype=None, cpic_result=None, cpic_table_disagreed=None)
        if est and est.get("pair"):             # the most likely pair is NAMED, labeled Estimated; the alternatives above stay listed
            out.update(cpic_diplotype=est["pair"], diplotype_estimated=True, estimated_pair=est)
    est = call.get("estimated_pair") if not call.get("diplotype") else None
    if len(call.get("cpic_results") or []) == 1 and call["cpic_results"][0]:
        cpic_result = call["cpic_results"][0]
    elif est and est.get("phenotype"):
        cpic_result = est["phenotype"]          # the pairs disagree: the named pair's CPIC phenotype, labeled Estimated, with the flag that it could be another
        out["phenotype_estimated"] = True
        out["phenotype_label"] = ESTIMATED
    else:
        return out                              # the pairs that fit do not agree on one CPIC phenotype (or CPIC's table has none) and none could be named: the scored phenotype stands, the pairs are listed
    source = f"CPIC {gene} allele definitions and diplotype table (gene version {call.get('cpic_gene_version')}), retrieved {provenance().get('retrieved', '')}"
    out["definition_source"] = source                     # the card's own `cpic_table_source` line (the CPIC table version) is left as `pgx/cpic_tables.py` wrote it
    if cpic_result == "Indeterminate":      # CPIC's own answer for a pair with an allele of uncertain function: stated, never left as the scored normal
        out.update(cpic_result=cpic_result, phenotype=cpic_result, phenotype_code="IND", phenotype_class="pheno-indeterminate", indeterminate=True, activity_score=None)
        return out
    code = cpic_tables.RESULT_CODES.get(cpic_result) or cpic_tables.RESULT_CODES.get(cpic_result.removeprefix("Likely "))
    chosen = cpic_tables.bin_for_result(cpic_result, gene_def.get("phenotype_bins") or []) or (cpic_tables.bin_for_result(cpic_result.removeprefix("Likely "), gene_def.get("phenotype_bins") or []))
    if not chosen or not code:
        return out
    label, code, cls = chosen
    printed = cpic_result if cpic_result.startswith("Likely ") else cpic_tables.printed_name(cpic_result, label, cpic_tables.GLOSS.get((gene, code), ""))
    out.update(cpic_result=cpic_result, phenotype=printed, phenotype_code=code, phenotype_class=cls, indeterminate=False)
    if result.get("phenotype_code") != code:
        out["definition_call_disagreed"] = f"The site panel read {result.get('phenotype')}; CPIC's definitions read at every position give {cpic_result}, which is the answer shown."
    return out


@cache
def _dpyd_function() -> dict:
    """CPIC's function and activity value for every DPYD allele (`data/cpic_cc0/dpyd_allele_function.json`, tools/builders/build_dpyd_allele_function.py): {allele name: {"function", "activity"}}, {} when absent."""
    try:
        return json.loads((Path(__file__).resolve().parents[1] / "data" / "cpic_cc0" / "dpyd_allele_function.json").read_text()).get("alleles") or {}
    except (OSError, ValueError):
        return {}


def _dpyd_unscored(call: dict, result: dict, gene_def: dict) -> dict:
    """The DPYD card's activity score, lowered by the alleles CPIC's definitions read in this genome that the card does not score (CPIC's activity value below normal: c.295_298delTCAT (*7), c.703C>T (*8), c.1024G>A ...). An
    allele's copies are the same in every candidate pair (the letters fix them), so the first pair counts them. It can only lower the score, so it can never add a false normal; the strings stay as they are, and the card says what it added."""
    pairs = call.get("pairs") or []
    base = result.get("activity_score")
    if not pairs or base is None:
        return {}
    from pgx import dpyd as _d
    scored = {a.pos_grch38 for a in _d.DPYD_ALLELES.values()}
    defs, freq = genes()["DPYD"]["alleles"], _dpyd_function()
    adj, names = 0.0, []
    for c in [x for h in pairs[0].split("/", 1) for x in h.split(" + ")]:
        a = defs.get(c)
        if c == "Reference" or not a or any(s["position"] in scored for s in a["sites"]):
            continue
        try:
            v = float((freq.get(c) or {}).get("activity"))
        except (TypeError, ValueError):
            continue                                   # CPIC gives no activity value (uncertain function): the score is left alone
        if v < 1.0:
            adj += 1.0 - v
            names.append(c)
    if not adj:
        return {}
    score = max(0.0, float(base) - adj)
    label = _d.phenotype_for(score)
    chosen = next((b for b in gene_def.get("phenotype_bins") or [] if b[1] == label), None)
    out = {"activity_score": score, "phenotype_adjusted": {"from": float(base), "to": score, "alleles": names,
                                                           "basis": "CPIC allele function table (activity values) for alleles this panel does not score, read from CPIC's allele definitions"}}
    if chosen:
        out.update(phenotype=chosen[1], phenotype_code=chosen[2], phenotype_class=chosen[3])
    return out


def _reference_baseline(gene: str, gene_def: dict, call: dict, result: dict) -> dict:
    """The card's own baseline phenotype, labeled Estimated, for VKORC1 when its one scored site has no record in a qualifying variants-only whole-genome VCF (the card read "no defining
    variants typed"): reference there is the baseline sensitivity. The recommendation strings are untouched. DPYD NEVER takes this estimate (project, 2026-12-06: "Keep not determined"): its card
    stays "not determined" on such a file, with no Estimated normal and no new dosing sentence."""
    if gene != "VKORC1":
        return {}
    ra = call.get("reference_assumed")
    if not ra or not result.get("indeterminate") or result.get("callable_variants") != 0:
        return {}
    if not {v["rsid"] for v in gene_def.get("variants", [])} <= set(ra.get("rsids") or ()):
        return {}
    score = float(gene_def.get("baseline_activity", 2.0))
    chosen = next((b for b in gene_def.get("phenotype_bins") or [] if score <= b[0]), None)
    if not chosen:
        return {}
    line = f"Estimated {chosen[1]}: no variant record at the scored site in a whole-genome VCF; not confirmed by reference-block depth."
    return {"phenotype": chosen[1], "phenotype_code": chosen[2], "phenotype_class": chosen[3], "activity_score": score, "indeterminate": False, "call_status": "PARTIAL",
            "phenotype_estimated": True, "phenotype_label": ESTIMATED, "reference_estimate_line": line, "reference_estimate_label": ESTIMATED}


def _name_only(call: dict, result: dict) -> dict:
    """The named pair for a gene whose card keeps its own phenotype: the pair when one fits, else the pairs that fit and, beside any caveat the card already prints, why none is named."""
    if call.get("diplotype"):
        return {"cpic_diplotype": call["diplotype"]}
    if not call.get("pairs"):
        return {}
    mine = call["unresolved_reason"] + ": " + "; ".join(f"{n} gives {r or 'no CPIC phenotype'}" for n, r in call["pair_results"].items())
    est = call.get("estimated_pair")
    if est:
        mine += " " + est["statement"]
    out = {"alternatives": call["pairs"], "alternatives_phenotypes": call["pair_results"],
           "phase_caveat": (str(result["phase_caveat"]).rstrip() + " " if result.get("phase_caveat") else "") + mine}
    if est and est.get("pair"):                 # the card's own phenotype and activity score stay; only the name is added, labeled Estimated
        out.update(cpic_diplotype=est["pair"], diplotype_estimated=True, estimated_pair=est)
    return out
