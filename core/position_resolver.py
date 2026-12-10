# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""One per-build position resolver for registry loci (RC9, 2026-12-05; ledger E-860, E-861, E-799, the root of E-794).

Layer: core. Every registry, curated and key-variant table in this repository writes its positions on GRCh38. A callset, gVCF or alignment of GRCh37 has the same locus somewhere else, and often with the complement alleles (a strand-flipped segment). A lookup that asked a GRCh37 input for a GRCh38 position
read another locus: as a record it found nothing (carriers became "no sufficient evidence"), and as a gVCF reference block it found a confident "no variant" that belonged to some other place. This module is the one place that turns "this registry locus" into "where, with which alleles, in THIS input's build".

    resolve(rsid, build, grch38) -> Locus | None

`grch38` is the registry's own (chrom, pos, ref, alt) for the row. For GRCh38 it is returned as it is. For GRCh37 the position comes from `data/grch37_positions.json` (the SNV, carrier-SNV and indel tables built by `tools/builders/build_grch37_positions.py`), the reference letter from the hs37d5
base (`core.grch37_reference`), and the alleles are COMPLEMENTED for a row in a strand-flipped segment (`inverted_segments`, E-799). WHERE THERE IS NO ENTRY IT FAILS CLOSED: None, never the GRCh38 position, and a caller reports "no GRCh37 position" instead of a call. A build that is neither GRCh37 nor GRCh38 (unknown) resolves nothing.

`resolve_many` maps a whole table; `lift_pairs` maps `{rsid: (chrom, pos)}` for the coverage checks that take no alleles.
"""
from __future__ import annotations

from dataclasses import dataclass

from core import grch37_positions as G37

_COMP = str.maketrans("ACGT", "TGCA")


@dataclass(frozen=True)
class Locus:
    rsid: str
    chrom: str
    pos: int
    ref: str
    alt: str
    build: str
    strand_flipped: bool = False

    def as_tuple(self) -> tuple[str, int, str, str]:
        return (self.chrom, self.pos, self.ref, self.alt)


def norm_build(build) -> str | None:
    b = str(build or "").lower().replace("-", "").replace("_", "")
    return {"grch37": "grch37", "hg19": "grch37", "b37": "grch37", "grch38": "grch38", "hg38": "grch38"}.get(b)


def _comp(s: str) -> str:
    return s.upper().translate(_COMP) if s and set(s.upper()) <= set("ACGT") else s


def resolve(rsid: str, build, grch38: tuple[str, int, str, str] | None) -> Locus | None:
    """The locus of `rsid` in `build`, or None (GRCh37 entry missing, unknown build, or no GRCh38 row to start from)."""
    b = norm_build(build)
    if b is None or grch38 is None:
        return None
    chrom38, pos38, ref38, alt38 = grch38
    if b == "grch38":
        return Locus(rsid, str(chrom38), int(pos38), str(ref38), str(alt38), "grch38")
    ind = G37.indel(rsid)
    if ind is not None:
        c, p, r, a = ind
        return Locus(rsid, c, p, r, a, "grch37")
    inv = (G37._doc().get("inverted_segments") or {}).get(rsid)
    rd = (G37._doc().get("snv_ref_differs") or {}).get(rsid)          # E-716's sites: the GRCh37 assembly carries the other allele at the site (CYP3A5 rs776746, rs6025, rs1135840 ...)
    s = (inv["chrom"], int(inv["pos37"])) if inv else ((rd["chrom"], int(rd["pos37"])) if rd else G37.snv(rsid))
    if s is None:
        return None
    flipped = inv is not None
    if len(str(ref38)) != 1 or any(len(x) != 1 for x in str(alt38).split(",")):
        return None                         # a SNV position with a non-SNV registry spelling: no GRCh37 spelling is guessed
    if flipped:                                 # the same site on the other strand: every allele is the complement of the GRCh38 one
        r37 = _comp(str(ref38))
    else:
        from core.grch37_reference import reference_base
        r37 = reference_base(rsid, str(ref38))
        if r37 is None:
            return None
    alt_list = [_comp(x) if flipped else x for x in str(alt38).split(",")]
    if rd and not flipped:                      # the hg19 base is r37; the GRCh38 reference base is now one of the alternate alleles
        alt_list = [x for x in dict.fromkeys([str(ref38).upper(), *alt_list]) if x != r37]
    alts = ",".join(alt_list)
    return Locus(rsid, s[0], s[1], r37, alts, "grch37", flipped)


def resolve_many(rows: dict[str, tuple[str, int, str, str]], build) -> tuple[dict[str, Locus], list[str]]:
    """({rsid: Locus} for the rows that resolve, [rsids with no position in that build]); an unknown build resolves nothing."""
    out, missing = {}, []
    for rsid, g38 in rows.items():
        loc = resolve(rsid, build, g38)
        if loc is None:
            missing.append(rsid)
        else:
            out[rsid] = loc
    return out, missing


def lift_pairs(pairs: dict[str, tuple[str, int]], build) -> dict[str, tuple[str, int]]:
    """{rsid: (chrom, pos)} given on GRCh38, in `build`: unchanged for GRCh38, lifted for GRCh37 (rows with no GRCh37 position are dropped), empty for an unknown build."""
    b = norm_build(build)
    if b == "grch38":
        return dict(pairs)
    if b != "grch37":
        return {}
    out = {}
    for rsid in pairs:
        inv = (G37._doc().get("inverted_segments") or {}).get(rsid)
        rd = (G37._doc().get("snv_ref_differs") or {}).get(rsid)
        s = (inv["chrom"], int(inv["pos37"])) if inv else ((rd["chrom"], int(rd["pos37"])) if rd else (G37.snv(rsid) or (lambda i: (i[0], i[1]) if i else None)(G37.indel(rsid))))
        if s is not None:
            out[rsid] = (s[0], s[1])
    return out


@dataclass(frozen=True)
class CpicSite:
    """One CPIC defining position in the input's build: `ref` is that build's reference base on ITS plus strand (None for GRCh38, where the definitions file's own `grch38_reference` is the authority), `strand_flipped` says the segment is assembled on the opposite strand
    (letters are complemented between builds), `window` is the lifted (start, length) of a multi-base site's reference window."""
    gene: str
    chrom: str
    pos: int
    ref: str | None
    strand_flipped: bool
    window: tuple[int, int] | None
    build: str


def cpic_site(gene: str, pos38: int, build, chrom38: str | None = None) -> CpicSite | None:
    """The CPIC defining position `pos38` of `gene` in `build`, or None (a site that did not lift with equal flanks and, for a multi-base site, an equal window; an unknown build). GRCh38 is passed through."""
    b = norm_build(build)
    if b == "grch38":
        return CpicSite(gene, str(chrom38 or ""), int(pos38), None, False, None, "grch38")
    if b != "grch37":
        return None
    g = (G37._doc().get("cpic_sites") or {}).get(gene)
    e = (g or {}).get("sites", {}).get(str(int(pos38)))
    if not e:
        return None
    w = e.get("window")
    return CpicSite(gene, str(g["chrom"]), int(e["pos37"]), str(e["ref37"]), int(e["strand"]) == -1, (int(w["start37"]), int(w["length"])) if w else None, "grch37")


def to_grch38_letters(site: CpicSite | None, letters):
    """Letters read at a GRCh37 site, in the GRCh38 orientation the definitions are written in (complemented for a strand-flipped site; unchanged otherwise)."""
    if site is None or not site.strand_flipped or letters is None:
        return letters
    return [_comp(x) for x in letters] if isinstance(letters, list) else _comp(letters)


def from_grch38_letter(site: CpicSite | None, letter: str) -> str:
    """A definitions-file letter in the orientation of the site's build."""
    return _comp(letter) if site is not None and site.strand_flipped else letter
