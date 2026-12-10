# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Couple genotype logic: the parents' haplotypes, the exact offspring
genotype distribution, and the haplotype-level allele check. Pure functions;
the data readers that feed them live beside each public dataset.

GENOTYPE-PREDICTED ONLY. A predicted offspring genotype is a statement about
transmission; whether it causes a phenotype is looked up separately, in a
sourced genotype table, never assumed from "two alleles".

A parental allele is one haplotype-level event. A matched P/LP SNV with a
second ALT within 2 bp on the SAME haplotype is a multi-nucleotide variant,
not the matched allele (2026-09-26: an AGPAT2 "stop" SNV sat beside a cis
change that ClinVar classifies as uncertain significance). When phase is
unknown the check cannot exclude that, and says so.
"""
from __future__ import annotations
# Restructure Phase 6: `tools.couple_genotypes` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.couple_genotypes"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "couple_genotypes", _sys.modules[__name__])

import collections
import itertools

#: allele names where the gene's nomenclature names alleles
NAMES = {
    "SERPINA1": {"chr14:94380925 T>A": "S", "chr14:94378610 C>T": "Z"},
    "HBB": {"chr11:5227002 T>A": "S", "chr11:5227003 C>T": "C", "chr11:5226943 C>T": "E"},
}
REF_NAME = {"SERPINA1": "M", "HBB": "A"}
MNV_WINDOW = 2
PHASE_UNKNOWN = "PHASE_UNKNOWN_MNV_NOT_EXCLUDED"


def haps(gt: str, ai: int):
    """(per-haplotype carries-allele flags, phased) for a VCF GT and a 1-based
    ALT index; None flags for a no-call."""
    core = str(gt or "").split(":")[0]
    phased = "|" in core
    parts = core.replace("|", "/").split("/")
    if any(p in (".", "") for p in parts):
        return None, phased
    try:
        return tuple(int(int(p) == ai) for p in parts), phased
    except ValueError:
        return None, phased


def parent_haplotypes(vs, ploidy: int = 2):
    """Per haplotype, the P/LP alleles it carries; phase_unknown when two or
    more distinct heterozygous alleles are unphased."""
    hs = [[] for _ in range(ploidy)]
    unphased_hets = 0
    for v in vs:
        h = v["haps"]
        if len(h) != ploidy:
            continue
        if not v["phased"] and sum(h) == 1 and ploidy == 2:
            unphased_hets += 1
        for j, flag in enumerate(h):
            if flag:
                hs[j].append(v)
    return hs, unphased_hets >= 2


def hap_label(gene: str, vs) -> str:
    if not vs:
        return REF_NAME.get(gene, "ref")
    names = sorted(NAMES.get(gene, {}).get(v["key"], v["key"]) for v in vs)
    if gene == "HBB":
        names = [n if n in ("S", "C", "E") else "beta" for n in names]
    return "+".join(names)


def genotype_name(a: str, b: str) -> str:
    x, y = sorted((a, b), key=lambda s: (s in ("M", "A", "ref"), s))
    return f"{x}/{y}"


def offspring(gene: str, fvs, mvs) -> dict:
    """The four gamete pairs -> exact offspring genotype distribution."""
    fh, fpu = parent_haplotypes(fvs)
    mh, mpu = parent_haplotypes(mvs)
    fl = [hap_label(gene, h) for h in fh]
    ml = [hap_label(gene, h) for h in mh]
    dist, alleles = collections.Counter(), {}
    for (a, la), (b, lb) in itertools.product(zip(fh, fl), zip(mh, ml)):
        g = genotype_name(la, lb)
        dist[g] += 0.25
        alleles[g] = sorted({v["key"] for v in a + b})
    return {"father_genotype": "/".join(fl), "mother_genotype": "/".join(ml),
            "phase_unknown": fpu or mpu,
            "offspring": [{"genotype": g, "probability": p, "alleles": alleles[g],
                           "n_non_reference_alleles": sum(
                               1 for part in g.split("/") if part not in ("M", "A", "ref"))}
                          for g, p in sorted(dist.items(), key=lambda kv: -kv[1])]}


def cis_neighbours(target_pos: int, target_gt: str, neighbors) -> list | str:
    """ALT calls within MNV_WINDOW bp of a parental allele on the SAME
    haplotype, as [(pos, ref, alt), ...]; PHASE_UNKNOWN when a neighbor ALT
    exists but either call is unphased; [] when none can share a haplotype.

    `neighbors`: [(pos, ref, alt, gt)] for the same sample and chromosome."""
    if not target_gt or "|" not in target_gt:
        near = [n for n in neighbors if n[0] != target_pos
                and abs(n[0] - target_pos) <= MNV_WINDOW
                and any(a not in ("0", ".") for a in n[3].replace("|", "/").split("/"))]
        return PHASE_UNKNOWN if near else []
    mine = [h == "1" for h in target_gt.split(":")[0].split("|")]
    out = []
    for pos, ref, alt, gt in neighbors:
        if pos == target_pos or abs(pos - target_pos) > MNV_WINDOW:
            continue
        core = gt.split(":")[0]
        if "|" not in core:
            if any(a not in ("0", ".") for a in core.split("/")):
                return PHASE_UNKNOWN
            continue
        h = [x not in ("0", ".") for x in core.split("|")]
        if any(a and b for a, b in zip(mine, h)):
            out.append((pos, ref, alt))
    return out
