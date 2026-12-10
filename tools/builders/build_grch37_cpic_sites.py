#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Lift the CPIC defining positions to GRCh37 (RC9, 2026-12-05; the per-build resolver for the CPIC allele definitions).

    python3 -m tools.builders.build_grch37_cpic_sites --definitions data/cpic_cc0/allele_definitions.json --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

`pgx/drug_phenotypes.py` (and any named-diplotype caller built on the same definitions file) asks a callset at each gene's defining positions, which the definitions file writes on GRCh38. For every (gene, GRCh38 position) in the
file this finds the same site on GRCh37 through Ensembl's open assembly mapping and checks it against both assemblies: the 20 bases around it on GRCh37 (the site's own base may differ: its hs37d5 base is recorded) must equal the GRCh38 ones (`strand` 1) or their reverse complement (`strand` -1, a segment
assembled on the opposite strand: its letters are complemented between builds). A site that maps in several pieces, onto another chromosome, or whose flanks match neither way is LISTED under `unmapped` and has no entry, so `core.position_resolver.cpic_site`
returns None for it and the caller reads nothing there. Each entry carries the hs37d5 reference base. The gene's chromosome is the definitions file's (`gene_chrom`, else `pgx.drug_phenotypes.CHROM`). The definitions file itself is not edited.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from tools.builders.build_grch37_positions import OUT, Lifter

K = 10
_RC = str.maketrans("ACGT", "TGCA")


def _rev(s: str) -> str:
    return s.translate(_RC)[::-1]


def sites_of(defs: dict, chroms: dict[str, str]) -> dict[str, tuple[str, set[int]]]:
    out = {}
    for gene, v in defs["genes"].items():
        ps = {int(s["position"]) for a in v["alleles"].values() for s in a.get("sites", [])} | {int(k) for k in (v.get("grch38_reference") or {})}
        out[gene] = (str(v.get("chrom") or chroms[gene]), ps)
    return out


def windows_of(defs: dict) -> dict[str, dict[str, dict]]:
    """gene -> {position: window} for the multi-base sites (indels, repeat counts): the window is GRCh38 plus-strand sequence, so such a site lifts only if its whole window lifts with equal bases."""
    return {g: dict(v.get("reference_windows") or {}) for g, v in defs["genes"].items()}


def lift(L: Lifter, chrom: str, pos: int, label: str) -> dict | None:
    m = L._map(chrom, pos, pos)
    if len(m) != 1:
        L.unmapped.append({"locus": label, "grch38": f"{chrom}:{pos}", "why": f"{len(m)} mapped pieces"})
        return None
    mp = m[0]["mapped"]
    p37, strand = int(mp["start"]), int(mp["strand"])
    w38 = L._bases(L.f38, chrom, pos - K, pos + K)
    w37 = L._bases(L.f37, chrom, p37 - K, p37 + K)
    # the 20 bases AROUND the site must agree; the site's own base may differ between the assemblies (the GRCh37 reference can carry the other allele there, as at CYP3A5 rs776746): its hs37d5 base is recorded as `ref37`
    around = lambda w: w[:K] + w[K + 1:]  # noqa: E731
    if strand == 1 and around(w37) == around(w38):
        return {"pos37": p37, "ref37": w37[K], "strand": 1}
    if strand == -1 and around(w37) == around(_rev(w38)):
        return {"pos37": p37, "ref37": w37[K], "strand": -1}
    L.unmapped.append({"locus": label, "grch38": f"{chrom}:{pos}", "why": f"flanks differ (strand {strand})"})
    return None


def lift_window(L: Lifter, chrom: str, start: int, seq: str, label: str) -> dict | None:
    hit = L.interval(chrom, start, start + len(seq) - 1, label)       # one piece, same strand, identical bases
    return {"start37": hit[0], "length": len(seq)} if hit else None


def build(L: Lifter, defs: dict, chroms: dict[str, str]) -> dict:
    out: dict = {}
    wins = windows_of(defs)
    for gene, (chrom, ps) in sites_of(defs, chroms).items():
        out[gene] = {"chrom": chrom, "sites": {}}
        for p in sorted(ps):
            e = lift(L, chrom, p, f"{gene} {p}")
            w = wins.get(gene, {}).get(str(p))
            if e and w:                                  # a multi-base site needs its window: without it the site is not served
                lw = lift_window(L, chrom, int(w["start"]), str(w["seq"]), f"{gene} {p} window")
                if not lw:
                    e = None
                else:
                    e["window"] = lw
            if e:
                out[gene]["sites"][str(p)] = e
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--definitions", required=True, nargs="+", help="one or more definitions files (genes are merged)")
    ap.add_argument("--fasta37", required=True)
    ap.add_argument("--fasta38", required=True)
    ap.add_argument("--cache")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    chroms = __import__("pgx.drug_phenotypes", fromlist=["CHROM"]).CHROM
    L = Lifter(Path(a.fasta37), Path(a.fasta38), Path(a.cache) if a.cache else None)
    res: dict = {}
    for path in a.definitions:
        res.update(build(L, json.loads(Path(path).read_text()), chroms))
    L.save()
    n = {g: (len(v["sites"]), sum(1 for e in v["sites"].values() if e["strand"] == -1)) for g, v in res.items()}
    print(json.dumps(n), "\nunmapped:", L.unmapped)
    if a.write:
        doc = json.loads(OUT.read_text())
        doc["cpic_sites"] = res
        doc["cpic_unmapped"] = [u for u in L.unmapped]
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
