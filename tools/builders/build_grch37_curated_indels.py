#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Put every curated indel row of the tier-1 table on GRCh37 (RC9, 2026-12-06, ledger E-947).

    python3 -m tools.builders.build_grch37_curated_indels --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

The tier-1 table lists 12 curated indels (CFTR F508del, W1282X and N1303K, SMPD1 R608del, CHEK2 1100delC, GJB2 35delG and 167delT, BRCA1 5382insC, NOD2 1007fs, MMP1 1G/2G, ACE I/D, CCR5 delta32) and the ABO O insertion, which has its own GRCh37 rule. On a GRCh37 callset
the rows need a GRCh37 coordinate in the VCF's own spelling (an anchored REF and ALT). This writes `curated_indels` in data/grch37_positions.json: for each rsID, [chrom, GRCh37 position, REF, ALT], taken from the tables already lifted (`indels`, `indel_estimates`, the ACE junctions) and,
where there is none, lifted here through Ensembl's open assembly mapping with 40 bases of flank each side identical on both assemblies, which makes the event's reference sequence the same on both. A row that does not lift is listed under `curated_indels_unmapped` and the program says it was
not read on GRCh37, never leaves it out. The reference bases the event covers are checked against hs37d5 for every row.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

from tools.builders.build_grch37_positions import OUT, Lifter

ROOT = Path(__file__).resolve().parents[2]
FLANK = 40
ABO_O_INSERTION = "rs8176719"          # an SPDI insertion with its own GRCh37 rule (`core.genome_input._spdi_insertion_dose`)


def curated_indel_rsids() -> dict:
    """{rsID: canonical-registry coordinate} of the rows of data/snp_database.json whose registry alleles change the length."""
    from core.rsid_coordinates import canonical_first
    db = json.loads((ROOT / "data" / "snp_database.json").read_text())
    out = {}
    for rs, c in canonical_first():
        if rs not in db or rs == ABO_O_INSERTION or not c.chrom or not c.pos:
            continue
        ref, alts = str(c.ref or ""), [a for a in str(c.alt or "").split(",") if a]
        if any(len(a) != len(ref) for a in alts) or (not alts and len(ref) > 1):          # a deletion with an empty ALT counts (N1303K's registry row)
            out.setdefault(rs, c)
    return out


def build(L: Lifter, doc: dict) -> tuple[dict, list[dict]]:
    out: dict = {}
    miss: list[dict] = []
    est = {v["rsid"]: v for v in (doc.get("indel_estimates") or {}).values()}
    ace = doc.get("ace")
    for rs, c in sorted(curated_indel_rsids().items()):
        have = (doc.get("indels") or {}).get(rs)
        if have:
            out[rs] = list(have)
        elif rs in est:
            e = est[rs]
            out[rs] = [str(e["chrom"]), int(e["pos"]), e["ref"], e["alt"]]
        elif rs == "rs1799752" and ace:                                         # ACE I/D: the registry's REF spans the two Alu junctions, which the E-794 lift placed (40 bases of flank identical)
            out[rs] = [str(ace["chrom"]), int(min(ace["left"], ace["right"])), str(c.ref), str(c.alt).split(",")[0]]
        else:
            ref = str(c.ref or "")
            alt = (str(c.alt or "").split(",")[0]) or ref[:1]
            hit = L.interval(str(c.chrom), int(c.pos) - FLANK, int(c.pos) + len(ref) - 1 + FLANK, f"curated indel {rs}")
            if hit:
                out[rs] = [str(c.chrom), hit[0] + FLANK, ref, alt]
        if rs not in out:
            miss.append({"rsid": rs, "why": "the event with 40 bases of flank does not map in one piece with identical bases"})
            continue
        chrom, pos, ref, _alt = out[rs]
        seen = L._bases(L.f37, chrom, int(pos), int(pos) + len(ref) - 1)
        if seen != ref.upper():
            miss.append({"rsid": rs, "why": f"hs37d5 has {seen} where the record's REF is {ref}"})
            out.pop(rs)
    return out, miss


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--fasta37", required=True)
    ap.add_argument("--fasta38", required=True)
    ap.add_argument("--cache")
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    L = Lifter(Path(a.fasta37), Path(a.fasta38), Path(a.cache) if a.cache else None)
    doc = json.loads(OUT.read_text())
    new, miss = build(L, doc)
    L.save()
    print(json.dumps(new, indent=1), "\nnot lifted:", miss)
    if a.write:
        doc["curated_indels"], doc["curated_indels_unmapped"] = new, miss
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
