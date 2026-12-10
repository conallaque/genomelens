# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A SYNTHETIC gVCF for a diplotype of one CPIC gene, written from CPIC's own allele definitions (`data/pgx_definitions/allele_definitions.json`); invented values, NO real person.

`synthetic_reader(tmp_path, gene, hap1, hap2)` writes the records a DRAGEN-style caller would write for a genome whose two copies are the named alleles: a reference block over every
defining position the genome matches GRCh38 at, a variant record (`ALT,<NON_REF>`) where it differs, and, at a site CPIC writes as an insertion, deletion or repeat count, the
minimal record that turns GRCh38's local sequence into the allele's (anchored one base to the left, as callers write them). It returns an `EvidenceReader` on the result.
"""
from __future__ import annotations

from pathlib import Path

import pysam

from pgx import definition_calls as C

_HDR = (
    "##fileformat=VCFv4.2\n{contigs}"
    '##INFO=<ID=END,Number=1,Type=Integer,Description="End">\n##INFO=<ID=MinDP,Number=1,Type=Integer,Description="Min DP">\n'
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">\n'
    '##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">\n##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Phase set">\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allelic depths">\n'
    '##FILTER=<ID=PASS,Description="All filters passed">\n##FILTER=<ID=LowQual,Description="Low quality">\n'
    "##source=DRAGEN\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n"
)


def _letter(gene: str, allele: str, pos: int, default: str) -> str:
    for part in allele.split(" + "):                       # "A + B": one chromosome carrying two single-variant alleles
        for s in C.genes()[gene]["alleles"][part]["sites"]:
            if s["position"] == pos and len(s["allele"]) == 1 and s["allele"] in "ACGT":
                return s["allele"]
    return default


def _sequence_haps(gene: str, pos: int, haps: tuple[str, str]) -> list[str]:
    g = C.genes()[gene]
    w = g["reference_windows"][str(pos)]
    ref_name = next(n for n, a in g["alleles"].items() if a["reference"])
    ref_sites = {s.get("name"): s["allele"] for s in g["alleles"][ref_name]["sites"] if s["position"] == pos}
    ref_text = {s["position"]: s["allele"] for s in g["alleles"][ref_name]["sites"]}[pos]
    out = []
    for h in haps:
        site = next((x for part in h.split(" + ") for x in g["alleles"][part]["sites"] if x["position"] == pos), None)      # "A + B": one chromosome carrying two single-variant alleles
        text = site["allele"] if site else ref_text
        got = C._edit(w["seq"], pos - w["start"], text, ref_sites.get(site.get("name") if site else None, ref_text))
        assert got, (gene, h, pos, text)
        out.append(next((x for x in sorted(got) if x != w["seq"]), w["seq"]))     # CPIC writes "3 or 4 copies" for NUDT15 *3: a genome carries the one that differs from GRCh38
    return out


def _local_record(chrom: str, start: int, ref_seq: str, haps: list[str]) -> tuple[str, int, int]:
    """The minimal VCF record (one anchor base left of the first difference) for two haplotype sequences against the reference window."""
    pre = 0
    while all(len(x) > pre and x[pre] == ref_seq[pre] for x in haps) and pre < len(ref_seq):
        pre += 1
    suf = 0
    while all(len(x) - suf > pre and x[-1 - suf] == ref_seq[-1 - suf] for x in haps) and len(ref_seq) - suf > pre:
        suf += 1
    a = max(pre - 1, 0)
    ref = ref_seq[a:len(ref_seq) - suf]
    alts = []
    gt = []
    for x in haps:
        alt = x[a:len(x) - suf]
        if alt == ref:
            gt.append(0)
            continue
        if alt not in alts:
            alts.append(alt)
        gt.append(alts.index(alt) + 1)
    while a > 0 and all(x[-1] == ref[-1] for x in alts):
        ref, alts = ref_seq[a - 1] + ref[:-1], [ref_seq[a - 1] + x[:-1] for x in alts]      # left-normalize, as callers write an insertion or deletion
        a -= 1
    row = f"{chrom}\t{start + a}\t.\t{ref}\t{','.join([*alts, '<NON_REF>'])}\t50\tPASS\t.\tGT:DP:GQ:AD\t{'/'.join(map(str, gt))}:30:60:" + ",".join(["15"] * (len(alts) + 2))
    return row, start + a, len(ref)


def synthetic_reader(tmp_path: Path, gene: str, hap1: str, hap2: str, name: str = "syn", extra: list[tuple[int, str, str, str]] | None = None, skip: set[int] | None = None, rewrite: dict[int, tuple[str, str]] | None = None):
    from core.evidence import EvidenceReader
    g = C.genes()[gene]
    chrom = "chr" + g["chrom"]
    rows: list[tuple[int, str]] = []
    covered: set[int] = set()
    windows = {int(p): w for p, w in (g.get("reference_windows") or {}).items()}
    for p, w in sorted(windows.items()):
        haps = _sequence_haps(gene, p, (hap1, hap2))
        if haps[0] == w["seq"] and haps[1] == w["seq"]:
            rows.append((p, f"{chrom}\t{p}\t.\t{w['seq'][p - w['start']]}\t<NON_REF>\t.\tPASS\tEND={p};MinDP=30\tGT:DP:GQ\t0/0:30:99"))
            covered.add(p)             # the site itself only: other defining positions inside the window get their own records
        else:
            row, at, span = _local_record(chrom, w["start"], w["seq"], haps)
            rows.append((at, row))
            covered |= set(range(at, at + span))
    positions = sorted({s["position"] for a in g["alleles"].values() for s in a["sites"]} - covered)
    for p in positions:
        base = g["grch38_reference"][str(p)]
        letters = [_letter(gene, h, p, base) for h in (hap1, hap2)]
        letters = [(base if x not in "ACGT" else x) for x in letters]
        alts = sorted({x for x in letters if x != base})
        if not alts:
            rows.append((p, f"{chrom}\t{p}\t.\t{base}\t<NON_REF>\t.\tPASS\tEND={p};MinDP=30\tGT:DP:GQ\t0/0:30:99"))
        else:
            gt = "/".join(str(0 if x == base else alts.index(x) + 1) for x in letters)
            rows.append((p, f"{chrom}\t{p}\t.\t{base}\t{','.join([*alts, '<NON_REF>'])}\t50\tPASS\t.\tGT:DP:GQ:AD\t{gt}:30:60:" + ",".join(["15"] * (len(alts) + 2))))
    for p, ref, alt, gt in extra or []:      # records at positions that define no allele (common variants nearby): (position, REF, ALT, genotype)
        rows.append((p, f"{chrom}\t{p}\t.\t{ref}\t{alt},<NON_REF>\t50\tPASS\t.\tGT:DP:GQ:AD\t{gt}:30:60:15,15,0"))
    rows = [r for r in rows if r[0] not in (skip or set())]      # positions the callset says nothing about (no record, no reference block)
    rows = [(q, row.replace(*rewrite[q]) if rewrite and q in rewrite else row) for q, row in rows]      # one position's depth, quality or filter changed: {position: (old text, new text)}
    top = max(r[0] for r in rows) + 100000
    raw = tmp_path / f"{name}.vcf"
    raw.write_text(_HDR.format(contigs=f"##contig=<ID={chrom},length={top}>\n") + "\n".join(r for _p, r in sorted(rows, key=lambda x: x[0])) + "\n")
    gz = str(raw) + ".gz"
    pysam.tabix_compress(str(raw), gz, force=True)
    pysam.tabix_index(gz, preset="vcf", force=True)
    return EvidenceReader(gz, "GRCh38")
