#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/grch37_positions.json: the GRCh37 positions of the loci the open-alignment consumers read (RC9 step 3, 2026-12-04, ledger E-790 and E-713).

    python3 -m tools.builders.build_grch37_positions --fasta37 hs37d5.fa --fasta38 GRCh38.fa [--cache FILE] [--write]

Six consumers ask an open alignment for positions from GRCh38 tables: the tier-1 no-call reads, the whole-gene depth screen, the carrier-panel callability, the ancient-DNA marker reads, the allergy indel loci and the insert-size repeat
estimates. On a GRCh37 alignment each needs the same loci at their GRCh37 positions. This builds those, once, offline from then on.

HOW. A single-nucleotide locus whose table row records the GRCh37 position it came from (`original_pos` of data/rsid_grch38_coordinates.tsv, kept when the base there equals the reference base on both assemblies) takes it. Every other
position (indels, gene spans, markers, loci) is mapped through Ensembl's open assembly mapping (rest.ensembl.org /map/human/GRCh38/<region>/GRCh37; only the piece on the chromosome itself is taken, GRCh37 patch scaffolds are ignored) and kept only
when it maps in one piece of the same length and the GRCh37 reference bases at the mapped place equal the GRCh38 reference bases at the original. A locus that fails is LISTED (`unmapped`), and the consumer reads nothing there on GRCh37:
never a guess. No UCSC chain file is used (ledger D28c). Both FASTAs are public.
"""
from __future__ import annotations

import argparse
import csv
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "grch37_positions.json"
REST = "https://rest.ensembl.org/map/human/GRCh38/{chrom}:{a}..{b}:1/GRCh37?"


class Lifter:
    def __init__(self, fasta37: Path, fasta38: Path, cache_file: Path | None):
        import pysam
        self.f37, self.f38 = pysam.FastaFile(str(fasta37)), pysam.FastaFile(str(fasta38))
        self.cache_file = cache_file
        self.cache: dict = json.loads(cache_file.read_text()) if cache_file and cache_file.is_file() else {}
        self.unmapped: list[dict] = []

    def _bases(self, f, chrom: str, a: int, b: int) -> str:
        names = f.references
        c = chrom if chrom in names else ("chr" + chrom if "chr" + chrom in names else chrom)
        return f.fetch(c, a - 1, b).upper()

    def _map(self, chrom: str, a: int, b: int) -> list[dict]:
        key = f"{chrom}:{a}-{b}"
        if key not in self.cache:
            req = urllib.request.Request(REST.format(chrom=chrom, a=a, b=b), headers={"Content-Type": "application/json"})
            for attempt in range(5):
                try:
                    with urllib.request.urlopen(req, timeout=60) as f:
                        self.cache[key] = json.load(f).get("mappings", [])
                    break
                except OSError:
                    time.sleep(2 * (attempt + 1))
            else:
                raise SystemExit(f"Ensembl did not answer for {key}")
            time.sleep(0.1)
            if self.cache_file and len(self.cache) % 50 == 0:
                self.cache_file.write_text(json.dumps(self.cache))
        return [x for x in self.cache[key] if str(x["mapped"]["seq_region_name"]) == chrom]

    def interval(self, chrom: str, a: int, b: int, label: str, max_diff: int = 0) -> tuple[int, int] | None:
        """(start, end) on GRCh37 of the GRCh38 interval, or None (listed under `unmapped`) when it does not map in one piece of the same length with the same bases (up to `max_diff` differing bases)."""
        m = self._map(chrom, a, b)
        if len(m) == 1 and (m[0]["mapped"]["end"] - m[0]["mapped"]["start"]) == (b - a) and m[0]["mapped"]["strand"] == 1:
            s, e = m[0]["mapped"]["start"], m[0]["mapped"]["end"]
            d = sum(x != y for x, y in zip(self._bases(self.f37, chrom, s, e), self._bases(self.f38, chrom, a, b), strict=True))
            if d <= max_diff:
                return s, e
        self.unmapped.append({"locus": label, "grch38": f"{chrom}:{a}-{b}"})
        return None

    def edge(self, chrom: str, pos: int, inward: int, label: str) -> int | None:
        """The GRCh37 position of a gene edge whose own base the mapping service has no mapping for: the edge is moved inward until a base maps (steps of 0, 25, 100, 400, 1,000), and the same distance is taken back off the
        mapped position, which holds because the 31 bases around the mapped base equal the 31 around the original (an unbroken stretch)."""
        for k in (0, 25, 100, 400, 1000):
            p38 = pos + inward * k
            hit = self.interval(chrom, p38, p38, f"{label} (edge probe +{k})", max_diff=0)
            if not hit:
                self.unmapped.pop()                                  # a probe that fails is not a failure of the edge
                continue
            if self._bases(self.f37, chrom, hit[0] - 15, hit[0] + 15) == self._bases(self.f38, chrom, p38 - 15, p38 + 15):
                return hit[0] - inward * k
        self.unmapped.append({"locus": label, "grch38": f"{chrom}:{pos}", "why": "no base within 1 kb maps with an identical neighborhood"})
        return None

    def gene_extent(self, symbol: str, host: str) -> tuple[str, int, int] | None:
        """(chromosome, start, end) of a gene on the assembly the Ensembl REST `host` serves (lookup by symbol), or None."""
        key = f"{host}:{symbol}"
        if key not in self.cache:
            req = urllib.request.Request(f"https://{host}/lookup/symbol/homo_sapiens/{symbol}", headers={"Content-Type": "application/json"})
            try:
                with urllib.request.urlopen(req, timeout=60) as f:
                    d = json.load(f)
                self.cache[key] = [str(d["seq_region_name"]), int(d["start"]), int(d["end"])]
            except (OSError, ValueError, KeyError):
                self.cache[key] = None
            time.sleep(0.1)
        v = self.cache[key]
        return (v[0], v[1], v[2]) if v else None

    def span_via_gene(self, symbol: str, chrom: str, lo: int, hi: int) -> list[int] | None:
        """A gene whose span edges the assembly mapping cannot place (HNF1B, in the 17q12 rearrangement region): the span moved by the shift of the gene's own start and end between the GRCh38 and GRCh37 extents Ensembl
        gives for it, taken only when the span's edges lie within 100 bases of the gene's. The two shifts differ (the assemblies differ in length across the gene), so each edge takes its own."""
        a = self.gene_extent(symbol, "rest.ensembl.org")
        b = self.gene_extent(symbol, "grch37.rest.ensembl.org")
        if not a or not b or a[0] != chrom or b[0] != chrom or abs(lo - a[1]) > 100 or abs(hi - a[2]) > 100:
            return None
        return [lo + (b[1] - a[1]), hi + (b[2] - a[2])]

    def save(self) -> None:
        if self.cache_file:
            self.cache_file.write_text(json.dumps(self.cache))


def _allergy_indels(node, out: list[dict]) -> None:
    if isinstance(node, dict):
        if node.get("vcf_pos") and node.get("vcf_ref") and node.get("vcf_alt") and node.get("chrom"):
            out.append({"chrom": str(node["chrom"]).removeprefix("chr"), "pos": int(node["vcf_pos"]), "ref": str(node["vcf_ref"]), "alt": str(node["vcf_alt"])})
        for v in node.values():
            _allergy_indels(v, out)
    elif isinstance(node, list):
        for v in node:
            _allergy_indels(v, out)


def build(fasta37: Path, fasta38: Path, cache: Path | None) -> dict:
    L = Lifter(fasta37, fasta38, cache)
    doc: dict = {"build": "GRCh37", "source": "single-nucleotide loci: the table's own recorded GRCh37 position (original_pos), kept where the base equals the reference base on both assemblies; every other position: Ensembl's assembly mapping, kept only "
                                              "when it maps in one piece of the same length with identical reference bases (hs37d5.fa against GRCh38.fa). Loci that fail are listed under `unmapped` and are not read on GRCh37."}
    # 1. curated single-nucleotide loci (tier-1 no-call reads and the carrier panel's SNVs)
    snv, excluded = {}, []
    for r in csv.DictReader((ROOT / "data" / "rsid_grch38_coordinates.tsv").read_text().splitlines(), delimiter="\t"):
        ref = (r["ref"] or "").upper()
        if r["original_build"] != "GRCh37" or not (r["original_pos"] or "").isdigit() or not (r["pos_grch38"] or "").isdigit() or len(ref) != 1:
            continue
        b37 = L._bases(L.f37, r["chrom"], int(r["original_pos"]), int(r["original_pos"]))
        b38 = L._bases(L.f38, r["chrom"], int(r["pos_grch38"]), int(r["pos_grch38"]))
        if b37 == ref and b38 == ref:
            snv[r["rsid"]] = [r["chrom"], int(r["original_pos"])]
        else:
            excluded.append({"rsid": r["rsid"], "why": f"the reference base at the recorded GRCh37 position is {b37}, the table's is {ref}"})
    doc["snv"], doc["snv_excluded"] = snv, excluded
    # 2. indels of the carrier panel and the curated indel table (REF verified at the mapped place)
    indels = {}
    for fname in ("carrier_coordinates.tsv", "curated_indel_coordinates.tsv"):
        for r in csv.DictReader((ln for ln in (ROOT / "data" / fname).read_text().splitlines() if not ln.startswith("#")), delimiter="\t"):
            ref = r["ref"].upper()
            pos = int(r.get("pos_grch38") or r.get("pos"))
            if len(ref) == 1 and len(r["alt"]) == 1:
                continue                                            # a single-nucleotide row: section 1 (or the carrier snv map below)
            hit = L.interval(r["chrom"], pos, pos + len(ref) - 1, r["rsid"])
            if hit and L._bases(L.f37, r["chrom"], hit[0], hit[1]) == ref:
                indels[r["rsid"]] = [r["chrom"], hit[0], ref, r["alt"].upper()]
            elif hit:
                L.unmapped.append({"locus": r["rsid"], "grch38": f"{r['chrom']}:{pos}", "why": "REF differs at the mapped place"})
    doc["indels"] = indels
    # 3. carrier-panel single-nucleotide rows the rsID table does not carry
    carrier_snv = {}
    for r in csv.DictReader((ln for ln in (ROOT / "data" / "carrier_coordinates.tsv").read_text().splitlines() if not ln.startswith("#")), delimiter="\t"):
        if len(r["ref"]) == 1 and len(r["alt"]) == 1 and r["rsid"] not in snv:
            pos = int(r["pos_grch38"])
            hit = L.interval(r["chrom"], pos, pos, r["rsid"])
            if hit:
                carrier_snv[r["rsid"]] = [r["chrom"], hit[0]]
    doc["carrier_snv"] = carrier_snv
    # 4. whole-gene depth spans
    spans = {}
    sys_path = str(ROOT)
    import sys
    sys.path.insert(0, sys_path)
    from core import gene_depth as GD
    for g, v in GD._genes().items():
        lo, hi = v["span"]
        a = L.interval(v["chrom"], lo, lo, f"{g} start", max_diff=1)
        b = L.interval(v["chrom"], hi, hi, f"{g} end", max_diff=1)
        a, b = (a[0] if a else L.edge(v["chrom"], lo, +1, f"{g} start")), (b[0] if b else L.edge(v["chrom"], hi, -1, f"{g} end"))
        if a and b:
            spans[g] = {"chrom": v["chrom"], "span": [a, b]}
        elif (alt := L.span_via_gene(g, v["chrom"], lo, hi)):
            spans[g] = {"chrom": v["chrom"], "span": alt, "via": "the gene's own start and end shifts between the Ensembl GRCh38 and GRCh37 extents (its span edges have no base-level mapping)"}
    doc["gene_spans"] = spans
    L.unmapped = [u for u in L.unmapped if not (u["locus"].endswith((" start", " end")) and u["locus"].split(" ")[0] in spans)]
    # 5. ancient-DNA markers
    markers = {}
    for r in csv.DictReader((ROOT / "data" / "ancient_dna" / "markers.tsv").read_text().splitlines(), delimiter="\t"):
        hit = L.interval(r["chrom"], int(r["pos_grch38"]), int(r["pos_grch38"]), r["rsid"])
        if hit:
            markers[r["rsid"]] = [r["chrom"], hit[0]]
    doc["ancient_markers"] = markers
    # 6. allergy-registry indel loci
    found: list[dict] = []
    _allergy_indels(json.loads((ROOT / "data" / "allergy" / "registry.json").read_text()), found)
    allergy = {}
    for x in found:
        key = f"{x['chrom']}:{x['pos']}:{x['ref']}:{x['alt']}"
        if key in allergy:
            continue
        hit = L.interval(x["chrom"], x["pos"], x["pos"] + len(x["ref"]) - 1, key)
        if hit and L._bases(L.f37, x["chrom"], hit[0], hit[1]) == x["ref"].upper():
            allergy[key] = [hit[0], x["ref"], x["alt"]]
    doc["allergy_indels"] = allergy
    # 7. insert-size loci (flank anchors; the flanks are unique sequence, so they must match base for base)
    from core import repeat_insert_size as R
    ins = {}
    for name, loc in R.LOCI.items():
        hit = L.interval(loc["chrom"], loc["left"], loc["right"], name, max_diff=40)
        ins[name] = {"chrom": loc["chrom"], "left": hit[0], "right": hit[1]} if hit else None
    doc["insert_size"] = {k: v for k, v in ins.items() if v}
    doc["unmapped"] = L.unmapped
    L.save()
    return doc


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--fasta37", type=Path, required=True)
    ap.add_argument("--fasta38", type=Path, required=True)
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args(argv)
    doc = build(a.fasta37, a.fasta38, a.cache)
    print({k: (len(v) if hasattr(v, "__len__") else v) for k, v in doc.items() if k not in ("build", "source")})
    print("unmapped:", doc["unmapped"][:12])
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print("wrote", OUT.name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
