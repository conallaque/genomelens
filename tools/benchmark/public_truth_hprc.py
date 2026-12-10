# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GBA1/GBAP1 and HBA2/HBA1 copy numbers from HPRC release-2 assemblies, as truth for the read-based paralog readers (lane E, T1 stage 2, 2026-12-04).

    python3 -m tools.benchmark.public_truth_hprc --align SAMPLE --minimap2 PATH --cache DIR [--ref FASTA]
    python3 -m tools.benchmark.public_truth_hprc --reader SAMPLE --ref GRCh38.fa --cram-urls cram_urls.json --cache DIR
    python3 -m tools.benchmark.public_truth_hprc --score --cache DIR [--out FILE]

PUBLIC DATA ONLY (HPRC release 2 hifiasm assemblies, one per haplotype; open data). One sample at a time: each haplotype's assembly (~0.9 GB, plain gzip) is downloaded, GRCh38
query windows are aligned to it with minimap2 (`-x asm20`), the small PAF hit list is kept and the download deleted. Truth copy numbers are the number of assembly locations,
over both haplotypes, where a query window aligns over at least 90% of its length at 95% identity or better:

  HBA   the 1,741 bp block HBA2 and HBA1 share (chr16:171,989-173,729): copies of the duplicated unit (the reader's `total_cn`)
  GBA1  GBA1's own half (chr1:155,238,000-155,245,500)                  : GBA1 copies (the reader's `gene_cn`)
  GBAP1 GBAP1's own half (chr1:155,216,600-155,219,500)                 : GBAP1 copies (the reader's `paralog_cn`)

A recombinant allele that carries one gene's half beside the other's block shows up as a copy count that differs between the two own-half queries; it is reported, not interpreted.
"""
from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import urllib.request
from pathlib import Path

QUERIES = {"HBA_block": ("chr16", 171989, 173729), "GBA1_own": ("chr1", 155238000, 155245500), "GBAP1_own": ("chr1", 155216600, 155219500),
           "GBA_shared_gene": ("chr1", 155233627, 155236739)}
MIN_COVERAGE = 0.90
MIN_IDENTITY = 0.95
INDEX_URL = "https://raw.githubusercontent.com/human-pangenomics/hprc_intermediate_assembly/main/data_tables/assemblies_release2_v1.0.index.csv"
S3 = "https://s3-us-west-2.amazonaws.com/human-pangenomics"
SAMPLES = ["HG00133", "HG00423", "HG03225", "HG03521", "NA18565", "NA18945", "NA18952", "NA18959", "NA19700"]


def read_window(fasta: Path, chrom: str, start: int, end: int) -> str:
    """1-based inclusive window from an indexed FASTA (the .fai beside it)."""
    for line in (fasta.with_suffix(fasta.suffix + ".fai")).read_text().splitlines():
        name, length, offset, bases, width = line.split("\t")[:5]
        if name == chrom:
            offset, bases, width = int(offset), int(bases), int(width)
            a, b = start - 1, end
            lo = offset + a // bases * width + a % bases
            hi = offset + (b - 1) // bases * width + (b - 1) % bases + 1
            with fasta.open("rb") as h:
                h.seek(lo)
                return h.read(hi - lo).decode().replace("\n", "").upper()
    raise KeyError(chrom)


def write_queries(fasta: Path, out: Path) -> None:
    out.write_text("".join(f">{name}\n{read_window(fasta, *w)}\n" for name, w in QUERIES.items()))


def assembly_urls(sample: str) -> dict[str, tuple[str, str]]:
    with urllib.request.urlopen(INDEX_URL) as r:
        rows = list(csv.DictReader(r.read().decode().splitlines()))
    return {r["haplotype"]: (r["assembly"].replace("s3://human-pangenomics", S3), r["assembly_md5"]) for r in rows if r["sample_id"] == sample}


def parse_paf(lines: list[str]) -> list[dict]:
    hits = []
    for ln in lines:
        f = ln.split("\t")
        if len(f) < 12:
            continue
        qlen, qs, qe, tname, ts, te, matches, blen = int(f[1]), int(f[2]), int(f[3]), f[5], int(f[7]), int(f[8]), int(f[9]), int(f[10])
        hits.append({"query": f[0], "qlen": qlen, "qstart": qs, "qend": qe, "target": tname, "tstart": ts, "tend": te, "identity": matches / blen if blen else 0.0, "strand": f[4]})
    return hits


def count_copies(hits: list[dict]) -> dict[str, int]:
    """Locations per query: hits that cover >= MIN_COVERAGE of the query at >= MIN_IDENTITY, overlapping hits on one target counted once."""
    out = {name: 0 for name in QUERIES}
    for name in QUERIES:
        good = sorted((h for h in hits if h["query"] == name and (h["qend"] - h["qstart"]) >= MIN_COVERAGE * h["qlen"] and h["identity"] >= MIN_IDENTITY), key=lambda h: (h["target"], h["tstart"]))
        last = None
        for h in good:
            if last and last["target"] == h["target"] and h["tstart"] < last["tend"] - 0.5 * (h["tend"] - h["tstart"]):
                continue                                              # the same location seen twice
            out[name] += 1
            last = h
    return out


def align_haplotype(sample: str, hap: str, url: str, md5: str, minimap2: str, queries: Path, cache: Path, threads: int = 6) -> dict:
    work = cache / "hprc" / "work"
    work.mkdir(parents=True, exist_ok=True)
    gz = work / f"{sample}.{hap}.fa.gz"
    subprocess.run(["curl", "-sS", "-L", "--retry", "5", "-C", "-", "-o", str(gz), url], check=True)
    try:
        r = subprocess.run([minimap2, "-x", "asm20", "-c", "--secondary=yes", "-N", "50", "-p", "0.3", "-t", str(threads), str(gz), str(queries)], capture_output=True, text=True, check=True)
        hits = parse_paf(r.stdout.splitlines())
    finally:
        size = gz.stat().st_size if gz.exists() else 0
        gz.unlink(missing_ok=True)
    return {"sample": sample, "haplotype": hap, "assembly_url": url, "assembly_md5_listed": md5, "assembly_bytes": size, "hits": [h for h in hits if h["identity"] >= 0.9], "copies": count_copies(hits)}


def align_sample(sample: str, minimap2: str, cache: Path, ref: Path) -> None:
    out = cache / "hprc"
    out.mkdir(parents=True, exist_ok=True)
    q = out / "queries.fa"
    if not q.exists():
        write_queries(ref, q)
    for hap, (url, md5) in sorted(assembly_urls(sample).items()):
        done = out / f"{sample}.hap{hap}.json"
        if done.exists():
            continue
        done.write_text(json.dumps(align_haplotype(sample, hap, url, md5, minimap2, q, cache), indent=1))
        print(sample, hap, json.loads(done.read_text())["copies"], flush=True)


def reader_sample(sample: str, ref: str, urls: dict, cache: Path) -> None:
    from core.gba_reads import call_gba
    from core.hba_reads import call_hba
    out = cache / "hprc" / f"{sample}.reader.json"
    if out.exists():
        return
    w = cache / "hprc" / "reader-work" / sample
    h, g = call_hba(urls[sample], w / "hba", reference=ref, workers=4), call_gba(urls[sample], w / "gba", reference=ref, workers=4)
    pick = lambda p, *names: None if p is None else {n: getattr(p, n, None) for n in names}   # noqa: E731
    out.write_text(json.dumps({"sample": sample, "hba": {"status": h.status, "reason": h.reason, **(pick(h.pooled, "gene_cn", "paralog_cn", "total_cn") or {})},
                               "gba": {"status": g.status, "reason": g.reason, **(pick(g.pooled, "gene_cn", "paralog_cn", "total_cn") or {})}}, indent=1))
    print(sample, "reader done", flush=True)


def score(cache: Path) -> dict:
    rows = []
    for sample in SAMPLES:
        haps = [json.loads(p.read_text()) for p in sorted((cache / "hprc").glob(f"{sample}.hap*.json"))]
        rp = cache / "hprc" / f"{sample}.reader.json"
        if len(haps) != 2:
            continue
        truth = {k: sum(h["copies"][k] for h in haps) for k in QUERIES}
        row = {"sample": sample, "truth": truth, "per_haplotype": {h["haplotype"]: h["copies"] for h in haps}}
        if rp.exists():
            r = json.loads(rp.read_text())
            row["reader"] = r
            row["hba"] = ("no_call" if r["hba"].get("total_cn") is None else "match" if r["hba"]["total_cn"] == truth["HBA_block"] else "mismatch")
            ok = r["gba"].get("gene_cn") is not None and r["gba"].get("paralog_cn") is not None
            row["gba"] = "no_call" if not ok else "match" if (r["gba"]["gene_cn"], r["gba"]["paralog_cn"]) == (truth["GBA1_own"], truth["GBAP1_own"]) else "mismatch"
        rows.append(row)
    return {"n": len(rows), "rows": rows}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--align"), ap.add_argument("--reader"), ap.add_argument("--minimap2"), ap.add_argument("--cram-urls", type=Path)
    ap.add_argument("--ref"), ap.add_argument("--cache", type=Path, required=True), ap.add_argument("--score", action="store_true"), ap.add_argument("--out", type=Path)
    ap.add_argument("--query-ref", type=Path, default=Path(__import__("os").environ.get("GENOMELENS_PUBLIC_DATA", "~/genomelens-public-data")).expanduser() / "ref-ucsc-b21/GRCh38.chr1_chr7_chr16.ucsc.fa", help="indexed GRCh38 with chr1, chr7 and chr16, UCSC names")
    a = ap.parse_args(argv)
    if a.align:
        align_sample(a.align, a.minimap2, a.cache, a.query_ref)
    elif a.reader:
        reader_sample(a.reader, a.ref, json.loads(a.cram_urls.read_text()), a.cache)
    else:
        s = score(a.cache)
        if a.out:
            a.out.write_text(json.dumps(s, indent=1) + "\n")
        print(json.dumps({r["sample"]: {k: r.get(k) for k in ("truth", "hba", "gba")} for r in s["rows"]}, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
