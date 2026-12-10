#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build the table that places PharmCAT's GRCh38 positions on GRCh37, with both reference bases, so a GRCh37 file can get the PharmCAT second opinion (2026-12-06).

WHY. PharmCAT reads GRCh38 only. The author approved (12-06, "Yes, add it") lifting PharmCAT's own positions, and only them, from a GRCh37 file to GRCh38 and running
PharmCAT on the result; GenomeLens's own calls are untouched. When a report is made, no chain file and no GRCh37 genome are read: this table holds what the lift needs.

SOURCES, public and read as data: PharmCAT v3.4.0's `pharmcat_positions.vcf` (the positions it reads, GRCh38); the UCSC `hg38ToHg19.over.chain.gz` (the chain behind
the D28 lift, `tools/builders/build_grch37_gene_lift.py`); the GRCh38 genome the program installs and a GRCh37 genome (hs37d5) for the reference bases. Each file's size
and SHA-256 are written in the output's header.

THE RULES, the D28 lift's, each fail-closed (a position that cannot be placed is written "not_lifted" with its reason and is never guessed):
  * the position's GRCh38 bases must lie in one block of a chain whose query is the same chromosome of GRCh37 on the same strand;
  * the GRCh37 stretch is then resolved by the D28 rule (`resolve`): the highest-scoring chain wins, chains of equal score that disagree leave it out, and the stretch
    must move back to exactly the GRCh38 position it came from;
  * an insertion or deletion (REF or an ALT longer than one base) is lifted only when its reference sequence is the same in both builds, because its allele strings are
    then the same; a single base may differ, and the table says so (`ref_differs`): at such a site a GRCh37 reference call is the GRCh38 alternate allele.

Run:  python3 -m tools.builders.build_grch37_pharmcat_lift --positions .../pharmcat_positions.vcf --chain hg38ToHg19.over.chain.gz --grch38 GRCh38.fa --grch37 hs37d5.fa [--check]
"""
from __future__ import annotations

import argparse
import datetime
import gzip
import hashlib
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
sys.path.insert(0, str(ROOT))

from tools.builders.build_grch37_gene_lift import (  # noqa: E402  (the D28 rule and the repository's one chain reader, which it imports)
    CHAIN_URL,
    read_blocks,
    resolve,
)

OUT = ROOT / "data" / "pharmcat" / "lift_grch37_pharmcat_positions.tsv.gz"
COLUMNS = ("chrom", "pos38", "ref38", "alts", "rsid", "gene", "pos37", "ref37", "state", "ref_differs", "reason")


def _sha(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def read_positions(path: Path) -> list[dict]:
    """PharmCAT's positions: one row per (chromosome, position, REF), its ALTs joined (the file repeats a position once per ALT in places)."""
    rows: dict[tuple, dict] = {}
    with open(path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            c = line.rstrip("\n").split("\t")
            gene = next((kv[3:] for kv in c[7].split(";") if kv.startswith("PX=")), "")
            key = (c[0], int(c[1]), c[3])
            r = rows.setdefault(key, {"chrom": c[0], "pos38": int(c[1]), "ref38": c[3], "alts": [], "rsid": c[2], "gene": gene})
            for a in c[4].split(","):
                if a not in r["alts"] and a != ".":
                    r["alts"].append(a)
    return sorted(rows.values(), key=lambda r: (len(r["chrom"]), r["chrom"], r["pos38"]))


def place(row: dict, by_target: dict, by_query: dict) -> tuple[int | None, str]:
    """(GRCh37 1-based position, "") or (None, why not)."""
    name, p0, n = row["chrom"], row["pos38"] - 1, len(row["ref38"])
    cover = [b for b in by_target.get(name, []) if b.t_start <= p0 and p0 + n <= b.t_end]
    if not cover:
        return None, "no chain block holds these GRCh38 bases"
    best = max(b.score for b in cover)
    top = [b for b in cover if b.score == best]
    if any(b.q_name != name or b.q_strand != "+" for b in top):
        return None, "the best chain is on another chromosome or the other strand"
    q0s = {p0 - b.t_start + b.q_start for b in top}
    if len(q0s) != 1:
        return None, "chains of equal score disagree"
    q0 = q0s.pop()
    segs, _ = resolve(by_query.get(name, []), name[3:], q0, q0 + n)
    if len(segs) != 1 or segs[0][0] != q0 or segs[0][1] != q0 + n or q0 + segs[0][2] != p0:
        return None, "the GRCh37 stretch does not move back to this one GRCh38 position"
    return q0 + 1, ""


def build(positions: Path, chain: Path, grch38: Path, grch37: Path) -> list[dict]:
    import pysam
    blocks = read_blocks(chain, target=None, query=None)
    by_target: dict = {}
    by_query: dict = {}
    for b in blocks:
        by_target.setdefault(b.t_name, []).append(b)
        by_query.setdefault(b.q_name, []).append(b)
    f38, f37 = pysam.FastaFile(str(grch38)), pysam.FastaFile(str(grch37))
    n38 = lambda c: c if c in f38.references else c[3:]          # noqa: E731  (the program's GRCh38 names contigs without "chr")
    n37 = lambda c: c[3:] if c[3:] in f37.references else c      # noqa: E731
    out = []
    for r in read_positions(positions):
        r = {**r, "pos37": None, "ref37": "", "state": "not_lifted", "ref_differs": False, "reason": ""}
        got38 = f38.fetch(n38(r["chrom"]), r["pos38"] - 1, r["pos38"] - 1 + len(r["ref38"])).upper()
        if got38 != r["ref38"].upper():
            r["reason"] = f"PharmCAT's REF {r['ref38']} is not the GRCh38 base {got38}"
            out.append(r)
            continue
        pos37, why = place(r, by_target, by_query)
        if pos37 is None:
            r["reason"] = why
            out.append(r)
            continue
        ref37 = f37.fetch(n37(r["chrom"]), pos37 - 1, pos37 - 1 + len(r["ref38"])).upper()
        indel = len(r["ref38"]) > 1 or any(len(a) != 1 for a in r["alts"])
        r.update(pos37=pos37, ref37=ref37, ref_differs=ref37 != r["ref38"].upper())
        if indel and r["ref_differs"]:
            r["reason"] = "an insertion or deletion whose reference sequence differs between the builds"
        else:
            r["state"] = "lifted"
        out.append(r)
    return out


def render(rows: list[dict], sources: dict[str, Path], built: str) -> bytes:
    head = ["# PharmCAT v3.4.0's GRCh38 positions placed on GRCh37, with both reference bases (built by tools/builders/build_grch37_pharmcat_lift.py, the D28 lift rules).",
            f"# Chain: {CHAIN_URL}. Built {built}."]
    head += [f"# {k}: {p.name}, {p.stat().st_size:,} bytes, SHA-256 {_sha(p)}" for k, p in sources.items()]
    head += ["# 1-based positions. state lifted: the GRCh37 position holds the same stretch; ref_differs 1: the single reference base differs (a GRCh37 reference call is the GRCh38 alternate there).",
             "\t".join(COLUMNS)]
    body = ["\t".join([r["chrom"], str(r["pos38"]), r["ref38"], ",".join(r["alts"]), r["rsid"], r["gene"], str(r["pos37"] or ""), r["ref37"], r["state"],
                       "1" if r["ref_differs"] else "0", r["reason"]]) for r in rows]
    return gzip.compress(("\n".join(head + body) + "\n").encode(), mtime=0)


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    for a in ("positions", "chain", "grch38", "grch37"):
        ap.add_argument(f"--{a}", type=Path, required=True)
    ap.add_argument("--out", type=Path, default=OUT)
    ap.add_argument("--built", default=datetime.date.today().isoformat())
    ap.add_argument("--check", action="store_true", help="compare with the file at --out instead of writing it; exit 1 when they differ")
    a = ap.parse_args(argv)
    rows = build(a.positions, a.chain, a.grch38, a.grch37)
    data = render(rows, {"PharmCAT positions": a.positions, "GRCh38 genome": a.grch38, "GRCh37 genome": a.grch37}, a.built)
    if a.check:
        same = a.out.is_file() and gzip.decompress(a.out.read_bytes()).split(b"\n", 2)[2:] == gzip.decompress(data).split(b"\n", 2)[2:]
        print("up to date" if same else "differs", a.out)
        return 0 if same else 1
    a.out.parent.mkdir(parents=True, exist_ok=True)
    a.out.write_bytes(data)
    n = {s: sum(1 for r in rows if r["state"] == s) for s in ("lifted", "not_lifted")}
    print(f"wrote {a.out.relative_to(ROOT)}: {len(rows)} positions, {n['lifted']} lifted ({sum(r['ref_differs'] for r in rows)} with a different reference base), {n['not_lifted']} not lifted")
    return 0


if __name__ == "__main__":
    sys.exit(main())
