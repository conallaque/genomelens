#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/gene_detection/paralog_regions.json: where in each registry gene short reads cannot be placed uniquely (ledger E-853, 2026-12-05).

    python3 -m tools.builders.build_gene_detection_paralog_regions --fasta38 GRCh38.fa [--write]

A variant called inside a stretch that the genome carries a second near-identical copy of (NOTCH2 and the NOTCH2NL genes, PMS2 and PMS2CL, ...) can be a read from the other copy. The screen keeps such a call and marks it.

HOW. Every 24-base word of every registry exon window (exon plus flank, GRCh38) is counted over the whole primary assembly (chr1-22, X, Y, M; both strands; a word and its reverse complement are one word). A word seen 2 to 10 times
has at least one other copy; a word seen more often belongs to an interspersed repeat family (Alu, L1) and is not marked, because reads in those are normally anchored by their unique neighbors. A window base is marked when at least half of the words
that start within 75 bases before it to 50 after it have another copy. Exact words only: a paralog that differs every dozen bases or so is not marked, so an absent mark is not a claim that the stretch is unique. Nothing outside the exon windows is scanned. No
mappability track from another source is used (ledger D28c); the assembly is public.
"""
from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "gene_detection"
OUT = DATA / "paralog_regions.json"
K = 24
MAX_COPIES = 10                      # more copies than this: an interspersed repeat family, not a paralog
BEFORE, AFTER = 75, 50               # words starting from `BEFORE` bases before a base to `AFTER` after it vote on it
FRACTION = 0.5
_CODE = np.full(256, 255, dtype=np.uint8)
for i, ch in enumerate("ACGT"):
    _CODE[ord(ch)] = i
    _CODE[ord(ch.lower())] = i


def _words(codes: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """(canonical word per start position, valid flag) for every K-base word of a code array (0-3, 255 for not-ACGT)."""
    n = len(codes) - K + 1
    if n <= 0:
        return np.zeros(0, np.uint64), np.zeros(0, bool)
    bad = (codes > 3).astype(np.int32)
    csum = np.concatenate([[0], np.cumsum(bad)])
    valid = (csum[K:K + n] - csum[:n]) == 0
    c = np.where(codes > 3, 0, codes).astype(np.uint64)
    fwd = np.zeros(n, np.uint64)
    rc = np.zeros(n, np.uint64)
    for j in range(K):
        fwd = (fwd << np.uint64(2)) | c[j:j + n]
        rc = rc | ((np.uint64(3) - c[j:j + n]) << np.uint64(2 * j))
    return np.minimum(fwd, rc), valid


def build(fasta38: Path) -> dict:
    import pysam
    f = pysam.FastaFile(str(fasta38))
    genes = json.loads((DATA / "transcripts.json").read_text())["genes"]
    wins = {}                                         # gene -> [(chrom, lo, hi, seq)]
    for sym, g in genes.items():
        wins[sym] = [(str(g["chrom"]), int(a), int(b), s.upper()) for a, b, s in g["windows"]]
    target_parts, index = [], []                      # index: (gene, window number, first word number, n words)
    for sym, ws in wins.items():
        for wi, (_c, _a, _b, seq) in enumerate(ws):
            w, ok = _words(_CODE[np.frombuffer(seq.encode(), dtype=np.uint8)])
            target_parts.append(w[ok])
            index.append((sym, wi, w, ok))
    targets = np.unique(np.concatenate(target_parts))
    counts = np.zeros(len(targets), np.int64)
    print(f"{len(targets):,} distinct words to count", flush=True)
    chroms = [c for c in f.references if re.fullmatch(r"chr([0-9]+|X|Y|M)", c)]
    CH = 20_000_000
    for chrom in chroms:
        L = f.get_reference_length(chrom)
        start = 0
        while start < L:
            end = min(L, start + CH + K - 1)
            codes = _CODE[np.frombuffer(f.fetch(chrom, start, end).encode(), dtype=np.uint8)]
            w, ok = _words(codes)
            w = w[ok]
            if len(w):
                idx = np.searchsorted(targets, w)
                idx[idx >= len(targets)] = len(targets) - 1
                hit = targets[idx] == w
                counts += np.bincount(idx[hit], minlength=len(targets))
            start += CH
        print(chrom, "done", flush=True)
    out: dict[str, list[list[int]]] = {}
    for sym, wi, w, ok in index:
        _c, a, b, seq = wins[sym][wi]
        if not len(w):
            continue
        li = np.searchsorted(targets, w)
        li[li >= len(targets)] = len(targets) - 1
        cnt = np.where(ok, counts[li], 0)
        multi = ((cnt >= 2) & (cnt <= MAX_COPIES)).astype(np.int32)          # word number i starts at base a + i
        n = len(w)
        cs = np.concatenate([[0], np.cumsum(multi)])
        flagged = np.zeros(len(seq), bool)
        for pos in range(len(seq)):
            lo, hi = max(0, pos - BEFORE), min(n - 1, pos + AFTER)         # word starts that vote on this base
            if hi >= lo and (cs[hi + 1] - cs[lo]) >= FRACTION * (hi - lo + 1):
                flagged[pos] = True
        i = 0
        while i < len(seq):
            if flagged[i]:
                j = i
                while j + 1 < len(seq) and flagged[j + 1]:
                    j += 1
                out.setdefault(sym, []).append([a + i, a + j])
                i = j + 1
            else:
                i += 1
    merged = {}
    for sym, ivs in out.items():
        ivs.sort()
        m: list[list[int]] = []
        for lo, hi in ivs:
            if m and lo <= m[-1][1] + 1:
                m[-1][1] = max(m[-1][1], hi)
            else:
                m.append([lo, hi])
        merged[sym] = m
    return {"schema": 1, "build": "GRCh38", "word": K, "max_copies": MAX_COPIES, "vote_window": [BEFORE, AFTER], "fraction": FRACTION,
            "method": "exact 24-base words of the exon windows counted over chr1-22, X, Y, M; words with 2 to 10 copies mark a base when at least half of the words around it have another copy",
            "regions": merged}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta38", type=Path, required=True)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    doc = build(a.fasta38)
    print({g: len(v) for g, v in sorted(doc["regions"].items())})
    if a.write:
        OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
        print("wrote", OUT)


if __name__ == "__main__":
    main()
