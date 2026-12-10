# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""GBA L444P (c.1448T>C, rs421016) from the reads that belong to GBA1, as a labeled estimate (RC9, 2026-12-04, ledger E-718; the project's rule: estimate, don't refuse).

Status: used by tests only; not on the production path (`validation/production_reachability.json`).

Layer: core. GBA1 shares its last 3 kb with the pseudogene GBAP1, so reads from the two map ambiguously and a generic read of the L444P site cannot say whether the reads it counts are the gene's. A read that covers L444P AND a base where GBA1 and GBAP1
differ (the site table `data/paralog_sites/gba1_gbap1.tsv`: the sites within 400 bases of L444P) can be placed: carrying GBA1's base at such a site and none of GBAP1's, it came from GBA1. Counting the L444P base in those reads, and only those,
is a reading of the gene. The result is always an ESTIMATE with its counts, a confidence and a flag; it is never a bare negative, and it is not "not assessable" while reads exist.

THE CALL. "no L444P seen in N GBA1-specific reads", or "L444P (G, the pseudogene's base) in k of N GBA1-specific reads". With no GBA1-specific read (none covers a distinguishing base), the counts at the site from ALL reads are given with that said.
The flag is always: paralog region near GBAP1; confirm with a targeted GBA test. The confidence is moderate with 10 or more GBA1-specific reads, low below that.
"""
from __future__ import annotations

import csv
import json
import statistics
from functools import cache
from pathlib import Path

from core.provenance_labels import ESTIMATED

ROOT = Path(__file__).resolve().parents[1]
SITE_ID = "GBA1_155235252"
FLAG = "paralog region near GBAP1; confirm with a targeted GBA test"
MIN_BASE_QUALITY = 20
HALF = 400
MIN_FOR_MODERATE = 10


@cache
def _window() -> dict:
    return json.loads((ROOT / "data" / "gba_l444p_window.json").read_text())


@cache
def _sites() -> tuple[int, int, str, tuple[tuple[int, str, str], ...]]:
    """(L444P position, its gene base, its paralog base, ((position, gene base, paralog base), ...) for the other sites within the window), on GRCh38."""
    rows = list(csv.DictReader((ln for ln in (ROOT / "data" / "paralog_sites" / "gba1_gbap1.tsv").read_text().splitlines() if not ln.startswith("#")), delimiter="\t"))
    site = next(r for r in rows if r["site_id"] == SITE_ID)
    pos = int(site["gene_pos"])
    others = tuple((int(r["gene_pos"]), r["gene_allele"].upper(), r["paralog_allele"].upper()) for r in rows
                   if r["site_id"] != SITE_ID and abs(int(r["gene_pos"]) - pos) <= HALF and r["gene_allele"].upper() != r["paralog_allele"].upper())
    return pos, site["gene_allele"].upper(), site["paralog_allele"].upper(), others


def _plan(build: str):
    pos, gene_b, para_b, others = _sites()
    shift = 0 if build == "grch38" else int(_window()["offset_grch37_minus_grch38"])
    return pos + shift, gene_b, para_b, tuple((p + shift, g, q) for p, g, q in others)


def estimate(source) -> dict:
    """The labeled estimate for an open alignment `source` (a `core.reads.ReadSource`); a `not_covered` record when no read touches the site, an `estimated` one otherwise."""
    build = getattr(source, "build", "grch38")
    base = {"label": ESTIMATED, "flag": FLAG, "build": build, "site": "GBA1 c.1448T>C (L444P)"}
    if build not in ("grch37", "grch38"):
        return {**base, "state": "not_assessable", "reason": f"the alignment's genome build ({build}) is not one the site table covers"}
    pos, gene_b, para_b, others = _plan(build)
    reads_over = getattr(source, "reads_over", None)    # the public way to list individual reads; a source without it cannot be estimated from
    if reads_over is None:
        return {**base, "state": "not_assessable", "reason": "this reads source cannot list individual reads, so the GBA1-specific count cannot be made"}
    n_specific = n_alt = 0
    mqs: list[int] = []
    all_ref = all_alt = 0
    try:
        for read in reads_over("1", pos - 1, pos):
            if read.is_unmapped or read.is_secondary or read.is_supplementary or read.is_duplicate or read.query_sequence is None:
                continue
            at = {rp: (read.query_sequence[qp], read.query_qualities[qp] if read.query_qualities is not None else 40)
                  for qp, rp in read.get_aligned_pairs() if qp is not None and rp is not None}
            hit = at.get(pos - 1)
            if hit is None or hit[1] < MIN_BASE_QUALITY:
                continue
            rb = hit[0].upper()
            if rb == gene_b:
                all_ref += 1
            elif rb == para_b:
                all_alt += 1
            else:
                continue
            gene_like = para_like = 0
            for p, g, q in others:
                x = at.get(p - 1)
                if x is not None and x[1] >= MIN_BASE_QUALITY:
                    gene_like += x[0].upper() == g
                    para_like += x[0].upper() == q
            if gene_like >= 1 and para_like == 0:      # the read carries GBA1's base at a distinguishing site and none of GBAP1's: it is the gene's
                n_specific += 1
                n_alt += rb == para_b
                mqs.append(int(read.mapping_quality))
    except (OSError, ValueError, KeyError) as exc:
        return {**base, "state": "not_assessable", "reason": f"the reads at the site could not be read ({type(exc).__name__})"}
    if all_ref + all_alt == 0:
        return {**base, "state": "not_covered", "reason": "no read covers the site"}
    med = int(statistics.median(mqs)) if mqs else None
    if n_specific:
        call = f"no L444P seen in {n_specific} GBA1-specific reads" if n_alt == 0 else f"L444P (the pseudogene's base {para_b}) in {n_alt} of {n_specific} GBA1-specific reads"
        conf = "moderate" if n_specific >= MIN_FOR_MODERATE else "low"
        detail = f"median mapping quality {med}"
    else:
        call = (f"no read covers L444P together with a GBA1-versus-GBAP1 distinguishing base, so none could be placed in GBA1; all reads at the site: {all_ref} carry the gene's base and {all_alt} the pseudogene's")
        conf, detail = "low", "reads not placed in the gene"
    return {**base, "state": "estimated", "call": call, "confidence": conf, "n_gba1_reads": n_specific, "n_l444p_reads": n_alt, "all_reads_gene_base": all_ref, "all_reads_pseudogene_base": all_alt,
            "median_mq_gba1_reads": med, "reason": f"{ESTIMATED}: {call} ({conf} confidence; {detail}); {FLAG}"}
