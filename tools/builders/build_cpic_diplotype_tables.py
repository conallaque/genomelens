#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/cpic_cc0/diplotype_tables.json: CPIC's own diplotype-to-phenotype answers, allele functions, phenotype
vocabularies and guideline versions for the level A genes this program calls.

WHY IT EXISTS (item P1.2, 2026-11-30). The engine scores a gene as baseline + sum(function impact x dosage) and bins the
total. CPIC uses that method for three genes only -- CYP2C9, CYP2D6 and DPYD, whose `lookupmethod` is ACTIVITY_SCORE -- and
for the other eighteen it publishes a diplotype table instead. A sum that agrees with the table today is a property of a
small typed panel, not of the model: E-336 (CYP2C19 *2/*17 read Normal where CPIC says Intermediate), E-337 (CYP2C9 *5
scored no function), E-455 (UGT1A1 *80 scored decreased where CPIC assigns no phenotype at all) and E-456 (SLCO1B1 named a
tier out, in pre-2022 words) were each that gap showing. Holding CPIC's answers lets the engine read them rather than
re-derive them, and lets a test pin every diplotype class.

WHAT IT HOLDS, per gene: CPIC's `lookupmethod` and its note on diplotype translation; the clinical function and activity
value of each allele; the phenotype vocabulary CPIC permits (`gene_result`), which is the check a hand-written label set
cannot pass on its own; and the diplotype table. Plus, per guideline, the version integer and most recent publication, so
staleness is a comparison rather than a memory.

SIZE, AND WHAT IS LEFT OUT. Four tables are too large to hold whole and are not needed whole: RYR1 (60,378 rows), G6PD
(17,765), CYP2D6 (16,836) and CFTR (5,460). For a gene above the threshold this keeps the diplotypes both of whose alleles
the engine can call, and records `n_diplotypes_total` beside `n_diplotypes_kept` so the file states what it dropped. A run
never reaches a network, so the answers are committed.

    python3 -m tools.builders.build_cpic_diplotype_tables        # fetch and rewrite (network: api.cpicpgx.org)
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "cpic_cc0" / "diplotype_tables.json"
SERVER = "https://api.cpicpgx.org/v1"

#: CPIC's level A genes (pair_view?cpiclevel=eq.A, 2026-11-30), the scope of item P1.2.
GENES = ("ABCG2", "CACNA1S", "CFTR", "CYP2B6", "CYP2C19", "CYP2C9", "CYP2D6", "CYP3A5", "CYP4F2", "DPYD", "G6PD",
         "HLA-A", "HLA-B", "MT-RNR1", "NAT2", "NUDT15", "RYR1", "SLCO1B1", "TPMT", "UGT1A1", "VKORC1")

#: A gene with at most this many diplotype rows is held whole; a larger one keeps the rows `CALLABLE` can reach.
WHOLE_TABLE_LIMIT = 300

#: The CPIC allele names the engine can call for each gene it types, plus the ones item P1.2 adds, for trimming a table no
#: call can reach the rest of. Written out rather than read from `pgx.core.GENES`, whose `star_allele` is a display string
#: ("*5/*15", "Hap A (-1639 G>A)") and not CPIC's name. A gene absent here keeps its whole table when it is small enough,
#: and is trimmed to its reference allele when it is not -- so a gene the engine cannot call costs almost nothing.
CALLABLE: dict[str, tuple[str, ...]] = {
    "ABCG2": ("rs2231142 reference (G)", "rs2231142 variant (T)"),
    "CYP2B6": ("*1", "*4", "*6", "*9", "*18"),
    "CYP2C19": ("*1", "*2", "*17"),
    "CYP2C9": ("*1", "*2", "*3", "*5"),
    "CYP2D6": ("*1", "*2", "*3", "*4", "*6", "*9", "*10", "*17", "*29", "*41"),
    "CYP3A5": ("*1", "*3"),
    # CPIC names DPYD's alleles by their coding change; these are the four this panel types, with the reference.
    "DPYD": ("Reference", "c.1905+1G>A (*2A)", "c.1679T>G (*13)", "c.2846A>T", "c.1129-5923C>G, c.1236G>A (HapB3)"),
    "G6PD": ("B (reference)", "A- 202A_376G", "A", "Mediterranean Haplotype"),
    "NAT2": ("*4", "*5", "*6", "*7", "*12", "*13", "*14"),
    "NUDT15": ("*1", "*3"),
    "RYR1": ("Reference",),
    "CFTR": ("ivacaftor non-responsive CFTR sequence", "F508del(TCT)"),
    "SLCO1B1": ("*1", "*5", "*15", "*37"),
    "TPMT": ("*1", "*3A", "*3B", "*3C"),
    "UGT1A1": ("*1", "*28", "*36", "*37", "*80", "*80+*28", "*80+*37"),
}


def _get(path: str) -> tuple[list[dict], str, int]:
    """(rows, SHA-256 of the raw response bytes, byte count) -- the hash is of what the server sent, so it is checkable."""
    url = f"{SERVER}/{path}"
    for attempt in range(5):
        req = urllib.request.Request(url, headers={"Accept": "application/json", "User-Agent": "genomelens-builder"})
        try:
            with urllib.request.urlopen(req, timeout=180) as r:
                raw = r.read()
            return json.loads(raw), hashlib.sha256(raw).hexdigest(), len(raw)
        except Exception:                      # a rate limit or a dropped connection: wait and try again
            time.sleep(5 * (attempt + 1))
    raise SystemExit(f"CPIC did not answer for {path} after five tries")


def _diplotypes(gene: str) -> tuple[dict, dict]:
    """({diplotype: [result, activity score or None]}, the counts and the response's hash) for one gene."""
    rows, sha, size = _get(f"diplotype?genesymbol=eq.{gene}&select=diplotype,generesult,totalactivityscore&order=diplotype")
    total = len(rows)
    kept = rows
    if total > WHOLE_TABLE_LIMIT:
        names = set(CALLABLE.get(gene) or ())
        kept = [r for r in rows if names.issuperset(str(r["diplotype"]).split("/"))]
        if names and not kept:
            raise SystemExit(f"{gene}: none of {sorted(names)} appears in CPIC's diplotype table; check the allele names")
    table = {r["diplotype"]: [r["generesult"], r.get("totalactivityscore")] for r in kept}
    return table, {"n_diplotypes_total": total, "n_diplotypes_kept": len(table), "diplotype_sha256": sha,
                   "diplotype_bytes": size,
                   "diplotypes_trimmed_to": sorted(CALLABLE.get(gene) or ()) if total > WHOLE_TABLE_LIMIT else None}


def build() -> dict:
    meta_rows, meta_sha, _ = _get("gene?select=symbol,lookupmethod,notesondiplotype,version&order=symbol")
    meta = {r["symbol"]: r for r in meta_rows}
    guide_rows, guide_sha, _ = _get("guideline?select=name,url,version,genes&order=name")
    pub_rows, _, _ = _get("publication?guidelineid=not.is.null&select=guidelineid,title,year,month,pmid")
    genes: dict[str, dict] = {}
    for gene in GENES:
        alleles, allele_sha, _ = _get(
            f"allele?genesymbol=eq.{gene}&select=name,clinicalfunctionalstatus,activityvalue,functioncomments&order=name")
        results, result_sha, _ = _get(f"gene_result?genesymbol=eq.{gene}&select=result,activityscore&order=result")
        table, counts = _diplotypes(gene)
        g = meta.get(gene) or {}
        genes[gene] = {
            "lookup_method": g.get("lookupmethod") or "",
            "cpic_gene_version": g.get("version"),
            "note_on_diplotypes": (g.get("notesondiplotype") or "").strip(),
            "phenotypes": sorted({r["result"] for r in results}),
            "phenotype_activity_scores": {r["result"]: r["activityscore"] for r in results if r.get("activityscore")},
            "alleles": {a["name"]: {"function": a.get("clinicalfunctionalstatus") or "",
                                    "activity": a.get("activityvalue"),
                                    "comment": (a.get("functioncomments") or "").strip()} for a in alleles},
            "diplotypes": table,
            **counts,
            "allele_sha256": allele_sha,
            "gene_result_sha256": result_sha,
        }
    pubs: dict[str, dict] = {}
    for p in pub_rows:                          # the most recent publication of each guideline
        k = str(p.get("guidelineid"))
        cur = pubs.get(k)
        if cur is None or (p.get("year") or 0) > (cur.get("year") or 0):
            pubs[k] = p
    return {"provenance": {
        "source": f"{SERVER} (CPIC database: gene, allele, gene_result, diplotype, guideline, publication)",
        "license": "CC0 1.0 (CPIC data)",
        "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org",
        "retrieved": _dt.date.today().isoformat(),
        "gene_sha256": meta_sha,
        "guideline_sha256": guide_sha,
        "whole_table_limit": WHOLE_TABLE_LIMIT,
        "builder": "tools/builders/build_cpic_diplotype_tables.py"},
        "guidelines": sorted(({"name": r["name"], "url": r.get("url") or "", "version": r.get("version"),
                               "genes": sorted(r.get("genes") or [])} for r in guide_rows), key=lambda r: r["name"]),
        "genes": genes}


if __name__ == "__main__":
    data = build()
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(data, indent=1, sort_keys=False) + "\n")
    print(f"wrote {OUT.relative_to(ROOT)} ({OUT.stat().st_size:,} bytes): "
          + ", ".join(f"{g} {d['n_diplotypes_kept']}/{d['n_diplotypes_total']}" for g, d in data["genes"].items()))
