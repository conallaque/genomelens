#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/pgx_definitions/allele_definitions.json: CPIC's allele definitions (which variants define each named allele) for the CPIC genes the PGx card
phenotypes from a typed panel, so every allele the GeT-RM consensus names can be read at its own defining positions (lane B (2), 2026-12-04, ledger E-820 onward).

WHY. The PGx card scores CYP2C19, CYP2C9, CYP3A5, TPMT, NUDT15, UGT1A1, SLCO1B1, DPYD and VKORC1 from a short list of rsIDs (`pgx/core.py`). A carrier of an allele
whose site is not on that list (CYP3A5 *6, *7; CYP2C19 *35; TPMT *8; ...) read as normal: against the GeT-RM lab consensus on 148 public 1000 Genomes genomes that is
the false reassurance of ledger E-733. CPIC's own definitions (CC0) list every defining position; this file holds them, outside `pgx/` and `cpic_data/`.

WHAT IT HOLDS per gene: CPIC's gene version and lookup method; every named allele with its defining sites (dbSNP id, GRCh38 position, CPIC's variant text: one base, an
IUPAC code, an insertion or deletion written as CPIC writes it, or a repeat count such as "GAGTCG(4)"); whether the allele is CPIC's reference sequence; and the GRCh38
base at each position. Provenance: every request URL, the SHA-256 of each response body, the retrieval date and the CC0 license. The four genes `pgx/drug_phenotypes.py`
already calls (ABCG2, CYP2B6, G6PD, NAT2) stay in `data/cpic_cc0/allele_definitions.json`, which this builder does not touch.

    python3 -m tools.builders.build_pgx_allele_definitions        # network: api.cpicpgx.org; the GRCh38 FASTA from setup
"""
from __future__ import annotations

import datetime
import hashlib
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

GENES = ("CYP2C19", "CYP2C9", "CYP3A5", "DPYD", "NUDT15", "SLCO1B1", "TPMT", "UGT1A1", "VKORC1")      # CYP2B6 joins by `build_pgx_allele_definitions CYP2B6` (merge, E-902)
API = "https://api.cpicpgx.org/v1"
OUT = Path(__file__).resolve().parents[2] / "data" / "pgx_definitions" / "allele_definitions.json"
FASTA = Path(__file__).resolve().parents[2] / "reference" / "genome" / "GRCh38.fa"      # public GRCh38 (setup installs it); read only here, so a run needs no FASTA
SELECT = "name,matchesreferencesequence,allele_location_value(variantallele,sequence_location(position,dbsnpid,name,chromosomelocation,genelocation))"


def _get(path: str, log: list[dict], **params: str) -> list[dict]:
    url = f"{API}/{path}?{urllib.parse.urlencode(params, safe='.,()=*')}"
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        body = r.read()
    log.append({"url": url, "sha256": hashlib.sha256(body).hexdigest(), "bytes": len(body)})
    return json.loads(body)


def _grch38_bases(chrom: str, positions: list[int]) -> dict[str, str]:
    import pysam
    fa = pysam.FastaFile(str(FASTA))
    bare = chrom.removeprefix("chr")
    contig = next(c for c in (bare, "chr" + bare) if c in fa.references)
    return {str(p): fa.fetch(contig, p - 1, p).upper() for p in positions}


#: Bases of GRCh38 kept on each side of a site whose CPIC text is not one base, so `pgx/definition_calls.py` can compare whole local sequences (an insertion or a repeat count is
#: written differently by CPIC and by a variant caller) without a FASTA at run time.
PAD = 40


def _windows(chrom: str, alleles: dict) -> dict[str, dict]:
    import pysam
    fa = pysam.FastaFile(str(FASTA))
    bare = chrom.removeprefix("chr")
    contig = next(c for c in (bare, "chr" + bare) if c in fa.references)
    out = {}
    for p in sorted({s["position"] for a in alleles.values() for s in a["sites"] if len(s["allele"]) != 1 or s["allele"] not in "ACGTRYSWKMBDHVN"}):
        span = max(len(s["allele"]) for a in alleles.values() for s in a["sites"] if s["position"] == p) * 6       # room for the longest repeat CPIC writes there
        start = p - PAD
        out[str(p)] = {"start": start, "seq": fa.fetch(contig, start - 1, p + span + PAD).upper()}
    return out


def build(only: tuple[str, ...] | None = None) -> dict:
    log: list[dict] = []
    genes: dict[str, dict] = {}
    for g in (only or GENES):
        info = _get("gene", log, symbol=f"eq.{g}", select="symbol,chr,version,lookupmethod,url")[0]
        alleles = {}
        for ad in _get("allele_definition", log, genesymbol=f"eq.{g}", select=SELECT):
            sites = [{"position": v["sequence_location"]["position"], "rsid": v["sequence_location"]["dbsnpid"], "name": v["sequence_location"]["name"],
                      "hgvs_g": v["sequence_location"]["chromosomelocation"], "hgvs_gene": v["sequence_location"]["genelocation"], "allele": v["variantallele"]}
                     for v in ad["allele_location_value"] if v["sequence_location"]["position"]]
            alleles[ad["name"]] = {"reference": bool(ad["matchesreferencesequence"]), "sites": sorted(sites, key=lambda s: (s["position"], s["allele"]))}
        table = {r["diplotype"]: r["generesult"] for r in _get("diplotype", log, genesymbol=f"eq.{g}", select="diplotype,generesult", limit="10000")}
        positions = sorted({s["position"] for a in alleles.values() for s in a["sites"]})
        genes[g] = {"cpic_gene_version": info.get("version"), "lookup_method": info.get("lookupmethod"), "chrom": str(info["chr"]).removeprefix("chr"),
                    "url": info.get("url"), "alleles": dict(sorted(alleles.items())), "grch38_reference": _grch38_bases(info["chr"], positions),
                    "reference_windows": _windows(info["chr"], alleles), "diplotype_phenotype": dict(sorted(table.items()))}
    body = json.dumps(genes, sort_keys=True)
    return {"provenance": {"source": f"{API} (CPIC database: gene, allele_definition, allele_location_value, sequence_location)", "license": "CC0 1.0 (CPIC data)",
                           "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org", "builder": "tools/builders/build_pgx_allele_definitions.py",
                           "retrieved": datetime.date.today().isoformat(), "requests": log, "genes_sha256": hashlib.sha256(body.encode()).hexdigest()}, "genes": genes}


def merge(only: tuple[str, ...]) -> dict:
    """Add (or refresh) the named genes in the file as it stands, leaving every other gene exactly as it is. Provenance keeps the earlier requests, adds the new ones and the date each merged gene was fetched."""
    old = json.loads(OUT.read_text())
    new = build(only)
    genes = {**old["genes"], **new["genes"]}
    prov = dict(old["provenance"])
    prov["requests"] = list(prov["requests"]) + new["provenance"]["requests"]
    prov["merged_genes"] = {**(prov.get("merged_genes") or {}), **{g: new["provenance"]["retrieved"] for g in only}}
    prov["genes_sha256"] = hashlib.sha256(json.dumps(genes, sort_keys=True).encode()).hexdigest()
    return {"provenance": prov, "genes": dict(sorted(genes.items()))}


if __name__ == "__main__":
    only = tuple(a for a in sys.argv[1:] if not a.startswith("--"))
    out = merge(only) if only else build()           # `python3 -m tools.builders.build_pgx_allele_definitions CYP2B6` adds one gene and leaves the others as they are
    OUT.parent.mkdir(parents=True, exist_ok=True)
    OUT.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT}: " + ", ".join(f"{g} {len(v['alleles'])} alleles" for g, v in out["genes"].items()), file=sys.stderr)
