#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/cpic_cc0/allele_definitions.json: which variants define each star allele of the genes the program phenotypes from CPIC's tables (2026-12-02, lane D, "Wire them in").

WHY. `data/cpic_cc0/diplotype_tables.json` says what a pair of alleles MEANS; it does not say which genotype IS an allele. G6PD, CYP2B6, NAT2 and ABCG2 had typed markers in the report and no phenotype call
(RC7 D-A-308) because the second half was missing. This holds CPIC's own allele definitions (the `allele_definition`, `allele_location_value` and `sequence_location` tables of the CPIC database, CC0): for each allele, the
dbSNP id, the GRCh38 position and the variant letter of every position that defines it, and whether the allele is the reference sequence.

    python3 -m tools.builders.build_cpic_allele_definitions        # network: api.cpicpgx.org
"""
from __future__ import annotations

import hashlib
import json
import sys
import urllib.parse
import urllib.request
from pathlib import Path

GENES = ("ABCG2", "CYP2B6", "G6PD", "NAT2")
API = "https://api.cpicpgx.org/v1"
OUT = Path(__file__).resolve().parents[2] / "data" / "cpic_cc0" / "allele_definitions.json"
FASTA = Path(__file__).resolve().parents[2] / "reference" / "genome" / "GRCh38.fa"      # public GRCh38 (setup installs it); read only here, so a run needs no FASTA
CONTIG = {"ABCG2": "4", "CYP2B6": "19", "G6PD": "X", "NAT2": "8"}


def _get(path: str, **params: str) -> list[dict]:
    url = f"{API}/{path}?{urllib.parse.urlencode(params, safe='.,()=')}"
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read())


def _grch38_bases(gene: str, alleles: dict) -> dict[str, str]:
    """The GRCh38 reference base at every defining position. CPIC's reference allele is its own reference sequence, which is NOT always the GRCh38 base (G6PD c.1311C>T: GRCh38 carries the variant letter), and a
    gVCF reference block means 'GRCh38 base here', so a block can only be read as CPIC's reference letter where the two agree."""
    import pysam
    fa = pysam.FastaFile(str(FASTA))
    contig = next(c for c in (CONTIG[gene], "chr" + CONTIG[gene]) if c in fa.references)
    positions = sorted({s["position"] for a in alleles.values() for s in a["sites"] if s["position"]})
    return {str(p): fa.fetch(contig, p - 1, p).upper() for p in positions}


def build() -> dict:
    genes: dict[str, dict] = {}
    for g in GENES:
        defs = _get("allele_definition", genesymbol=f"eq.{g}", select="id,name,matchesreferencesequence")
        locs = {x["id"]: x for x in _get("sequence_location", genesymbol=f"eq.{g}", select="id,name,chromosomelocation,genelocation,dbsnpid,position")}
        vals: dict[int, list[dict]] = {}
        ids = [ad["id"] for ad in defs]
        for i in range(0, len(ids), 40):
            for v in _get("allele_location_value", alleledefinitionid=f"in.({','.join(map(str, ids[i:i + 40]))})", select="alleledefinitionid,locationid,variantallele"):
                vals.setdefault(v["alleledefinitionid"], []).append(v)
        alleles = {}
        for ad in sorted(defs, key=lambda d: d["name"]):
            sites = []
            for v in vals.get(ad["id"], []):
                loc = locs.get(v["locationid"])
                if loc is None:
                    continue
                sites.append({"rsid": loc.get("dbsnpid"), "position": loc.get("position"), "hgvs_g": loc.get("chromosomelocation"), "hgvs_gene": loc.get("genelocation"),
                              "name": loc.get("name"), "allele": v["variantallele"]})
            alleles[ad["name"]] = {"reference": bool(ad["matchesreferencesequence"]), "sites": sorted(sites, key=lambda s: (s["position"] or 0))}
        genes[g] = {"alleles": alleles, "grch38_reference": _grch38_bases(g, alleles)}
        if g != "G6PD":      # G6PD's 17,765-row table is derived from allele classes (pgx/drug_phenotypes.py checks the rule against it); the others are held whole
            rows = _get("diplotype", genesymbol=f"eq.{g}", select="diplotype,generesult", limit="5000")
            genes[g]["diplotype_phenotype"] = {r["diplotype"]: r["generesult"] for r in rows}
    body = json.dumps(genes, sort_keys=True)
    return {"provenance": {"source": f"{API} (CPIC database: allele_definition, allele_location_value, sequence_location)", "license": "CC0 1.0 (CPIC data)",
                           "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org", "builder": "tools/builders/build_cpic_allele_definitions.py",
                           "genes_sha256": hashlib.sha256(body.encode()).hexdigest()}, "genes": genes}


if __name__ == "__main__":
    out = build()
    OUT.write_text(json.dumps(out, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT}: " + ", ".join(f"{g} {len(v['alleles'])} alleles" for g, v in out["genes"].items()), file=sys.stderr)
