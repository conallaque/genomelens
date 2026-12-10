#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate data/pgx_definitions/published_genes_allele_definitions.json: allele definitions for drug genes CPIC does not define, from their primary papers (lane A, E-846, 2026-12-05).

CYP3A4: CPIC's database holds no allele definitions or diplotype table for it (0 definitions; only level C gene-drug pairs), so the CPIC-based builder has nothing to build. Two
alleles are read from their published definitions, each tied to a paper, with a function label that is the paper's own finding and is labeled Estimated (literature):

    *22  rs35599367, intron 6, C>T on the gene strand (GRCh38 chr7:99768693 G>A on the plus strand). Wang et al., Pharmacogenomics J 2011, PMID 20386561: CYP3A4 mRNA and enzyme
         activity in livers with the CC genotype were 1.7- and 2.5-fold greater than in CT and TT carriers.
    *20  rs67666821, a frameshift insertion of one A on the gene strand (one T added to a run of five T on the plus strand, GRCh38 chr7:99758184). Gomez-Bravo et al.,
         Pharmacogenet Genomics 2018, PMID 29256966: "CYP3A4*20 frameshift allele", rs67666821; loss of function.

The rsIDs, positions and alleles are checked against NCBI's variation service (request URL, bytes and SHA-256 recorded) and the GRCh38 FASTA read only here. No recommendation text.

    python3 -m tools.builders.build_pgx_published_definitions        # network: api.ncbi.nlm.nih.gov, www.ebi.ac.uk; the GRCh38 FASTA from setup
"""
from __future__ import annotations

import datetime
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

from tools.builders import build_pgx_allele_definitions as base

OUT = Path(__file__).resolve().parents[2] / "data" / "pgx_definitions" / "published_genes_allele_definitions.json"
NCBI = "https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/"
EPMC = "https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=EXT_ID:{pmid}%20AND%20SRC:MED&format=json&resultType=core"
CHROM = "7"
LABEL = "Estimated (literature)"
#: allele -> (rsID, plus-strand position, reference text, allele text, expected NCBI SPDI as (deleted, inserted), function label, finding, paper)
ALLELES = {
    "*22": ("rs35599367", 99768693, "G", "A", ("G", "A"), "decreased expression and activity",
            "mRNA and enzyme activity 1.7- and 2.5-fold greater in CC livers than in CT and TT carriers", "Wang et al., Pharmacogenomics J 2011;11:274 (PMID 20386561)"),
    "*20": ("rs67666821", 99758184, "T(5)", "T(6)", ("TTTTT", "TTTTTT"), "loss of function (frameshift)",
            "frameshift allele; higher tacrolimus dose-adjusted trough in carrier donors (2.6-fold)", "Gomez-Bravo et al., Pharmacogenet Genomics 2018 (PMID 29256966)"),
}
PAPERS = {"20386561": "Wang et al. 2011", "29256966": "Gomez-Bravo et al. 2018"}


def _fetch(url: str, log: list[dict]) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "curl/8", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=120) as r:
        body = r.read()
    log.append({"url": url, "sha256": hashlib.sha256(body).hexdigest(), "bytes": len(body)})
    return body


def build() -> dict:
    log: list[dict] = []
    for rs, *_ in ALLELES.values():
        snap = json.loads(_fetch(NCBI + rs.removeprefix("rs"), log))["primary_snapshot_data"]
        spdis = {(a["allele"]["spdi"]["deleted_sequence"], a["allele"]["spdi"]["inserted_sequence"]) for pl in snap["placements_with_allele"]
                 if pl["seq_id"].startswith("NC_000007.14") for a in pl["alleles"]}
        want = next(v[4] for v in ALLELES.values() if v[0] == rs)
        if want not in spdis:
            raise SystemExit(f"{rs}: NCBI does not list {want} on GRCh38 chr7 (found {sorted(spdis)})")
    for pmid in PAPERS:
        r = json.loads(_fetch(EPMC.format(pmid=pmid), log))["resultList"]["result"][0]
        if str(r.get("pmid")) != pmid:
            raise SystemExit(f"PMID {pmid} not matched")
    alleles = {"*1": {"reference": True, "sites": []}}
    functions = {"*1": {"label": "reference sequence at both sites; no change in function claimed", "basis": LABEL}}
    for name, (rs, pos, ref, alt, _spdi, fn, finding, paper) in ALLELES.items():
        hg = f"g.{pos}{ref}>{alt}" if len(alt) == 1 else f"g.{pos}T[5]>T[6]"
        site = {"position": pos, "rsid": rs, "name": rs, "hgvs_g": hg, "hgvs_gene": "", "allele": alt}
        alleles[name] = {"reference": False, "sites": [site]}
        alleles["*1"]["sites"].append({**site, "allele": ref})
        functions[name] = {"label": fn, "finding": finding, "paper": paper, "basis": LABEL}
    for a in alleles.values():
        a["sites"].sort(key=lambda s: (s["position"], s["allele"]))
    gene = {"chrom": CHROM, "lookup_method": "PUBLISHED", "url": "https://www.pharmvar.org/gene/CYP3A4", "cpic_gene_version": None, "diplotype_phenotype": {},
            "alleles": alleles, "functions": functions, "grch38_reference": base._grch38_bases(CHROM, [s["position"] for a in alleles.values() for s in a["sites"]]),
            "reference_windows": base._windows(CHROM, alleles)}
    genes = {"CYP3A4": gene}
    body = json.dumps(genes, sort_keys=True)
    return {"provenance": {"source": "NCBI variation service and the primary papers named per allele (no CPIC definitions exist for this gene)", "license": "facts and positions only; paper findings are cited, not copied",
                           "builder": "tools/builders/build_pgx_published_definitions.py", "retrieved": datetime.date.today().isoformat(), "requests": log,
                           "genes_sha256": hashlib.sha256(body.encode()).hexdigest()}, "genes": genes}


if __name__ == "__main__":
    res = build()
    OUT.write_text(json.dumps(res, indent=1, sort_keys=True) + "\n")
    print(f"wrote {OUT}", file=sys.stderr)
