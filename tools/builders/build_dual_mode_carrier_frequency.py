#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Partner carrier frequencies for dominant genes with a recessive childhood disorder, which the carrier-panel table lacks (RC7 D-A-312).

WHY. `data/econ/carrier_frequency_gnomad4.json` (Gruzin 2025) covers a recessive carrier-screening panel, so BRCA1, BRCA2, PALB2 and BRIP1,
dominant cancer genes whose biallelic form is Fanconi anemia, have no partner carrier frequency, and their reproductive decision read "not
tabulated".

METHOD. The table's own: per gene, q = the sum of gnomAD v4 joint allele frequencies (all ancestries, and per ancestry) over ClinVar
pathogenic or likely pathogenic variants with review criteria provided (one star or more; conflicting and no-assertion excluded); the
heterozygote frequency is 2q(1 - q). gnomAD v4 joint frequencies come from the public gnomAD API (https://gnomad.broadinstitute.org/api,
dataset gnomad_r4); ClinVar from the distilled table `reference/clinvar/clinvar_plp_grch38.tsv.gz`. A variant is matched on chromosome,
position, reference and alternate allele as both sources write them. The method is checked by reproducing two genes the table has
(`--reproduce`), and the result is written into the provenance.

    python3 -m tools.builders.build_dual_mode_carrier_frequency [--cache DIR] [--clinvar PATH]
"""
from __future__ import annotations

import argparse
import datetime
import gzip
import json
import sys
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "econ" / "carrier_frequency_dual_mode.json"
GENES = ("BRCA1", "BRCA2", "PALB2", "BRIP1")
REPRODUCE = ("FANCA", "ATM")
API = "https://gnomad.broadinstitute.org/api"
QUERY = ("query($g:String!){gene(gene_symbol:$g, reference_genome:GRCh38){chrom variants(dataset:gnomad_r4)"
         "{variant_id pos ref alt joint{ac an populations{id ac an}}}}}")
ANCESTRIES = ("afr", "amr", "asj", "eas", "fin", "mid", "nfe", "sas")
_PLP = ("Pathogenic", "Likely_pathogenic", "Pathogenic/Likely_pathogenic")


def _gnomad(gene: str, cache: Path | None) -> list[dict]:
    hit = cache / f"{gene}.json" if cache else None
    if hit is not None and hit.is_file():
        return json.loads(hit.read_text())["data"]["gene"]["variants"]
    body = json.dumps({"query": QUERY, "variables": {"g": gene}}).encode()
    req = urllib.request.Request(API, data=body, headers={"Content-Type": "application/json"})
    with urllib.request.urlopen(req, timeout=600) as r:      # a fixed https URL
        raw = r.read()
    if hit is not None:
        hit.write_bytes(raw)
    time.sleep(3)                                             # the API asks clients not to hammer it
    return json.loads(raw)["data"]["gene"]["variants"]


def _clinvar(path: Path, genes: set[str]) -> dict[str, set[str]]:
    out: dict[str, set[str]] = {g: set() for g in genes}
    with gzip.open(path, "rt") as fh:
        ix = {h: i for i, h in enumerate(fh.readline().rstrip("\n").split("\t"))}
        for line in fh:
            c = line.rstrip("\n").split("\t")
            g = c[ix["gene"]]
            if g in out and c[ix["sig"]] in _PLP and int(c[ix["stars"]] or 0) >= 1:
                out[g].add(f'{c[ix["chrom"]]}-{c[ix["pos"]]}-{c[ix["ref"]]}-{c[ix["alt"]]}')
    return out


def gene_row(variants: list[dict], plp: set[str]) -> dict:
    q: dict[str, float] = {}
    n = 0
    for v in variants:
        if v["variant_id"] not in plp or not v.get("joint"):
            continue
        n += 1
        for p in v["joint"]["populations"]:
            if p["an"]:
                key = p["id"] or "all"
                q[key] = q.get(key, 0.0) + p["ac"] / p["an"]
    het = {k: 2 * x * (1 - x) for k, x in q.items()}
    row = {"het_freq_all": round(het.get("all", 0.0), 6), "n_variants": n, "n_clinvar_plp": len(plp)}
    row.update({f"het_{a}": round(het.get(a, 0.0), 6) for a in ANCESTRIES})
    return row


def build(cache: Path | None, clinvar: Path) -> dict:
    cv = _clinvar(clinvar, set(GENES) | set(REPRODUCE))
    meta = json.loads(clinvar.with_name(clinvar.name.replace(".tsv.gz", ".meta.json")).read_text()) if clinvar.with_name(
        clinvar.name.replace(".tsv.gz", ".meta.json")).is_file() else {}
    table = json.loads((ROOT / "data/econ/carrier_frequency_gnomad4.json").read_text())["genes"]
    genes = {g: gene_row(_gnomad(g, cache), cv[g]) for g in GENES}
    repro = {}
    for g in REPRODUCE:
        mine = gene_row(_gnomad(g, cache), cv[g])["het_freq_all"]
        theirs = table[g]["het_freq_all"]
        repro[g] = {"this_method": mine, "carrier_panel_table": theirs, "ratio": round(mine / theirs, 3)}
    return {"genes": genes, "provenance": {
        "method": ("per gene, q = sum of gnomAD v4 joint allele frequencies (all ancestries, and per ancestry) over ClinVar pathogenic / "
                   "likely pathogenic variants with review criteria provided (one star or more); heterozygote frequency 2q(1-q); the "
                   "method of data/econ/carrier_frequency_gnomad4.json (Gruzin 2025, PMID 40677268)"),
        "gnomad": f"gnomAD v4 joint (dataset gnomad_r4), public API {API}",
        "clinvar": f"{clinvar.name}, source last modified {meta.get('source_last_modified', 'unknown')}",
        "built": datetime.date.today().isoformat(),
        "reproduction": repro,
        "label": "Calculated from published data (gnomAD v4 x ClinVar P/LP), the carrier-panel table's method"}}


def main(argv=None) -> int:
    from core.paths import reference_dir
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--cache", type=Path)
    ap.add_argument("--clinvar", type=Path, default=reference_dir() / "clinvar" / "clinvar_plp_grch38.tsv.gz")
    a = ap.parse_args(argv)
    doc = build(a.cache, a.clinvar)
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    for g, r in doc["genes"].items():
        print(f"{g}: heterozygote frequency {r['het_freq_all']:.6f} ({r['n_variants']} ClinVar P/LP variants seen in gnomAD)")
    print("reproduction:", doc["provenance"]["reproduction"])
    return 0


if __name__ == "__main__":
    sys.exit(main())
