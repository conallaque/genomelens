#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/cpic_cc0/allele_function.json: CPIC's function (and activity value, where it gives one) for EVERY allele it defines, for each gene whose alleles the program reads (ledger E-961, 2026-12-07).

    python3 -m tools.builders.build_cpic_allele_function

`data/cpic_cc0/allele_frequencies.json` keeps only the alleles CPIC publishes a frequency for, so it lacks function entries the definitions read (UGT1A1 *27, *80+*28 and *80+*37 among them). The function of an
allele the program names has to come from CPIC's own allele table, whole. DPYD has its own file (`build_dpyd_allele_function.py`). CPIC data, CC0; one request per gene to api.cpicpgx.org; no person's data.
"""
from __future__ import annotations

import datetime
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "cpic_cc0" / "allele_function.json"
URL = "https://api.cpicpgx.org/v1/allele?genesymbol=eq.{gene}&select=name,clinicalfunctionalstatus,activityvalue&limit=1000"


def main() -> None:
    genes = sorted(g for g in json.loads((ROOT / "data" / "pgx_definitions" / "allele_definitions.json").read_text())["genes"] if g != "DPYD")
    out: dict[str, dict] = {}
    for gene in genes:
        req = urllib.request.Request(URL.format(gene=gene), headers={"Accept": "application/json", "User-Agent": "genomelens-builder"})
        rows = json.load(urllib.request.urlopen(req, timeout=120))
        out[gene] = {r["name"]: {"function": r.get("clinicalfunctionalstatus") or "", "activity": r.get("activityvalue")} for r in sorted(rows, key=lambda r: r["name"])}
    doc = {"provenance": {"source": "https://api.cpicpgx.org/v1/allele?genesymbol=eq.<GENE>&select=name,clinicalfunctionalstatus,activityvalue", "license": "CC0 1.0 (CPIC data)",
                          "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org", "retrieved": datetime.date.today().isoformat(),
                          "builder": "tools/builders/build_cpic_allele_function.py", "genes": genes}, "genes": out}
    OUT.write_text(json.dumps(doc, indent=1) + "\n")
    print(f"wrote {OUT}: " + ", ".join(f"{g} {len(a)}" for g, a in out.items()))


if __name__ == "__main__":
    main()
