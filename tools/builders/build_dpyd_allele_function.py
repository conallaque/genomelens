#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/cpic_cc0/dpyd_allele_function.json: CPIC's function and activity value for EVERY DPYD allele it defines (ledger E-910, 2026-12-05).

    python3 -m tools.builders.build_dpyd_allele_function

`data/cpic_cc0/allele_frequencies.json` keeps only the alleles CPIC publishes a frequency for, and it lacks several the definitions read (c.61C>T is CPIC's no-function allele with no published frequency), so the function of a DPYD allele
that the card does not score has to come from CPIC's own allele table, whole. CPIC data, CC0; one request to api.cpicpgx.org; no person's data.
"""
from __future__ import annotations

import datetime
import json
import urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parents[2] / "data" / "cpic_cc0" / "dpyd_allele_function.json"
URL = "https://api.cpicpgx.org/v1/allele?genesymbol=eq.DPYD&select=name,clinicalfunctionalstatus,activityvalue&limit=1000"


def main() -> None:
    req = urllib.request.Request(URL, headers={"Accept": "application/json", "User-Agent": "genomelens-builder"})
    rows = json.load(urllib.request.urlopen(req, timeout=120))
    alleles = {r["name"]: {"function": r.get("clinicalfunctionalstatus") or "", "activity": r.get("activityvalue")} for r in sorted(rows, key=lambda r: r["name"])}
    doc = {"provenance": {"source": URL, "license": "CC0 1.0 (CPIC data)", "attribution": "Clinical Pharmacogenetics Implementation Consortium (CPIC), cpicpgx.org",
                          "retrieved": datetime.date.today().isoformat(), "builder": "tools/builders/build_dpyd_allele_function.py"}, "alleles": alleles}
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=False) + "\n")
    print(f"wrote {OUT}: {len(alleles)} alleles, {sum(1 for a in alleles.values() if a['activity'] is None)} with no activity value")


if __name__ == "__main__":
    main()
