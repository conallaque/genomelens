#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/cpic_cc0/level_a_pairs.json: the CPIC gene-drug pairs at CPIC level A, from CPIC's own database (CC0). Lane B, B17, 2026-11-24.

One row per pair, as CPIC's `pair_view` gives it: gene, drug, CPIC level, ClinPGx level, the testing recommendation, the guideline (name and URL), its PMIDs, and whether the pair is
provisional. `econ/pathways/pgx/cpic_level_a.py` reads it beside the engine's own registries to say, for each pair, what the engine models. CPIC's curated content is CC0 1.0 Universal
(the repo's data-license table, `cpic_cc0`); the API and database ask for the URL, the date accessed and the version to be cited, which the file carries.

usage:
  python3 scripts/build_cpic_level_a_pairs.py --raw pair_view_level_a.json     build from a saved response
  python3 scripts/build_cpic_level_a_pairs.py --fetch                          download (about 33 KB), then build
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import sys
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "cpic_cc0" / "level_a_pairs.json"
URL = "https://api.cpicpgx.org/v1/pair_view?cpiclevel=eq.A&order=genesymbol,drugname"


def build(raw_bytes: bytes, date_accessed: str) -> dict:
    rows = json.loads(raw_bytes)
    if not isinstance(rows, list) or not rows or any(r.get("cpiclevel") != "A" for r in rows):
        raise SystemExit("the response is not a list of CPIC level A pairs")
    pairs = [{"gene": r["genesymbol"], "drug": r["drugname"], "cpic_level": r["cpiclevel"], "clinpgx_level": r.get("clinpgxlevel"), "pgx_testing": r.get("pgxtesting"),
              "guideline": r.get("guidelinename"), "guideline_url": r.get("guidelineurl"), "pmids": list(r.get("pmids") or []), "provisional": bool(r.get("provisional")),
              "used_for_recommendation": r.get("usedforrecommendation")} for r in rows]
    pairs.sort(key=lambda p: (p["gene"], p["drug"]))
    return {
        "_comment": "CPIC level A gene-drug pairs. Built by scripts/build_cpic_level_a_pairs.py; never hand-edited.",
        "source": URL, "license": "CC0 1.0 Universal (CPIC curated content; CPIC database and API bound by the same terms)",
        "license_url": "https://www.clinpgx.org/page/dataUsagePolicy",
        "attribution": f"Clinical Pharmacogenetics Implementation Consortium (CPIC) database, https://api.cpicpgx.org/v1/, accessed {date_accessed}. "
                       "CPIC content is updated over time; confirm current guidance at https://www.clinpgx.org.",
        "date_accessed": date_accessed, "raw_sha256": {"pair_view_level_a.json": hashlib.sha256(raw_bytes).hexdigest()}, "n_pairs": len(pairs), "pairs": pairs,
    }


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--raw", help="a saved response of the pair_view request")
    g.add_argument("--fetch", action="store_true", help="download the response")
    ap.add_argument("--date", default=None, help="date accessed (default: today); with --raw, pass the date the file was downloaded")
    a = ap.parse_args(argv)
    if a.fetch:
        with urllib.request.urlopen(URL, timeout=60) as r:
            raw = r.read()
    else:
        raw = Path(a.raw).read_bytes()
    doc = build(raw, a.date or dt.date.today().isoformat())
    OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}: {doc['n_pairs']} pairs, sha256 {doc['raw_sha256']['pair_view_level_a.json'][:12]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
