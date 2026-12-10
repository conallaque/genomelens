#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build data/cpic_cc0/pair_levels.json: every CPIC gene-drug pair with its CPIC level, from CPIC's own database (CC0). Lane D, E-428, 2026-11-28.

WHY. `data/cpic_cc0/drug_table.json` holds one level per DRUG, and the pharmacist list printed it for every gene of a row: "sertraline (CYP2B6, CYP2C19) CPIC level A", where CPIC's `pair_view` gives CYP2C19 with
sertraline at A and CYP2B6 at B. A level belongs to a gene and a drug together (E-428, from review round R8). This file is the whole `pair_view` (A, A/B, B, B/C, C, C/D, D and the retired pairs), one row per pair, so a card can
say the level of each gene it lists. `scripts/build_cpic_level_a_pairs.py` builds the level A subset the economics reads.

One row per pair: gene, drug, CPIC level, ClinPGx level, the guideline's name, and whether the pair is provisional. CPIC's curated content is CC0 1.0 Universal (the repo's data-license table, `cpic_cc0`); the API and database ask
for the URL, the date accessed and the version to be cited, which the file carries.

usage:
  python3 scripts/build_cpic_pair_levels.py --raw pair_view_all.json --date 2026-11-28     build from a saved response
  python3 scripts/build_cpic_pair_levels.py --fetch                                        download (about 175 KB), then build
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "data" / "cpic_cc0" / "pair_levels.json"
URL = "https://api.cpicpgx.org/v1/pair_view?order=genesymbol,drugname"
LEVELS = {"A", "A/B", "B", "B/C", "C", "C/D", "D", "Retired"}


def build(raw_bytes: bytes, date_accessed: str) -> dict:
    rows = json.loads(raw_bytes)
    if not isinstance(rows, list) or not rows or any(r.get("cpiclevel") not in LEVELS for r in rows):
        raise SystemExit("the response is not a list of CPIC pairs with a CPIC level")
    pairs = [{"gene": r["genesymbol"], "drug": r["drugname"], "cpic_level": r["cpiclevel"], "clinpgx_level": r.get("clinpgxlevel"), "guideline": r.get("guidelinename"),
              "provisional": bool(r.get("provisional"))} for r in rows]
    pairs.sort(key=lambda p: (p["gene"], p["drug"]))
    if len({(p["gene"], p["drug"]) for p in pairs}) != len(pairs):
        raise SystemExit("a gene and drug occur twice")
    return {
        "_comment": "Every CPIC gene-drug pair with its CPIC level. Built by scripts/build_cpic_pair_levels.py; never hand-edited.",
        "source": URL, "license": "CC0 1.0 Universal (CPIC curated content; CPIC database and API bound by the same terms)",
        "license_url": "https://www.clinpgx.org/page/dataUsagePolicy",
        "attribution": f"Clinical Pharmacogenetics Implementation Consortium (CPIC) database, https://api.cpicpgx.org/v1/, accessed {date_accessed}. "
                       "CPIC content is updated over time; confirm current guidance at https://www.clinpgx.org.",
        "date_accessed": date_accessed, "raw_sha256": {"pair_view_all.json": hashlib.sha256(raw_bytes).hexdigest()}, "n_pairs": len(pairs), "pairs": pairs,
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
    print(f"wrote {OUT.relative_to(ROOT)}: {doc['n_pairs']} pairs, sha256 {doc['raw_sha256']['pair_view_all.json'][:12]}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
