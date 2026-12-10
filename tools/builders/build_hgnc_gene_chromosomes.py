# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The chromosome of each gene symbol the curated table and the carrier panel print, from the HGNC complete set (E-423, 2026-11-28): `data/hgnc_gene_chromosomes.json`.

    python3 -m tools.builders.build_hgnc_gene_chromosomes --hgnc hgnc_complete_set.txt

WHY. The curated-row identity check (`core/curated_name_identity.py`) asks whether the gene a row names lies on the chromosome its rsID is placed on. It used to read ClinVar's distilled tables for the
gene's chromosome, so with no ClinVar table installed it did not run at all, and for a gene with no ClinVar record it said nothing: review round R8 found 82 of 609 curated rows naming a gene on another
chromosome than their rsID, and the flag reached nobody in a bare run. HGNC is the authority for where a gene lies, and a committed snapshot of it makes the check run in every run.

WHAT IT RECORDS. For every symbol in `data/snp_database.json` and `core/carrier_variants.py`: the chromosome or chromosomes of the approved gene it names, and how it was found (the approved symbol, a previous
symbol, or an alias, with the approved symbol or symbols that now carry it; an alias or previous symbol that HGNC gives to several genes keeps the chromosomes of all of them, so a row is flagged only when its rsID is on none of them). A symbol HGNC does not
know (a region, a protein or a pathway label) is not recorded and is not checked. Input: the HGNC bulk file, which is public (CC0); its size, date and SHA-256 go into the output.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "data" / "hgnc_gene_chromosomes.json"
_LOCUS = re.compile(r"^(\d{1,2}|X|Y)(?=[pq]|$)")


def chromosomes_of(location: str) -> list[str]:
    """The chromosomes in an HGNC `location` ("17q21.31", "7q31.1-q31.2", "Xp22.33 and Yp11.32", "mitochondria"); [] for "unplaced" and the like."""
    out: list[str] = []
    for part in re.split(r"\s+and\s+|,|;", location.strip()):
        part = part.strip()
        if part.lower() == "mitochondria":
            out.append("MT")
        elif m := _LOCUS.match(part):
            out.append(m.group(1))
    return sorted(set(out), key=lambda c: (len(c), c))


def build(hgnc: Path, symbols: set[str]) -> dict:
    raw = hgnc.read_bytes()
    rows = list(csv.DictReader(raw.decode("utf-8").splitlines(), delimiter="\t"))
    approved: dict[str, list[str]] = {}
    previous: dict[str, set[str]] = {}
    alias: dict[str, set[str]] = {}
    current: dict[tuple[str, str], set[str]] = {}               # (kind, old symbol) -> the approved symbols that carry it
    for r in rows:
        if r["status"] != "Approved":
            continue
        chroms = chromosomes_of(r["location"])
        if not chroms:
            continue
        approved[r["symbol"]] = chroms
        for key, table in (("prev_symbol", previous), ("alias_symbol", alias)):
            for s in (r[key] or "").split("|"):
                if s:
                    table.setdefault(s, set()).update(chroms)
                    current.setdefault((key, s), set()).add(r["symbol"])
    genes: dict[str, dict] = {}
    for s in sorted(symbols):
        if s in approved:
            genes[s] = {"chromosomes": approved[s], "via": "approved symbol"}
        elif s in previous:
            genes[s] = {"chromosomes": sorted(previous[s], key=lambda c: (len(c), c)), "via": "previous symbol", "current": sorted(current[("prev_symbol", s)])}
        elif s in alias:
            genes[s] = {"chromosomes": sorted(alias[s], key=lambda c: (len(c), c)), "via": "alias", "current": sorted(current[("alias_symbol", s)])}
    return {
        "source": ("HGNC complete set (https://www.genenames.org, CC0), file last modified 2026-11-23, downloaded 2026-11-28 from "
                   "storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt: "
                   f"{len(raw)} bytes, SHA-256 {hashlib.sha256(raw).hexdigest()}. Only entries with status Approved; "
                   "the chromosome is the one in the entry's `location`."),
        "not_in_hgnc": sorted(symbols - set(genes)),
        "genes": genes,
    }


def symbols_in_use() -> set[str]:
    sys.path.insert(0, str(ROOT))
    from core.carrier_variants import CARRIER_VARIANTS
    db = json.loads((ROOT / "data" / "snp_database.json").read_text(encoding="utf-8"))
    out = {str(e.get("gene") or "").strip() for e in db.values()} | {str(e.get("gene") or "").strip() for e in CARRIER_VARIANTS}
    return {s for s in out if re.match(r"^[A-Z0-9][A-Z0-9-]*$", s)}


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--hgnc", type=Path, required=True)
    a = ap.parse_args(argv)
    doc = build(a.hgnc, symbols_in_use())
    OUT.write_text(json.dumps(doc, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}: {len(doc['genes'])} symbols with a chromosome, {len(doc['not_in_hgnc'])} not in HGNC ({', '.join(doc['not_in_hgnc'][:12])} ...)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
