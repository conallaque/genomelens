#!/usr/bin/env python3
# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each gene's inheritance modes from ClinGen's gene-disease validity curations, for the ClinVar screen (RC7 D-A-204, D-A-312).

WHY. `risk.clinical_variants` took a P/LP finding's inheritance from four hand-kept gene sets. A gene in the recessive set was always a
"carrier, typically unaffected", even where ClinGen curates a dominant disorder of the same gene, and a dominant ACMG gene whose recessive
childhood disorder ClinGen also curates (BRCA2 and Fanconi anemia D1, the mismatch-repair genes and constitutional mismatch-repair
deficiency) was read only as "a dominant gene": no carrier meaning, no family-planning note. A gene in no set read "inheritance not
determined" even when ClinGen curates its one mode.

SOURCE. The ClinGen gene-disease validity download (`docs/research/urologic/sources/clingen_gene_validity_2026-10-05.csv.gz`, public,
https://search.clinicalgenome.org/kb/gene-validity, file dated 2026-10-05). A curation counts when its classification is Definitive,
Strong or Moderate; Limited, Disputed, Refuted and "No Known Disease Relationship" never set a mode. "SD" (semidominant) is kept as SD;
the reader places it with the dominant modes, as the ACMG map does.

OUTPUT. `data/clingen/inheritance_modes.json`: {"source": ..., "genes": {GENE: [{"moi", "disease", "mondo", "classification", "date"}, ...]},
"limited_recessive": {GENE: [...]}} sorted, one entry per counted curation; Limited recessive curations are listed apart and set no mode.

    python3 -m tools.builders.build_clingen_inheritance
"""
from __future__ import annotations

import csv
import gzip
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SOURCE = ROOT / "docs/research/urologic/sources/clingen_gene_validity_2026-10-05.csv.gz"
OUT = ROOT / "data/clingen/inheritance_modes.json"
COUNTED = ("Definitive", "Strong", "Moderate")
MODES = ("AD", "SD", "AR", "XL")


def build(source: Path = SOURCE) -> dict:
    with gzip.open(source, "rt", encoding="utf-8", newline="") as fh:
        rows = list(csv.reader(fh))
    hdr = next(i for i, r in enumerate(rows) if r and r[0] == "GENE SYMBOL")
    col = {name: j for j, name in enumerate(rows[hdr])}
    genes: dict[str, list[dict]] = {}
    limited: dict[str, list[dict]] = {}
    for r in rows[hdr + 2:]:
        if len(r) < len(col) or r[col["MOI"]] not in MODES:
            continue
        if r[col["CLASSIFICATION"]] == "Limited" and r[col["MOI"]] == "AR":
            # kept apart: a Limited recessive curation sets no mode; risk.inheritance_modes reads it only for a gene accepted by name
            limited.setdefault(r[col["GENE SYMBOL"]], []).append({
                "moi": "AR", "disease": r[col["DISEASE LABEL"]], "mondo": r[col["DISEASE ID (MONDO)"]],
                "classification": "Limited", "date": r[col["CLASSIFICATION DATE"]][:10]})
            continue
        if r[col["CLASSIFICATION"]] not in COUNTED:
            continue
        genes.setdefault(r[col["GENE SYMBOL"]], []).append({
            "moi": r[col["MOI"]], "disease": r[col["DISEASE LABEL"]], "mondo": r[col["DISEASE ID (MONDO)"]],
            "classification": r[col["CLASSIFICATION"]], "date": r[col["CLASSIFICATION DATE"]][:10]})
    for v in genes.values():
        v.sort(key=lambda e: (e["moi"], COUNTED.index(e["classification"]), e["disease"]))
    return {"source": f"ClinGen gene-disease validity, {source.name} (Definitive, Strong or Moderate curations only)",
            "genes": dict(sorted(genes.items())), "limited_recessive": dict(sorted(limited.items()))}


def main() -> int:
    doc = build()
    OUT.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n", encoding="utf-8")
    print(f"{len(doc['genes']):,} genes -> {OUT.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
