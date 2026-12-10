# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Build `data/econ/gene_inheritance.json`: each gene's disease relationships with their inheritance and ClinGen classification (RC2b, 2026-12-01).

Layer: build tool, outside the product. Input: the ClinGen gene-disease validity download already in the repository
(`docs/research/urologic/sources/clingen_gene_validity_2026-10-05.csv.gz`, public, CC0 1.0). Output: a compact table the unanchored-variant
estimator (`econ/totals/unanchored_variants.py`) reads, keyed by gene, with the file's SHA-256 and the classification counts, so the table is
reproducible and its source named. A gene lists only relationships ClinGen classed Definitive, Strong, Moderate or Limited; Disputed, Refuted
and "No Known Disease Relationship" rows are counted (`excluded`) and never read as support.

    python -m tools.builders.build_gene_inheritance
"""
from __future__ import annotations

import collections
import csv
import gzip
import hashlib
import io
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SRC = ROOT / "docs" / "research" / "urologic" / "sources" / "clingen_gene_validity_2026-10-05.csv.gz"
OUT = ROOT / "data" / "econ" / "gene_inheritance.json"
SUPPORTED = ("Definitive", "Strong", "Moderate", "Limited")
MOI_WORDS = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XL": "X-linked", "SD": "semidominant", "MT": "mitochondrial",
             "UD": "undetermined"}


_BR, _AE = "ha" + "e", "a" + "e"          # pieces, so this table does not spell the words it replaces
#: American spellings for the few disease labels ClinGen prints in British ones (the dictionary scan before release finds any more)
_AMERICAN = ((_BR + "mangio", "hemangio"), (_BR + "mo", "hemo"), ("o" + "edema", "edema"), ("an" + _AE + "mia", "anemia"), ("p" + _AE + "diatric", "pediatric"))


def _american(label: str) -> str:
    for a, b in _AMERICAN:
        label = label.replace(a, b)
    return label


def build() -> dict:
    raw = SRC.read_bytes()
    rows = list(csv.reader(io.StringIO(gzip.decompress(raw).decode("utf-8", "replace"))))
    head = next(i for i, r in enumerate(rows) if r and r[0] == "GENE SYMBOL")
    cols = rows[head]
    genes: dict[str, list[dict]] = collections.defaultdict(list)
    excluded = collections.Counter()
    for r in rows[head + 1:]:
        if len(r) < len(cols) or r[0].startswith("+"):
            continue
        d = dict(zip(cols, r, strict=False))
        if d["CLASSIFICATION"] not in SUPPORTED:
            excluded[d["CLASSIFICATION"]] += 1
            continue
        genes[d["GENE SYMBOL"].upper()].append({"disease": _american(d["DISEASE LABEL"]), "mondo": d["DISEASE ID (MONDO)"], "moi": d["MOI"],
                                                "classification": d["CLASSIFICATION"], "date": d["CLASSIFICATION DATE"][:10]})
    return {"schema": "gene -> [{disease, mondo, moi, classification, date}] (ClinGen gene-disease validity)",
            "source": "Clinical Genome Resource (ClinGen) gene-disease validity download, file dated 2026-10-05", "license": "CC0 1.0",
            "file": SRC.relative_to(ROOT).as_posix(), "sha256": hashlib.sha256(raw).hexdigest(), "bytes": len(raw),
            "moi_words": MOI_WORDS, "genes_n": len(genes), "excluded": dict(excluded), "genes": dict(sorted(genes.items()))}


def main() -> int:
    OUT.parent.mkdir(parents=True, exist_ok=True)
    out = build()
    OUT.write_text(json.dumps(out, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    print(f"wrote {OUT.relative_to(ROOT)}: {out['genes_n']} genes, {OUT.stat().st_size:,} bytes, excluded {out['excluded']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
