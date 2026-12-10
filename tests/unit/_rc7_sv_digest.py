# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Helper for test_pgx_simvastatin_voriconazole_cards_match_cpic: the digests of every string the project's narrow exception does NOT cover."""
from __future__ import annotations

import hashlib
import json
import os

import pandas as pd

#: the only two cards the project's 2026-12-02 exception lets change ("lets update it to match the data", D-A-301 and D-A-302)
EXEMPT = {("SLCO1B1", "Simvastatin"), ("CYP2C19", "Voriconazole (antifungal)")}

#: a fixed synthetic call set for the top-drugs screen; the digest is of its tiers and every string in them
CALLS = {"CYP2C19": "PM", "CYP2D6": "PM", "SLCO1B1": "IM", "CYP2C9": "NM", "CYP3A5": "NM", "TPMT": "IM", "DPYD": "IM"}


def _sha(obj) -> str:
    return hashlib.sha256(json.dumps(obj, sort_keys=True, ensure_ascii=False, default=str).encode()).hexdigest()


def gene_cards_digest() -> dict[str, str]:
    """gene -> digest of everything on its card, with the two exempt drugs' rows left out."""
    from pgx.core import GENES
    out = {}
    for gene, d in sorted(GENES.items()):
        card = {k: v for k, v in d.items() if k != "drug_recs"}
        card["drug_recs"] = [r for r in d.get("drug_recs", []) if (gene, r.get("drug")) not in EXEMPT]
        out[gene] = _sha(card)
    return out


def top_drugs_digest() -> str:
    from pgx import top_drugs as t
    old = os.environ.get("GENOMELENS_BUILD")
    os.environ["GENOMELENS_BUILD"] = "research"
    try:
        per_gene = {g: {"phenotype": c, "phenotype_code": c} for g, c in CALLS.items()}
        res = t.analyze_top_drugs(pd.DataFrame({"genotype": []}), {"per_gene": per_gene})
    finally:
        if old is None:
            os.environ.pop("GENOMELENS_BUILD", None)
        else:
            os.environ["GENOMELENS_BUILD"] = old
    return _sha({k: res[k] for k in ("actionable", "typed_normal", "pgx_relevant", "no_pgx") if k in res})
