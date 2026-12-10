# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The condition name a ClinVar finding prints (RC7 H-06).

ClinVar's CLNDN field holds the submitters' condition names joined by "|", and a submitter that names none writes a placeholder ("not
provided", "not specified", "see cases"). The report printed that placeholder as if it were a disease. Here the placeholders are dropped;
when nothing is left, the gene's ClinGen gene-disease curation (data/clingen/gene_validity.json, with its MONDO id) names the condition,
strongest classification first; with no curation either, the row says the submitter named no condition.

Display only: the finding's own "condition" field is unchanged, because inheritance and keratoconus readings match on it.
"""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

PLACEHOLDERS = ("not provided", "not specified", "see cases")
NOT_NAMED = "condition not named by the submitter"
_RANK = {"Definitive": 0, "Strong": 1, "Moderate": 2, "Limited": 3}
_MOI = {"AD": "autosomal dominant", "AR": "autosomal recessive", "XL": "X-linked", "SD": "semidominant", "MT": "mitochondrial",
        "UD": "inheritance undetermined", "XLR": "X-linked recessive", "XLD": "X-linked dominant"}
_VALIDITY = Path(__file__).resolve().parents[1] / "data" / "clingen" / "gene_validity.json"


@lru_cache(maxsize=1)
def _curated() -> dict[str, list[dict]]:
    try:
        rows = json.loads(_VALIDITY.read_text(encoding="utf-8")).get("rows") or []
    except (OSError, ValueError):
        return {}
    out: dict[str, list[dict]] = {}
    for r in rows:
        if r.get("classification") in _RANK and r.get("disease"):
            out.setdefault(str(r.get("gene")), []).append(r)
    for v in out.values():
        v.sort(key=lambda r: (_RANK[r["classification"]], r["disease"]))
    return out


def named_conditions(raw) -> list[str]:
    """The submitter-named conditions of a CLNDN string, placeholders dropped."""
    parts = [p.strip() for p in str(raw or "").replace("_", " ").split("|")]
    return [p for p in parts if p and p.lower() not in PLACEHOLDERS]


def condition_display(raw, gene) -> str:
    """What a finding row prints as its condition."""
    named = named_conditions(raw)
    if named:
        return "; ".join(dict.fromkeys(named))
    cur = _curated().get(str(gene or ""))
    if cur:
        # every disease at the gene's strongest ClinGen tier, each with its inheritance mode: a gene curated for a dominant and a recessive
        # disease (BRCA1: cancer predisposition and Fanconi anemia S) is not narrowed to one the finding's zygosity may not fit
        cls = cur[0]["classification"]
        top = [r for r in cur if r["classification"] == cls]
        names = "; ".join(f"{r['disease']} ({_MOI.get(r.get('moi'), r.get('moi') or 'inheritance not stated')}"
                          + (f", {r['mondo']}" if r.get("mondo") else "") + ")" for r in top)
        return f"{names} (ClinVar submitter named no condition; ClinGen rates {gene} {cls} for {'it' if len(top) == 1 else 'each'})"
    return NOT_NAMED
