# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""ClinGen gene-disease validity for each gene of a gene-detection condition, from the committed sync (`data/clingen/gene_validity.json`, built by tools/builders/build_clingen_validity.py). P1.5, 2026-12-01.

Layer: L2 interpretation (reads committed data only). `for_condition(cid, genes)` returns {gene: state} where state is one of
  matched                         ClinGen's classification for the disease the condition means, its disease, MONDO ID, mode of inheritance, date, expert panel and how the match was made;
  not_curated_for_this_disease    ClinGen curated the gene for other diseases only (listed);
  not_curated                     ClinGen has no curation of the gene;
  not_synced                      the condition is not in the committed sync (a condition added since the last build): rebuild the sync.
Each carries the provenance label `Published` (ClinGen prints the classification) and a citation line naming the download. The condition's own `validity` grade is not changed here.
"""
from __future__ import annotations

import json
from functools import cache
from pathlib import Path

from core import provenance_labels as PL

PATH = Path(__file__).resolve().parents[2] / "data" / "clingen" / "gene_validity.json"
FIELDS = ("state", "classification", "disease", "mondo", "moi", "date", "gcep", "how", "why", "other_curations", "also")


@cache
def _doc() -> dict:
    return json.loads(PATH.read_text(encoding="utf-8")) if PATH.exists() else {"matches": {}, "provenance": {}}


def citation() -> str:
    return str(_doc().get("provenance", {}).get("citation") or "")


def for_condition(cid: str, genes) -> dict[str, dict]:
    m = _doc()["matches"].get(cid) or {}
    out = {}
    for g in genes:
        e = m.get(g)
        if e is None:
            out[g] = {"state": "not_synced", "classification": None, "why": "this condition is not in the committed ClinGen sync; rebuild it", "label": None, "citation": ""}
            continue
        out[g] = {k: e[k] for k in FIELDS if k in e} | {"label": PL.PUBLISHED, "citation": citation()}
    return out
