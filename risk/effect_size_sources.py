# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The PubMed record behind each polygenic panel's and each PheWAS trait's typed effect sizes (E-426, review round R8-10, 2026-11-28).

Layer: risk. Reads `data/validation/effect_size_sources.json` (built by `tools/research/build_effect_size_sources.py`): per panel and per trait, the PubMed IDs of the studies its typed `reference` ("Willer 2013 GLGC + Klarin 2017")
identifies, how each was identified, and what could not be. It adds no number and no claim about a number: it says which paper to open. A table with no entry, or an entry with neither an ID nor a reason, is a test failure
(`tests/unit/test_effect_size_sources.py`), so a panel or trait added later cannot arrive without its source.
"""
from __future__ import annotations

import functools
import json
from pathlib import Path

DATA = Path(__file__).resolve().parent.parent / "data" / "validation" / "effect_size_sources.json"


@functools.lru_cache(maxsize=1)
def _doc() -> dict:
    try:
        return json.loads(DATA.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def sources(table: str, name: str) -> dict:
    """The entry of a polygenic panel (`table` "prs") or a PheWAS trait ("phewas"), or {} when there is none."""
    return dict((_doc().get(table) or {}).get(name) or {})


def pmids(table: str, name: str) -> list[str]:
    return list(sources(table, name).get("pmids") or [])


def pmid_text(table: str, name: str) -> str:
    """"PMID 26343387, 30309464" for a report's source line, or "" when the reference identifies no record."""
    ids = pmids(table, name)
    return ("PMID " if len(ids) == 1 else "PMIDs ") + ", ".join(ids) if ids else ""
