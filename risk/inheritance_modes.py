# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Each gene's inheritance modes from ClinGen, and which mode a P/LP finding's own ClinVar condition names (RC7 D-A-204, D-A-312).

`data/clingen/inheritance_modes.json` (tools/builders/build_clingen_inheritance.py) lists every Definitive, Strong or Moderate ClinGen
gene-disease curation by gene, with its mode of inheritance. `risk.clinical_variants` reads it three ways:

- a dominant gene (ACMG or curated) that ClinGen also curates for a RECESSIVE disorder: one copy keeps its dominant reading and is also a
  carrier of the recessive disorder (`recessive_disorder`), which reaches the reproductive arm;
- a gene on the recessive set that ClinGen also curates for a DOMINANT disorder: the finding reads dominant only when its own ClinVar
  condition names a dominant form (`named_dominant`). The dominant forms of HBB, HBA1 and GBA1 belong to particular variants, so the gene
  level alone never moves a carrier;
- a gene in no hand-kept set: its single ClinGen mode (`single_mode`), or none when ClinGen curates both or neither.
"""
from __future__ import annotations

import functools
import json
import re
from pathlib import Path

PATH = Path(__file__).resolve().parents[1] / "data" / "clingen" / "inheritance_modes.json"
_DOMINANT = ("AD", "SD")
_STOP = frozenset({"disease", "syndrome", "related", "type", "familial", "hereditary", "and", "with", "the", "of", "to", "due", "a", "an",
                   "disorder", "deficiency", "predisposition", "cancer"})


#: recessive disorders accepted at ClinGen Limited, by name, each with why. RAD51C: Fanconi anemia complementation group O rests on few families
#: (ClinGen Limited, 2023-12-20); the coordinator's instruction of 2026-12-02 puts it in the reproductive arm, labeled with its level.
ACCEPTED_LIMITED_RECESSIVE = {"RAD51C": "coordinator, 2026-12-02: reproductive estimate for the Fanconi anemia genes, labeled ClinGen Limited"}


@functools.lru_cache(maxsize=1)
def _doc() -> dict:
    try:
        return json.loads(PATH.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _genes() -> dict:
    return _doc().get("genes") or {}


def curations(gene: str) -> list[dict]:
    return list(_genes().get(str(gene or "").upper()) or ())


def recessive_disorder(gene: str) -> dict | None:
    """The gene's strongest recessive ClinGen curation, or None. A Limited one counts only for a gene in ACCEPTED_LIMITED_RECESSIVE."""
    rec = [c for c in curations(gene) if c["moi"] == "AR"]
    if rec:
        return rec[0]
    g = str(gene or "").upper()
    lim = (_doc().get("limited_recessive") or {}).get(g) if g in ACCEPTED_LIMITED_RECESSIVE else None
    return lim[0] if lim else None


def dominant_disorders(gene: str) -> list[dict]:
    return [c for c in curations(gene) if c["moi"] in _DOMINANT]


def single_mode(gene: str) -> str | None:
    """'AD' or 'AR' when every counted ClinGen curation of the gene has that one mode (SD counts as AD); otherwise None."""
    modes = {("AD" if c["moi"] in _DOMINANT else c["moi"]) for c in curations(gene)}
    return next(iter(modes)) if len(modes) == 1 and modes <= {"AD", "AR"} else None


def _words(text: str) -> set[str]:
    return {w for w in re.findall(r"[a-z0-9]+", text.lower()) if w not in _STOP and len(w) > 2}


def named_dominant(gene: str, clinvar_condition: str) -> dict | None:
    """The gene's dominant ClinGen curation that the finding's ClinVar condition names, or None.

    A condition names one when it says "autosomal dominant" (the first dominant curation is returned), or when every distinctive word of a
    dominant curation's disease label appears in it ("dominant beta-thalassemia" in "Beta-thalassemia, dominant inclusion body type")."""
    dom = dominant_disorders(gene)
    text = str(clinvar_condition or "")
    if not dom or not text:
        return None
    if re.search(r"autosomal[ _-]dominant", text, re.I):
        return dom[0]
    have = _words(text)
    for c in dom:
        need = _words(c["disease"])
        if need and need <= have:
            return c
    return None
