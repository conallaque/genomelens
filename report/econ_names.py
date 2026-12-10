# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Plain names for the economics ledger's raw ids (RC7 G7, the coordinator's ruling of 2026-12-03).

Layer: report. The ledger printed `benefit:modeled:clopidogrel_stroke`, `prospective_child` and the input name `marginal_cost_fraction` as text. A reader sees `plain_id(raw)`; the raw id stays in a `data-econ-id` attribute on the same cell for anything that must match on it.
The names are made from the id (underscores to spaces, a kind in parentheses, known acronyms upper-cased) except the few in OVERRIDES, which are written out.
"""
from __future__ import annotations

import re

#: ids whose generic name would be wrong or unclear, written out by hand
OVERRIDES = {"prospective_child": "Prospective child (reproductive)", "marginal_cost_fraction": "Marginal-cost share"}
_ACRONYMS = {"prs", "pgx", "nmb", "ascvd", "hf", "dpyd", "hla", "cad", "mace", "qaly", "icer", "voi", "ldl", "apoe", "snp", "cnv"}
_KINDS = {"modeled": "modeled"}


def _words(key: str) -> str:
    out = []
    for i, w in enumerate(re.split(r"[_\s]+", key.strip())):
        if not w:
            continue
        out.append(w.upper() if (w.lower() in _ACRONYMS or re.fullmatch(r"[a-z]+\d+[a-z]*\d*", w.lower())) else (w.capitalize() if i == 0 else w.lower()))
    return " ".join(out)


def plain_id(raw) -> str:
    """A reader's name for a ledger id, or "—" for none."""
    s = str(raw or "").strip()
    if not s:
        return "—"
    if s in OVERRIDES:
        return OVERRIDES[s]
    s = s[len("benefit:"):] if s.startswith("benefit:") else s
    parts = [p for p in s.split(":") if p]
    if not parts:
        return "—"
    last = _words(parts[-1])
    kinds = [_KINDS.get(p, p) for p in parts[:-1]]
    if parts[-1] in OVERRIDES:
        last = OVERRIDES[parts[-1]]
    return last + (f" ({' '.join(kinds)})" if kinds else "")
