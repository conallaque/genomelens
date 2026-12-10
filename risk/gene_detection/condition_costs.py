# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The US cost a gene-detection condition carries (RC7 D-A-208: the project's rule, everything has a cost: a US price, else a converted
foreign one, else a labeled default).

The registry text writes `{cost:<condition id>}` where the sentence goes; `cost_sentence` fills it. The figure is the annual cost of the
treated disease, not an expected cost of carrying a variant: penetrance is incomplete for these genes and no published figure exists, so
no probability is applied here.

PAH. Watzker et al., Pharmacoeconomics 2025;43:83-91 (PMID 39395085), US claims 2019-2020 in 2020 dollars: commercially insured adults
with treated PAH, mean payer-paid $14,742 per patient per month and mean out of pocket $341 per patient per month. The commercial cohort is
used because it is the adult working-age cohort (mean age 50); Medicare fee-for-service ran $6,500 to $14,742 across payers. Annual =
12 x (14,742 + 341), restated from 2020 to the engine's price year by the one CPI-U medical care index; the restated figure is pinned in
data/gene_detection/condition_costs.json (risk/ does not import econ/) and a test recomputes it.

PVOD/PCH. No US cost of pulmonary veno-occlusive disease is published in the sources held here; the PAH figure is transferred and labeled
Estimated (assumption). PVOD is managed by PAH centers and often treated as PAH before diagnosis (Welch, Genet Med, 2023, p. 2).
"""
from __future__ import annotations

import json
import re
from functools import lru_cache
from pathlib import Path

from core import provenance_labels as pl

_DATA = Path(__file__).resolve().parents[2] / "data" / "gene_detection" / "condition_costs.json"


@lru_cache(maxsize=1)
def _pah() -> dict:
    return json.loads(_DATA.read_text(encoding="utf-8"))["pah"]


def cost(cid: str) -> dict | None:
    """The cost record of a condition: value (annual, price-year US dollars), label, basis and PMID; None for a condition with none."""
    if cid not in ("pah", "pah_eif2ak4"):
        return None
    d = _pah()
    value, year = float(d["annual"]), int(d["price_year"])
    basis = (f"{d['cohort']}, mean ${d['pppm_payer']:,.0f} payer-paid plus ${d['pppm_oop']:,.0f} out of pocket per "
             f"patient per month in {d['source_price_year']} dollars ({d['source']}), times 12, restated to {year} dollars by CPI-U medical care")
    if cid == "pah":
        return {"value": value, "price_year": year, "per": "year", "label": pl.CALCULATED_FROM_PUBLISHED, "basis": basis, "pmids": ["39395085"],
                "scope": "the annual cost of treated PAH once present, not an expected cost of the variant (penetrance is incomplete and unquantified)"}
    return {"value": value, "price_year": year, "per": "year", "label": f"{pl.ESTIMATED} (assumption)", "pmids": ["39395085"],
            "basis": "no published US cost of PVOD or PCH; the PAH figure is transferred: " + basis,
            "scope": "the annual cost of treated pulmonary hypertension once present, not an expected cost of the genotype"}


def cost_sentence(cid: str) -> str:
    c = cost(cid)
    if c is None:
        raise KeyError(f"no cost record for condition {cid}")
    return (f"Cost: about ${c['value']:,.0f} a year in {c['price_year']} dollars ({c['label']}: {c['basis']}); this is {c['scope']}.")


_COST = re.compile(r"\{cost:([a-z0-9_]+)\}")


def resolve_costs(text):
    """Fill every {cost:<id>} in a registry string; anything else is returned as it is."""
    return _COST.sub(lambda m: cost_sentence(m.group(1)), text) if isinstance(text, str) else text
