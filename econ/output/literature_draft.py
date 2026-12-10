# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Offline reader for the draft literature dossiers (tools/literature_dossier.py builds them). 2026-10-19.

THIS MODULE NEVER USES THE NETWORK, and a test keeps it that way: the pipeline looks a finding's gene up in `data/literature_dossiers/`
and nothing else. The reason is privacy. The genes a person carries pathogenic variants in are their findings; a lookup triggered by their
genome would tell an outside service which genes those are. The dossiers are built beforehand, from public gene lists, by a separate tool
that never reads a genome.

A DOSSIER IS NOT A MODEL. It holds sentences of PubMed abstracts that state a number about prevalence, penetrance, treatment effect or
utilities and costs, each with its PMID, tier `draft_unverified`. Nothing here feeds any health-economic total, headline or qualified
surface (a test pins that), and the registry loader refuses a `draft_unverified` parameter in a model. Promoting a dossier to a priced
model is a human step: read the sources, then enter the values with their own tier.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.literature_draft` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.literature_draft"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "literature_draft", _sys.modules[__name__])

import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DOSSIER_DIR = ROOT / "data" / "literature_dossiers"
TIER = "draft_unverified"
TOPIC_LABEL = {"prevalence_incidence": "Prevalence or incidence", "penetrance": "Penetrance or lifetime risk",
               "treatment_effect": "Treatment or screening effect", "utility_cost": "Utilities or costs"}


def dossier_for(gene: str, directory: Path | None = None) -> dict | None:
    """The drafted dossier for a gene symbol, or None. Read from disk only."""
    p = Path(directory or DOSSIER_DIR) / f"{str(gene).upper()}.json"
    try:
        d = json.loads(p.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return d if d.get("tier") == TIER and d.get("gene") else None


def genes_with_a_model() -> set[str]:
    """Genes that already have a health-economic argument in this program, from any source: the pediatric registry's modeled conditions,
    the main engine's monetized gene anchors (BRCA1/2, Lynch, the lipid genes) and the pharmacogene tables. A finding in any other gene has
    no priced argument, which is the case a dossier is for. Genes the engine deliberately does NOT monetize (econ.gene_anchors.NOT_VALUED_GENES)
    count as having none."""
    genes: set[str] = set()
    try:
        reg = json.loads((ROOT / "data" / "pediatric_registry" / "registry.json").read_text(encoding="utf-8"))["conditions"]
        for c in reg:
            if (c.get("calculation") or {}).get("status") in ("modeled", "modelled_not_wired"):
                for g in c.get("genes") or []:
                    genes.add(str(g).split(" ")[0].strip().upper())
    except (OSError, ValueError, KeyError):
        pass
    try:
        from econ.parameters.gene_anchors import GENE_ANCHORS
        genes |= {g.upper() for g, a in GENE_ANCHORS.items() if a.get("coi_key")}
    except (ImportError, AttributeError):
        pass
    try:
        from econ.totals.health_economics import PGX_ECONOMICS
        genes |= {g.upper() for g in PGX_ECONOMICS}
    except (ImportError, AttributeError):
        pass
    return genes


_UNINFORMATIVE = {"not provided", "not specified", "inborn genetic diseases", "see cases", "none", ""}


def short_condition(raw: str | None, keep: int = 2) -> str:
    """ClinVar's condition field is every submitted name joined by '|'. The first informative names, and how many more there are."""
    names = []
    for n in str(raw or "").replace("_", " ").split("|"):
        n = n.strip()
        if n.lower() in _UNINFORMATIVE or n in names:
            continue
        names.append(n)
    if not names:
        return ""
    return "; ".join(names[:keep]) + (f" (+{len(names) - keep} more)" if len(names) > keep else "")


def findings_without_a_model(cvr: dict) -> list[dict]:
    """ClinVar pathogenic findings (one row per gene) whose gene has no health-economic model."""
    have = genes_with_a_model()
    seen, out = set(), []
    for f in (cvr or {}).get("findings") or []:
        g = str(f.get("gene") or "").upper()
        if g and g not in have and g not in seen:
            seen.add(g)
            out.append({"gene": g, "condition": short_condition(f.get("condition"))})
    return out


def dossier_rows(cvr: dict, directory: Path | None = None) -> list[dict]:
    """For each finding without a model: its gene, condition, and dossier (or None when none was drafted)."""
    return [{**r, "dossier": dossier_for(r["gene"], directory)} for r in findings_without_a_model(cvr)]
