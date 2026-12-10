# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Gene to economic pathway. One place, so lookups cannot disagree.

Several modules needed this mapping and each had its own copy, which is
how two lookups for the same gene drift into different answers. It lives
here once. A gene with no entry returns nothing rather than a guess.
"""
from __future__ import annotations
# Restructure Phase 5: `econ.gene_to_pathway` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.gene_to_pathway"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "gene_to_pathway", _sys.modules[__name__])

_GENE_TO_PATHWAY: dict[str, str] = {
    "CYP2C19": "clopidogrel",
    "CYP2C9": "warfarin_dosing",
    "VKORC1": "warfarin_dosing",
    "SLCO1B1": "simvastatin_myopathy_avoidance",
    "CYP3A5": "tacrolimus_dosing",
    "TPMT": "thiopurines_azathioprine_6_mercaptopurine",
    "NUDT15": "thiopurines_azathioprine_6_mercaptopurine",
    "HLA-B*57:01": "abacavir",
    "UGT1A1": "irinotecan_dosing",
    "CYP2D6": "codeine_antidepressant_metabolism",
    "LDLR": "familial_hypercholesterolemia",
    "APOB": "familial_hypercholesterolemia",
    "PCSK9": "familial_hypercholesterolemia",
    # HEREDITARY CANCER. Absent from a first version, which is why those
    # rows kept failing on identity: with no entry here they never got a
    # canonical id and their identity degraded to a rendered label.
    "BRCA1": "hereditary_breast_ovarian",
    "BRCA2": "hereditary_breast_ovarian",
    "PALB2": "hereditary_breast_ovarian",
    "MLH1": "lynch_syndrome",
    "MSH2": "lynch_syndrome",
    "MSH6": "lynch_syndrome",
    "PMS2": "lynch_syndrome",
}


def pathway_for_gene(gene: str) -> str:
    return _GENE_TO_PATHWAY.get(str(gene).upper(), "")


def genes_sharing_pathway(pathway: str) -> tuple[str, ...]:
    """Genes that intentionally share one decision, so they are not
    double-counted against each other."""
    return tuple(sorted(g for g, p in _GENE_TO_PATHWAY.items()
                        if p == pathway))
