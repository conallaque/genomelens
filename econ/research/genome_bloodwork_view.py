# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The genome x bloodwork state ladder, resolved by the real resolver.

Presentation support only: this module runs `core.genome_phenotype` over
SYNTHETIC laboratory panels and reports what came back. It decides nothing
clinical and computes no economics. The ladder is the clearest demonstration
GenomeLens has of its own thesis -- that bloodwork changes the clinical
INTERPRETATION and the realization state without automatically creating more
dollars -- so the report shows it resolved rather than described.

Every panel below is invented for illustration. No personal bloodwork is read.
"""

from __future__ import annotations
# Restructure Phase 5: `econ.genome_bloodwork_view` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__":   # run as a script, it stays a separate copy, as before
    _sys.modules["econ.genome_bloodwork_view"] = _sys.modules[__name__]
    setattr(_sys.modules["econ"], "genome_bloodwork_view", _sys.modules[__name__])

SYNTHETIC_PANELS = [
    ("no relevant labs", {}),
    ("normal iron studies", {"ferritin": 120, "iron": 90, "tibc": 330}),
    ("elevated ferritin and saturation",
     {"ferritin": 640, "iron": 165, "tibc": 300}),
    ("elevated iron studies with raised ALT",
     {"ferritin": 640, "iron": 165, "tibc": 300, "alt": 95}),
    ("high ferritin, normal saturation",
     {"ferritin": 640, "iron": 80, "tibc": 350}),
]

_PLAIN = {
    "unresolved": "Biochemical state unresolved",
    "not_expressing": "Genetically at risk, not expressing now",
    "expressing": "Biochemical expression present",
    "organ_involvement_suspected": "Expression with possible organ involvement",
    "partial_or_conflicting": "Markers disagree -- repeat or complete panel",
}
_MEANING = {
    "unresolved": "An unmeasured ferritin is not a normal ferritin. The "
                  "genotype stands and current expression is simply unknown.",
    "not_expressing": "Surveillance, not treatment. A normal result dates "
                      "the absence of expression; it does not remove the "
                      "genotype.",
    "expressing": "The management pathway may be currently indicated. "
                  "Confirm with clinical-grade testing.",
    "organ_involvement_suspected": "Raised transaminases are consistent with "
                                   "hepatic involvement and are not "
                                   "diagnostic of it.",
    "partial_or_conflicting": "Ferritin rises with inflammation, alcohol and "
                              "fatty liver, so ferritin alone is not iron "
                              "overload.",
}


def bloodwork_state_ladder() -> dict:
    """Resolve the HFE iron ladder over synthetic panels."""
    from core.clinical_measurement import (MeasurementSet,
                                           measurement_set_from_labs)
    from core.genome_phenotype import HFE_IRON

    rungs = []
    for label, labs in SYNTHETIC_PANELS:
        ms = (measurement_set_from_labs(labs, sex="M", timestamp="2026-06-01")
              if labs else MeasurementSet(sex="M"))
        r = HFE_IRON.resolve(ms, sex="M")
        rungs.append({
            "labs_label": label,
            "markers": sorted(labs) or [],
            "values": [{"marker": b, "value": v, "status": st}
                       for b, v, st in r.phenotype.values],
            "phenotype_state": r.phenotype.state.value,
            "expression_state": r.expression.value,
            "plain": _PLAIN.get(r.expression.value, r.expression.value),
            "meaning": _MEANING.get(r.expression.value, ""),
            "supports_treatment": r.supports_treatment_pathway,
            "management": r.management_implication,
            "caveat": r.caveat,
            "markers_missing": list(r.phenotype.markers_missing),
        })
    return {
        "genotype": "HFE C282Y/C282Y (synthetic)",
        "confirmatory_markers": list(HFE_IRON.requirement.confirmatory),
        "supporting_markers": list(HFE_IRON.requirement.supporting),
        "organ_markers": list(HFE_IRON.organ_markers),
        "rationale": HFE_IRON.requirement.rationale,
        "rungs": rungs,
        "thesis": "Bloodwork changes the clinical interpretation and the "
                  "realization state. It does not automatically create more "
                  "dollars -- and where it confirms expression, the value "
                  "attributable to the genome can fall, because the "
                  "chemistry would have prompted the same workup.",
    }
