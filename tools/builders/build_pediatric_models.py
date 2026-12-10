# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Regenerate economist_models.json and the registry calculation slots from econ.pediatric_models."""
from __future__ import annotations
# Restructure Phase 6: `tools.build_pediatric_models` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.build_pediatric_models"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "build_pediatric_models", _sys.modules[__name__])

import json

from econ.research import pediatric_models as pm

REGISTRY = pm.OUT.parent / "registry.json"
GRADES = pm.OUT.parent / "research_grade.json"


def models_text() -> str:
    """What `economist_models.json` should hold: every model's current results (runs each model and its PSA)."""
    return json.dumps(pm.run(), indent=1, ensure_ascii=False)


def registry_text(doc: dict) -> str:
    """`registry.json` with each condition's calculation slot taken from the models; `doc` is updated in place."""
    sl = pm.slots()
    for c in doc["conditions"]:
        if c["original_rank"] in sl:
            c["calculation"].update(sl[c["original_rank"]])
        elif c.get("analyst_scenario"):
            c["calculation"].update(pm.scenario_slot(c))
            for slot in c["calculation"]["inputs"].values():
                if slot.get("value") is None and not slot.get("note"):
                    slot["note"] = ("NOT RESEARCHED: an analyst scenario; its parameters are assumptions "
                                    "(see calculation.parameters), not extracted from the literature")
    return json.dumps(doc, indent=1, ensure_ascii=False)


def research_grade_text() -> str:
    """What `research_grade.json` should hold. The grades read `economist_models.json` from disk, so it is written
    first."""
    from dataclasses import asdict

    from econ.audit import research_grade as rg
    return json.dumps(
        {"rule": rg.__doc__.split("THE RULE", 1)[1].split("NOT DECIDED HERE", 1)[0].strip(), "summary": rg.summary(),
         "models": {m: asdict(g) for m, g in sorted(rg.grades().items())}}, indent=1, ensure_ascii=False)


def write_registry(path=None):
    path = path or (pm.OUT.parent / "registry.json")
    path.write_text(registry_text(json.loads(path.read_text(encoding="utf-8"))), encoding="utf-8")


if __name__ == "__main__":
    pm.OUT.write_text(models_text(), encoding="utf-8")
    write_registry()
    GRADES.write_text(research_grade_text(), encoding="utf-8")
    print("wrote", pm.OUT, "the registry slots and research_grade.json")
