# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Append one condition to the pediatric registry from a JSON spec (the registry's 111th and later conditions, 2026-10-13).

The first 110 conditions came from the stage-3 evidence map. A condition added afterwards has no spreadsheet row, so its descriptive fields come
from a spec file and its calculation slot starts as `awaiting_calculation` (the shape of every other unmodelled row); tools.build_pediatric_models
then fills the slot from the model and tools.sync_pediatric_wiring writes `engine_wiring`. Idempotent: an id already present is left as it is.

    python3 -m tools.add_pediatric_condition docs/research/pediatric/inputs/ped111_condition.json
"""
from __future__ import annotations
# Restructure Phase 6: `tools.add_pediatric_condition` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.add_pediatric_condition"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "add_pediatric_condition", _sys.modules[__name__])

import copy
import json
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
REG = ROOT / "data" / "pediatric_registry" / "registry.json"
REQUIRED = ("id", "condition", "genes", "frequency", "rusp", "childhood_action", "short_variant", "readiness", "repo", "research")


def add(spec: dict, path: pathlib.Path = REG) -> str:
    missing = [k for k in REQUIRED if k not in spec]
    if missing:
        raise SystemExit(f"spec lacks {missing}")
    doc = json.loads(path.read_text(encoding="utf-8"))
    conds = doc["conditions"]
    present = next((c for c in conds if c["id"] == spec["id"]), None)
    if present is not None:
        if spec.get("inputs"):        # a spec may refresh the sourced input slots of a condition it already added
            present["calculation"]["inputs"] = spec["inputs"]
            path.write_text(json.dumps(doc, indent=1, ensure_ascii=False), encoding="utf-8")
            return f"{spec['id']} already present; input slots refreshed"
        return f"{spec['id']} already present"
    n = len(conds) + 1
    if spec["id"] != f"ped{n:03d}":
        raise SystemExit(f"id {spec['id']} must be ped{n:03d}: original_rank is 1..N in order")
    template = next(c for c in conds if c["calculation"]["status"] == "awaiting_calculation")
    rec = {"id": spec["id"], "original_rank": n, "condition": spec["condition"], "genes": spec["genes"], "frequency": spec["frequency"],
           "rusp": spec["rusp"], "childhood_action": spec["childhood_action"], "short_variant": spec["short_variant"],
           "readiness": spec["readiness"], "repo": spec["repo"], "research": spec["research"],
           "calculation": copy.deepcopy(template["calculation"]), "engine_wiring": copy.deepcopy(template["engine_wiring"])}
    if spec.get("inputs"):
        rec["calculation"]["inputs"] = spec["inputs"]
    conds.append(rec)
    path.write_text(json.dumps(doc, indent=1, ensure_ascii=False), encoding="utf-8")
    return f"added {spec['id']} as condition {n}"


if __name__ == "__main__":
    print(add(json.loads(pathlib.Path(sys.argv[1]).read_text(encoding="utf-8"))))
