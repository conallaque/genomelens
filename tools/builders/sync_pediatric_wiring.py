# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Write each pediatric registry condition's `engine_wiring` from what the engine actually prices.

The registry's `engine_wiring.wired` was hand-kept and went stale: every condition said `false` while
econ/pediatric_registry_values.build priced 57 of them. The engine is the truth, so this reads the rows it builds
(econ.modeled_total.CARRIER_VALUES, keys `carrier_ped_<id>` or `carrier_ped_<id>_<gene>`) and writes them back.
tests/unit/test_pediatric_wiring_flag.py fails whenever the two disagree, so the flag cannot drift again.

    python3 -m tools.sync_pediatric_wiring          # rewrite data/pediatric_registry/registry.json
    python3 -m tools.sync_pediatric_wiring --check  # exit 1 if the registry is out of date
"""
from __future__ import annotations
# Restructure Phase 6: `tools.sync_pediatric_wiring` (the old name) is an alias of this module; registering it before anything else
# runs keeps an import of the old name that happens while this module loads (an import cycle) working as before.
import sys as _sys  # noqa: E402
if __name__ != "__main__" and "tools" in _sys.modules:   # as a script it stays a separate copy, as before
    _sys.modules["tools.sync_pediatric_wiring"] = _sys.modules[__name__]
    setattr(_sys.modules["tools"], "sync_pediatric_wiring", _sys.modules[__name__])

import json
import pathlib
import re
import sys

ROOT = pathlib.Path(__file__).resolve().parents[2]
REGISTRY = ROOT / "data" / "pediatric_registry" / "registry.json"
_KEY = re.compile(r"^carrier_ped_(ped\d+)(?:_.+)?$")


def engine_rows() -> dict[str, list[str]]:
    """Registry id -> the engine row keys built for it."""
    sys.path.insert(0, str(ROOT))
    from econ.totals import modeled_total as MT
    out: dict[str, list[str]] = {}
    for cv in MT.CARRIER_VALUES:
        m = _KEY.match(cv.key)
        if m:
            out.setdefault(m.group(1), []).append(cv.key)
    return {k: sorted(v) for k, v in out.items()}


def wiring_for(cond: dict, rows: dict[str, list[str]]) -> dict:
    keys = rows.get(cond["id"], [])
    calc = cond.get("calculation") or {}
    if keys:
        return {"wired": True, "producer_key": keys if len(keys) > 1 else keys[0], "requires_min_age": False,
                "notes": ("priced by econ/pediatric_registry_values.build from calculation.parameters"
                          + (" (one row per gene)" if len(keys) > 1 else "") + "; rows are built with min_age 0. "
                          "Written by tools/sync_pediatric_wiring.py from the engine, not by hand.")}
    why = calc.get("not_wired_reason") or {"awaiting_calculation": "no calculation yet",
                                           "modelled_not_wired": "modeled but held from pricing"}.get(calc.get("status"), "")
    return {"wired": False, "producer_key": None, "requires_min_age": False,
            "notes": (f"not priced: {why}. " if why else "not priced. ")
                     + "Written by tools/sync_pediatric_wiring.py from the engine, not by hand."}


def sync(doc: dict, rows: dict[str, list[str]]) -> list[str]:
    """Update `doc` in place; return the ids whose wiring changed."""
    changed = []
    for c in doc["conditions"]:
        new = wiring_for(c, rows)
        if c.get("engine_wiring") != new:
            c["engine_wiring"] = new
            changed.append(c["id"])
    return changed


def main(argv: list[str]) -> int:
    text = REGISTRY.read_text(encoding="utf-8")
    doc = json.loads(text)
    changed = sync(doc, engine_rows())
    if "--check" in argv:
        if changed:
            print(f"registry wiring out of date for {len(changed)} condition(s): {', '.join(changed[:10])}"
                  + (" ..." if len(changed) > 10 else "") + ". Run python3 -m tools.sync_pediatric_wiring")
            return 1
        print("registry wiring matches the engine")
        return 0
    REGISTRY.write_text(json.dumps(doc, indent=1, ensure_ascii=False), encoding="utf-8")
    wired = sum(1 for c in doc["conditions"] if c["engine_wiring"]["wired"])
    print(f"wrote {REGISTRY.relative_to(ROOT)}: {wired} of {len(doc['conditions'])} conditions wired; {len(changed)} changed")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
