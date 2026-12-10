# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The biomarker table in `core` is complete without the wellness layer.

Phase 7 (2026-11-15) moved the biomarker reference table to `core/biomarkers.py`, so lower layers could read it, but
the derived markers (transferrin saturation, FIB-4, eGFR, non-HDL cholesterol and the rest) stayed in
`wellness/bloodwork.py`, which added them to the core table when it was imported. Code that read the table through
`core` alone saw none of them, and iron-panel tests failed when run on their own. Since 2026-11-16 the derived
markers live beside the table. Each check runs in a fresh interpreter, so no other test's imports can fill the gap.
"""
from __future__ import annotations

import json
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _table(*modules: str) -> dict:
    code = ("import json, importlib\n"
            f"for m in {list(modules)!r}: importlib.import_module(m)\n"
            "import core.biomarkers as b\n"
            "print(json.dumps({'ids': list(b._BM_BY_ID), 'aliases': sorted(b._ALIAS_TO_ID.items())}))")
    done = subprocess.run([sys.executable, "-c", code], cwd=ROOT, capture_output=True, text=True, check=True)
    return json.loads(done.stdout)


def test_core_alone_carries_the_derived_markers():
    table = _table("core.biomarkers")
    for marker in ("transferrin_sat", "fib4", "egfr", "non_hdl"):
        assert marker in table["ids"], marker
    assert dict(table["aliases"]).get("transferrin_sat") == "transferrin_sat"


def test_importing_the_wellness_layer_changes_nothing():
    assert _table("core.biomarkers") == _table("wellness.bloodwork")
