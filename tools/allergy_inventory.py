# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/builders/allergy_inventory.py` (restructure Phase 7).

This alias keeps `tools.allergy_inventory` working: it is the same module object as `tools.builders.allergy_inventory`, so imports, attributes and
`mock.patch("tools.allergy_inventory.<name>")` all reach the moved code. `python -m tools.allergy_inventory` and `python tools/allergy_inventory.py` still run it.
New code should use `tools.builders.allergy_inventory`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.builders.allergy_inventory", run_name="__main__", alter_sys=True)
else:
    from tools.builders import allergy_inventory as _moved

    sys.modules[__name__] = _moved
