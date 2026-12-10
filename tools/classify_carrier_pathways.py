# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/classify_carrier_pathways.py` (restructure Phase 7).

This alias keeps `tools.classify_carrier_pathways` working: it is the same module object as `tools.audit.classify_carrier_pathways`, so imports, attributes and
`mock.patch("tools.classify_carrier_pathways.<name>")` all reach the moved code. `python -m tools.classify_carrier_pathways` and `python tools/classify_carrier_pathways.py` still run it.
New code should use `tools.audit.classify_carrier_pathways`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.classify_carrier_pathways", run_name="__main__", alter_sys=True)
else:
    from tools.audit import classify_carrier_pathways as _moved

    sys.modules[__name__] = _moved
