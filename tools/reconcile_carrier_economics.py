# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/reconcile_carrier_economics.py` (restructure Phase 7).

This alias keeps `tools.reconcile_carrier_economics` working: it is the same module object as `tools.audit.reconcile_carrier_economics`, so imports, attributes and
`mock.patch("tools.reconcile_carrier_economics.<name>")` all reach the moved code. `python -m tools.reconcile_carrier_economics` and `python tools/reconcile_carrier_economics.py` still run it.
New code should use `tools.audit.reconcile_carrier_economics`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.reconcile_carrier_economics", run_name="__main__", alter_sys=True)
else:
    from tools.audit import reconcile_carrier_economics as _moved

    sys.modules[__name__] = _moved
