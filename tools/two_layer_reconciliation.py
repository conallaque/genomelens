# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/two_layer_reconciliation.py` (restructure Phase 7).

This alias keeps `tools.two_layer_reconciliation` working: it is the same module object as `tools.audit.two_layer_reconciliation`, so imports, attributes and
`mock.patch("tools.two_layer_reconciliation.<name>")` all reach the moved code. `python -m tools.two_layer_reconciliation` and `python tools/two_layer_reconciliation.py` still run it.
New code should use `tools.audit.two_layer_reconciliation`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.two_layer_reconciliation", run_name="__main__", alter_sys=True)
else:
    from tools.audit import two_layer_reconciliation as _moved

    sys.modules[__name__] = _moved
