# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/dev/phenoage_mutation_gate.py` (restructure Phase 7).

This alias keeps `tools.phenoage_mutation_gate` working: it is the same module object as `tools.dev.phenoage_mutation_gate`, so imports, attributes and
`mock.patch("tools.phenoage_mutation_gate.<name>")` all reach the moved code. `python -m tools.phenoage_mutation_gate` and `python tools/phenoage_mutation_gate.py` still run it.
New code should use `tools.dev.phenoage_mutation_gate`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.dev.phenoage_mutation_gate", run_name="__main__", alter_sys=True)
else:
    from tools.dev import phenoage_mutation_gate as _moved

    sys.modules[__name__] = _moved
