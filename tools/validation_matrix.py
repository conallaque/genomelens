# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/validation_matrix.py` (restructure Phase 7).

This alias keeps `tools.validation_matrix` working: it is the same module object as `tools.audit.validation_matrix`, so imports, attributes and
`mock.patch("tools.validation_matrix.<name>")` all reach the moved code. `python -m tools.validation_matrix` and `python tools/validation_matrix.py` still run it.
New code should use `tools.audit.validation_matrix`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.validation_matrix", run_name="__main__", alter_sys=True)
else:
    from tools.audit import validation_matrix as _moved

    sys.modules[__name__] = _moved
