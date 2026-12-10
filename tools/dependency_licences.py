# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/dependency_licences.py` (restructure Phase 7).

This alias keeps `tools.dependency_licences` working: it is the same module object as `tools.audit.dependency_licences`, so imports, attributes and
`mock.patch("tools.dependency_licences.<name>")` all reach the moved code. `python -m tools.dependency_licences` and `python tools/dependency_licences.py` still run it.
New code should use `tools.audit.dependency_licences`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.dependency_licences", run_name="__main__", alter_sys=True)
else:
    from tools.audit import dependency_licences as _moved

    sys.modules[__name__] = _moved
