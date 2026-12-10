# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/audit_research_grade.py` (restructure Phase 7).

This alias keeps `tools.audit_research_grade` working: it is the same module object as `tools.audit.audit_research_grade`, so imports, attributes and
`mock.patch("tools.audit_research_grade.<name>")` all reach the moved code. `python -m tools.audit_research_grade` and `python tools/audit_research_grade.py` still run it.
New code should use `tools.audit.audit_research_grade`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.audit_research_grade", run_name="__main__", alter_sys=True)
else:
    from tools.audit import audit_research_grade as _moved

    sys.modules[__name__] = _moved
