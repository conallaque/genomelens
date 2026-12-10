# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/research_grade.py` (restructure Phase 5).

This alias keeps `econ.research_grade` working: it is the same module object as `econ.audit.research_grade`, so imports, attributes and
`mock.patch("econ.research_grade.<name>")` all reach the moved code. New code should import `econ.audit.research_grade`.
`python -m econ.research_grade` still runs the module's command-line entry point.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import runpy
    runpy.run_module("econ.audit.research_grade", run_name="__main__", alter_sys=True)
else:
    from econ.audit import research_grade as _moved

    sys.modules[__name__] = _moved
