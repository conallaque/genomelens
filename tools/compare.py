# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `report/compare.py` (restructure Phase 6).

This alias keeps `tools.compare` working: it is the same module object as `report.compare`, so imports, attributes and
`mock.patch("tools.compare.<name>")` all reach the moved code. New code should import `report.compare`.
`python -m tools.compare` still runs the module's command-line entry point.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import runpy
    runpy.run_module("report.compare", run_name="__main__", alter_sys=True)
else:
    from report import compare as _moved

    sys.modules[__name__] = _moved
