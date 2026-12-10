# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/run/bloodwork_from_pdf.py` (restructure Phase 7).

This alias keeps `tools.bloodwork_from_pdf` working: it is the same module object as `tools.run.bloodwork_from_pdf`, so imports, attributes and
`mock.patch("tools.bloodwork_from_pdf.<name>")` all reach the moved code. `python -m tools.bloodwork_from_pdf` and `python tools/bloodwork_from_pdf.py` still run it.
New code should use `tools.run.bloodwork_from_pdf`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.run.bloodwork_from_pdf", run_name="__main__", alter_sys=True)
else:
    from tools.run import bloodwork_from_pdf as _moved

    sys.modules[__name__] = _moved
