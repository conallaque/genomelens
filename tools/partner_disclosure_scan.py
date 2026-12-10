# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/partner_disclosure_scan.py` (restructure Phase 7).

This alias keeps `tools.partner_disclosure_scan` working: it is the same module object as `tools.audit.partner_disclosure_scan`, so imports, attributes and
`mock.patch("tools.partner_disclosure_scan.<name>")` all reach the moved code. `python -m tools.partner_disclosure_scan` and `python tools/partner_disclosure_scan.py` still run it.
New code should use `tools.audit.partner_disclosure_scan`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.partner_disclosure_scan", run_name="__main__", alter_sys=True)
else:
    from tools.audit import partner_disclosure_scan as _moved

    sys.modules[__name__] = _moved
