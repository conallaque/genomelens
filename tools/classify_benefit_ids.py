# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/audit/classify_benefit_ids.py` (restructure Phase 7).

This alias keeps `tools.classify_benefit_ids` working: it is the same module object as `tools.audit.classify_benefit_ids`, so imports, attributes and
`mock.patch("tools.classify_benefit_ids.<name>")` all reach the moved code. `python -m tools.classify_benefit_ids` and `python tools/classify_benefit_ids.py` still run it.
New code should use `tools.audit.classify_benefit_ids`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.audit.classify_benefit_ids", run_name="__main__", alter_sys=True)
else:
    from tools.audit import classify_benefit_ids as _moved

    sys.modules[__name__] = _moved
