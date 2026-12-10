# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/release/personal_readiness.py` (restructure Phase 7).

This alias keeps `tools.personal_readiness` working: it is the same module object as `tools.release.personal_readiness`, so imports, attributes and
`mock.patch("tools.personal_readiness.<name>")` all reach the moved code. `python -m tools.personal_readiness` and `python tools/personal_readiness.py` still run it.
New code should use `tools.release.personal_readiness`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.release.personal_readiness", run_name="__main__", alter_sys=True)
else:
    from tools.release import personal_readiness as _moved

    sys.modules[__name__] = _moved
