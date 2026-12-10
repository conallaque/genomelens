# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/demo/hfe_state_demo.py` (restructure Phase 7).

This alias keeps `tools.hfe_state_demo` working: it is the same module object as `tools.demo.hfe_state_demo`, so imports, attributes and
`mock.patch("tools.hfe_state_demo.<name>")` all reach the moved code. `python -m tools.hfe_state_demo` and `python tools/hfe_state_demo.py` still run it.
New code should use `tools.demo.hfe_state_demo`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.demo.hfe_state_demo", run_name="__main__", alter_sys=True)
else:
    from tools.demo import hfe_state_demo as _moved

    sys.modules[__name__] = _moved
