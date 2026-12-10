# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/demo/monetization_panel.py` (restructure Phase 7).

This alias keeps `tools.monetization_panel` working: it is the same module object as `tools.demo.monetization_panel`, so imports, attributes and
`mock.patch("tools.monetization_panel.<name>")` all reach the moved code. `python -m tools.monetization_panel` and `python tools/monetization_panel.py` still run it.
New code should use `tools.demo.monetization_panel`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.demo.monetization_panel", run_name="__main__", alter_sys=True)
else:
    from tools.demo import monetization_panel as _moved

    sys.modules[__name__] = _moved
