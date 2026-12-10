# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/builders/uro_readings.py` (restructure Phase 7).

This alias keeps `tools.uro_readings` working: it is the same module object as `tools.builders.uro_readings`, so imports, attributes and
`mock.patch("tools.uro_readings.<name>")` all reach the moved code. `python -m tools.uro_readings` and `python tools/uro_readings.py` still run it.
New code should use `tools.builders.uro_readings`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.builders.uro_readings", run_name="__main__", alter_sys=True)
else:
    from tools.builders import uro_readings as _moved

    sys.modules[__name__] = _moved
