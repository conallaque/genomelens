# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/demo/make_synthetic_allergy_wgs.py` (restructure Phase 7).

This alias keeps `tools.make_synthetic_allergy_wgs` working: it is the same module object as `tools.demo.make_synthetic_allergy_wgs`, so imports, attributes and
`mock.patch("tools.make_synthetic_allergy_wgs.<name>")` all reach the moved code. `python -m tools.make_synthetic_allergy_wgs` and `python tools/make_synthetic_allergy_wgs.py` still run it.
New code should use `tools.demo.make_synthetic_allergy_wgs`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.demo.make_synthetic_allergy_wgs", run_name="__main__", alter_sys=True)
else:
    from tools.demo import make_synthetic_allergy_wgs as _moved

    sys.modules[__name__] = _moved
