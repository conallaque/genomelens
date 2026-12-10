# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/release/synthetic_release_candidate.py` (restructure Phase 7).

This alias keeps `tools.synthetic_release_candidate` working: it is the same module object as `tools.release.synthetic_release_candidate`, so imports, attributes and
`mock.patch("tools.synthetic_release_candidate.<name>")` all reach the moved code. `python -m tools.synthetic_release_candidate` and `python tools/synthetic_release_candidate.py` still run it.
New code should use `tools.release.synthetic_release_candidate`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.release.synthetic_release_candidate", run_name="__main__", alter_sys=True)
else:
    from tools.release import synthetic_release_candidate as _moved

    sys.modules[__name__] = _moved
