# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/release/build_public_benchmark_package.py` (restructure Phase 7).

This alias keeps `tools.build_public_benchmark_package` working: it is the same module object as `tools.release.build_public_benchmark_package`, so imports, attributes and
`mock.patch("tools.build_public_benchmark_package.<name>")` all reach the moved code. `python -m tools.build_public_benchmark_package` and `python tools/build_public_benchmark_package.py` still run it.
New code should use `tools.release.build_public_benchmark_package`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.release.build_public_benchmark_package", run_name="__main__", alter_sys=True)
else:
    from tools.release import build_public_benchmark_package as _moved

    sys.modules[__name__] = _moved
