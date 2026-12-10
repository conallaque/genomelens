# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/builders/resolve_multiallelic_intent.py` (restructure Phase 7).

This alias keeps `tools.resolve_multiallelic_intent` working: it is the same module object as `tools.builders.resolve_multiallelic_intent`, so imports, attributes and
`mock.patch("tools.resolve_multiallelic_intent.<name>")` all reach the moved code. `python -m tools.resolve_multiallelic_intent` and `python tools/resolve_multiallelic_intent.py` still run it.
New code should use `tools.builders.resolve_multiallelic_intent`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.builders.resolve_multiallelic_intent", run_name="__main__", alter_sys=True)
else:
    from tools.builders import resolve_multiallelic_intent as _moved

    sys.modules[__name__] = _moved
