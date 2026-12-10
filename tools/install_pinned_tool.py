"""Moved to `tools/builders/install_pinned_tool.py` (restructure Phase 7).

This alias keeps `tools.install_pinned_tool` working: it is the same module object as `tools.builders.install_pinned_tool`, so imports, attributes and
`mock.patch("tools.install_pinned_tool.<name>")` all reach the moved code. `python -m tools.install_pinned_tool` and `python tools/install_pinned_tool.py` still run it.
New code should use `tools.builders.install_pinned_tool`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import os
    import runpy
    _root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))   # run by file path: put the repo on the path
    if _root not in sys.path:
        sys.path.insert(0, _root)
    runpy.run_module("tools.builders.install_pinned_tool", run_name="__main__", alter_sys=True)
else:
    from tools.builders import install_pinned_tool as _moved

    sys.modules[__name__] = _moved
