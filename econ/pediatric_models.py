# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/pediatric_models.py` (restructure Phase 5).

This alias keeps `econ.pediatric_models` working: it is the same module object as `econ.research.pediatric_models`, so imports, attributes and
`mock.patch("econ.pediatric_models.<name>")` all reach the moved code. New code should import `econ.research.pediatric_models`.
`python -m econ.pediatric_models` still runs the module's command-line entry point.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import runpy
    runpy.run_module("econ.research.pediatric_models", run_name="__main__", alter_sys=True)
else:
    from econ.research import pediatric_models as _moved

    sys.modules[__name__] = _moved
