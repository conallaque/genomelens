# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/coverage_ledger.py` (restructure Phase 5).

This alias keeps `econ.coverage_ledger` working: it is the same module object as `econ.audit.coverage_ledger`, so imports, attributes and
`mock.patch("econ.coverage_ledger.<name>")` all reach the moved code. New code should import `econ.audit.coverage_ledger`.
`python -m econ.coverage_ledger` still runs the module's command-line entry point.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

if __name__ == "__main__":
    import runpy
    runpy.run_module("econ.audit.coverage_ledger", run_name="__main__", alter_sys=True)
else:
    from econ.audit import coverage_ledger as _moved

    sys.modules[__name__] = _moved
