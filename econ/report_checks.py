# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/report_checks.py` (restructure Phase 5).

This alias keeps `econ.report_checks` working: it is the same module object as `econ.audit.report_checks`, so imports, attributes and
`mock.patch("econ.report_checks.<name>")` all reach the moved code. New code should import `econ.audit.report_checks`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import report_checks as _moved

sys.modules[__name__] = _moved
