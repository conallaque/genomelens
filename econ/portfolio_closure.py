# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/portfolio_closure.py` (restructure Phase 5).

This alias keeps `econ.portfolio_closure` working: it is the same module object as `econ.audit.portfolio_closure`, so imports, attributes and
`mock.patch("econ.portfolio_closure.<name>")` all reach the moved code. New code should import `econ.audit.portfolio_closure`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import portfolio_closure as _moved

sys.modules[__name__] = _moved
