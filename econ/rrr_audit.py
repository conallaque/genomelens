# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/rrr_audit.py` (restructure Phase 5).

This alias keeps `econ.rrr_audit` working: it is the same module object as `econ.audit.rrr_audit`, so imports, attributes and
`mock.patch("econ.rrr_audit.<name>")` all reach the moved code. New code should import `econ.audit.rrr_audit`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import rrr_audit as _moved

sys.modules[__name__] = _moved
