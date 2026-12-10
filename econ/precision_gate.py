# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/precision_gate.py` (restructure Phase 5).

This alias keeps `econ.precision_gate` working: it is the same module object as `econ.audit.precision_gate`, so imports, attributes and
`mock.patch("econ.precision_gate.<name>")` all reach the moved code. New code should import `econ.audit.precision_gate`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import precision_gate as _moved

sys.modules[__name__] = _moved
