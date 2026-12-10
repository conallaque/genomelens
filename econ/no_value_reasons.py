# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/no_value_reasons.py` (restructure Phase 5).

This alias keeps `econ.no_value_reasons` working: it is the same module object as `econ.audit.no_value_reasons`, so imports, attributes and
`mock.patch("econ.no_value_reasons.<name>")` all reach the moved code. New code should import `econ.audit.no_value_reasons`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import no_value_reasons as _moved

sys.modules[__name__] = _moved
