# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/model_coverage.py` (restructure Phase 5).

This alias keeps `econ.model_coverage` working: it is the same module object as `econ.audit.model_coverage`, so imports, attributes and
`mock.patch("econ.model_coverage.<name>")` all reach the moved code. New code should import `econ.audit.model_coverage`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import model_coverage as _moved

sys.modules[__name__] = _moved
