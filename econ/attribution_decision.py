# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/attribution_decision.py` (restructure Phase 5).

This alias keeps `econ.attribution_decision` working: it is the same module object as `econ.audit.attribution_decision`, so imports, attributes and
`mock.patch("econ.attribution_decision.<name>")` all reach the moved code. New code should import `econ.audit.attribution_decision`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import attribution_decision as _moved

sys.modules[__name__] = _moved
