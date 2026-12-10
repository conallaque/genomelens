# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/absolute_risk_bridge.py` (restructure Phase 5).

This alias keeps `econ.absolute_risk_bridge` working: it is the same module object as `econ.research.absolute_risk_bridge`, so imports, attributes and
`mock.patch("econ.absolute_risk_bridge.<name>")` all reach the moved code. New code should import `econ.research.absolute_risk_bridge`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import absolute_risk_bridge as _moved

sys.modules[__name__] = _moved
