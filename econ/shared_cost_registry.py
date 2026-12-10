# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/shared_cost_registry.py` (restructure Phase 5).

This alias keeps `econ.shared_cost_registry` working: it is the same module object as `econ.research.shared_cost_registry`, so imports, attributes and
`mock.patch("econ.shared_cost_registry.<name>")` all reach the moved code. New code should import `econ.research.shared_cost_registry`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import shared_cost_registry as _moved

sys.modules[__name__] = _moved
