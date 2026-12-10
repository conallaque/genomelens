# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/cost_utility_registry.py` (restructure Phase 5).

This alias keeps `econ.cost_utility_registry` working: it is the same module object as `econ.parameters.cost_utility_registry`, so imports, attributes and
`mock.patch("econ.cost_utility_registry.<name>")` all reach the moved code. New code should import `econ.parameters.cost_utility_registry`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import cost_utility_registry as _moved

sys.modules[__name__] = _moved
