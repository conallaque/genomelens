# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/discovery_modifiers.py` (restructure Phase 5).

This alias keeps `econ.discovery_modifiers` working: it is the same module object as `econ.research.discovery_modifiers`, so imports, attributes and
`mock.patch("econ.discovery_modifiers.<name>")` all reach the moved code. New code should import `econ.research.discovery_modifiers`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import discovery_modifiers as _moved

sys.modules[__name__] = _moved
