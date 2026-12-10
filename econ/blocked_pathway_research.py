# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/blocked_pathway_research.py` (restructure Phase 5).

This alias keeps `econ.blocked_pathway_research` working: it is the same module object as `econ.research.blocked_pathway_research`, so imports, attributes and
`mock.patch("econ.blocked_pathway_research.<name>")` all reach the moved code. New code should import `econ.research.blocked_pathway_research`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import blocked_pathway_research as _moved

sys.modules[__name__] = _moved
