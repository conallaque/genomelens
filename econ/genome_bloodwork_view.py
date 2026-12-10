# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/genome_bloodwork_view.py` (restructure Phase 5).

This alias keeps `econ.genome_bloodwork_view` working: it is the same module object as `econ.research.genome_bloodwork_view`, so imports, attributes and
`mock.patch("econ.genome_bloodwork_view.<name>")` all reach the moved code. New code should import `econ.research.genome_bloodwork_view`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import genome_bloodwork_view as _moved

sys.modules[__name__] = _moved
