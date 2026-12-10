# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/kidney/alport_pathway.py` (restructure Phase 5).

This alias keeps `econ.alport_pathway` working: it is the same module object as `econ.pathways.kidney.alport_pathway`, so imports, attributes and
`mock.patch("econ.alport_pathway.<name>")` all reach the moved code. New code should import `econ.pathways.kidney.alport_pathway`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.kidney import alport_pathway as _moved

sys.modules[__name__] = _moved
