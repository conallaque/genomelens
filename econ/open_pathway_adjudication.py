# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/open_pathway_adjudication.py` (restructure Phase 5).

This alias keeps `econ.open_pathway_adjudication` working: it is the same module object as `econ.pathways.open_pathway_adjudication`, so imports, attributes and
`mock.patch("econ.open_pathway_adjudication.<name>")` all reach the moved code. New code should import `econ.pathways.open_pathway_adjudication`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways import open_pathway_adjudication as _moved

sys.modules[__name__] = _moved
