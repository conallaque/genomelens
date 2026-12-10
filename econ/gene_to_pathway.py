# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/gene_to_pathway.py` (restructure Phase 5).

This alias keeps `econ.gene_to_pathway` working: it is the same module object as `econ.pathways.gene_to_pathway`, so imports, attributes and
`mock.patch("econ.gene_to_pathway.<name>")` all reach the moved code. New code should import `econ.pathways.gene_to_pathway`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways import gene_to_pathway as _moved

sys.modules[__name__] = _moved
