# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/gene_anchors.py` (restructure Phase 5).

This alias keeps `econ.gene_anchors` working: it is the same module object as `econ.parameters.gene_anchors`, so imports, attributes and
`mock.patch("econ.gene_anchors.<name>")` all reach the moved code. New code should import `econ.parameters.gene_anchors`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import gene_anchors as _moved

sys.modules[__name__] = _moved
