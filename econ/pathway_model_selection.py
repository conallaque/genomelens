# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/pathway_model_selection.py` (restructure Phase 5).

This alias keeps `econ.pathway_model_selection` working: it is the same module object as `econ.research.pathway_model_selection`, so imports, attributes and
`mock.patch("econ.pathway_model_selection.<name>")` all reach the moved code. New code should import `econ.research.pathway_model_selection`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import pathway_model_selection as _moved

sys.modules[__name__] = _moved
