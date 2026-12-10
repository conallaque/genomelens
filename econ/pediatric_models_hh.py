# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/pediatric_models_hh.py` (restructure Phase 5).

This alias keeps `econ.pediatric_models_hh` working: it is the same module object as `econ.research.pediatric_models_hh`, so imports, attributes and
`mock.patch("econ.pediatric_models_hh.<name>")` all reach the moved code. New code should import `econ.research.pediatric_models_hh`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import pediatric_models_hh as _moved

sys.modules[__name__] = _moved
