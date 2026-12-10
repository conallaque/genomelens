# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/pediatric_models_wave1.py` (restructure Phase 5).

This alias keeps `econ.pediatric_models_wave1` working: it is the same module object as `econ.research.pediatric_models_wave1`, so imports, attributes and
`mock.patch("econ.pediatric_models_wave1.<name>")` all reach the moved code. New code should import `econ.research.pediatric_models_wave1`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import pediatric_models_wave1 as _moved

sys.modules[__name__] = _moved
