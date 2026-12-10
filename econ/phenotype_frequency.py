# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/phenotype_frequency.py` (restructure Phase 5).

This alias keeps `econ.phenotype_frequency` working: it is the same module object as `econ.research.phenotype_frequency`, so imports, attributes and
`mock.patch("econ.phenotype_frequency.<name>")` all reach the moved code. New code should import `econ.research.phenotype_frequency`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import phenotype_frequency as _moved

sys.modules[__name__] = _moved
