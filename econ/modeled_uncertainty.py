# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/modeled_uncertainty.py` (restructure Phase 5).

This alias keeps `econ.modeled_uncertainty` working: it is the same module object as `econ.methods.modeled_uncertainty`, so imports, attributes and
`mock.patch("econ.modeled_uncertainty.<name>")` all reach the moved code. New code should import `econ.methods.modeled_uncertainty`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import modeled_uncertainty as _moved

sys.modules[__name__] = _moved
