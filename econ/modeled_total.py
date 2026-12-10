# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/totals/modeled_total.py` (restructure Phase 5).

This alias keeps `econ.modeled_total` working: it is the same module object as `econ.totals.modeled_total`, so imports, attributes and
`mock.patch("econ.modeled_total.<name>")` all reach the moved code. New code should import `econ.totals.modeled_total`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.totals import modeled_total as _moved

sys.modules[__name__] = _moved
