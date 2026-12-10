# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/attribution/producer_attribution.py` (restructure Phase 5).

This alias keeps `econ.producer_attribution` working: it is the same module object as `econ.attribution.producer_attribution`, so imports, attributes and
`mock.patch("econ.producer_attribution.<name>")` all reach the moved code. New code should import `econ.attribution.producer_attribution`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.attribution import producer_attribution as _moved

sys.modules[__name__] = _moved
