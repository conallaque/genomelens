# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/attribution/attribution_status.py` (restructure Phase 5).

This alias keeps `econ.attribution_status` working: it is the same module object as `econ.attribution.attribution_status`, so imports, attributes and
`mock.patch("econ.attribution_status.<name>")` all reach the moved code. New code should import `econ.attribution.attribution_status`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.attribution import attribution_status as _moved

sys.modules[__name__] = _moved
