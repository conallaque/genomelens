# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/eligibility_surfaces.py` (restructure Phase 5).

This alias keeps `econ.eligibility_surfaces` working: it is the same module object as `econ.audit.eligibility_surfaces`, so imports, attributes and
`mock.patch("econ.eligibility_surfaces.<name>")` all reach the moved code. New code should import `econ.audit.eligibility_surfaces`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import eligibility_surfaces as _moved

sys.modules[__name__] = _moved
