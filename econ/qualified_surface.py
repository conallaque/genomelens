# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/qualified_surface.py` (restructure Phase 5).

This alias keeps `econ.qualified_surface` working: it is the same module object as `econ.qualification.qualified_surface`, so imports, attributes and
`mock.patch("econ.qualified_surface.<name>")` all reach the moved code. New code should import `econ.qualification.qualified_surface`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import qualified_surface as _moved

sys.modules[__name__] = _moved
