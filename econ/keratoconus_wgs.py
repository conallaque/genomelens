# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/eye/keratoconus_wgs.py` (restructure Phase 5).

This alias keeps `econ.keratoconus_wgs` working: it is the same module object as `econ.pathways.eye.keratoconus_wgs`, so imports, attributes and
`mock.patch("econ.keratoconus_wgs.<name>")` all reach the moved code. New code should import `econ.pathways.eye.keratoconus_wgs`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.eye import keratoconus_wgs as _moved

sys.modules[__name__] = _moved
