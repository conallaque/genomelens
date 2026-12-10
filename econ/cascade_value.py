# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/reproductive/cascade_value.py` (restructure Phase 5).

This alias keeps `econ.cascade_value` working: it is the same module object as `econ.pathways.reproductive.cascade_value`, so imports, attributes and
`mock.patch("econ.cascade_value.<name>")` all reach the moved code. New code should import `econ.pathways.reproductive.cascade_value`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.reproductive import cascade_value as _moved

sys.modules[__name__] = _moved
