# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/cardio/lipid_evsi.py` (restructure Phase 5).

This alias keeps `econ.lipid_evsi` working: it is the same module object as `econ.pathways.cardio.lipid_evsi`, so imports, attributes and
`mock.patch("econ.lipid_evsi.<name>")` all reach the moved code. New code should import `econ.pathways.cardio.lipid_evsi`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.cardio import lipid_evsi as _moved

sys.modules[__name__] = _moved
