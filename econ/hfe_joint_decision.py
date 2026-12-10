# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/iron/hfe_joint_decision.py` (restructure Phase 5).

This alias keeps `econ.hfe_joint_decision` working: it is the same module object as `econ.pathways.iron.hfe_joint_decision`, so imports, attributes and
`mock.patch("econ.hfe_joint_decision.<name>")` all reach the moved code. New code should import `econ.pathways.iron.hfe_joint_decision`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.iron import hfe_joint_decision as _moved

sys.modules[__name__] = _moved
