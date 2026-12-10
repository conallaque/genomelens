# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/decision.py` (restructure Phase 5).

This alias keeps `econ.decision` working: it is the same module object as `econ.methods.decision`, so imports, attributes and
`mock.patch("econ.decision.<name>")` all reach the moved code. New code should import `econ.methods.decision`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import decision as _moved

sys.modules[__name__] = _moved
