# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/monetization_state.py` (restructure Phase 5).

This alias keeps `econ.monetization_state` working: it is the same module object as `econ.qualification.monetization_state`, so imports, attributes and
`mock.patch("econ.monetization_state.<name>")` all reach the moved code. New code should import `econ.qualification.monetization_state`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import monetization_state as _moved

sys.modules[__name__] = _moved
