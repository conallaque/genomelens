# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/reproductive_state.py` (restructure Phase 5).

This alias keeps `econ.reproductive_state` working: it is the same module object as `econ.research.reproductive_state`, so imports, attributes and
`mock.patch("econ.reproductive_state.<name>")` all reach the moved code. New code should import `econ.research.reproductive_state`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import reproductive_state as _moved

sys.modules[__name__] = _moved
