# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/expression_state.py` (restructure Phase 5).

This alias keeps `econ.expression_state` working: it is the same module object as `econ.methods.expression_state`, so imports, attributes and
`mock.patch("econ.expression_state.<name>")` all reach the moved code. New code should import `econ.methods.expression_state`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import expression_state as _moved

sys.modules[__name__] = _moved
