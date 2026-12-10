# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/engine.py` (restructure Phase 5).

This alias keeps `econ.engine` working: it is the same module object as `econ.methods.engine`, so imports, attributes and
`mock.patch("econ.engine.<name>")` all reach the moved code. New code should import `econ.methods.engine`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import engine as _moved

sys.modules[__name__] = _moved
