# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/penetrance_horizon.py` (restructure Phase 5).

This alias keeps `econ.penetrance_horizon` working: it is the same module object as `econ.methods.penetrance_horizon`, so imports, attributes and
`mock.patch("econ.penetrance_horizon.<name>")` all reach the moved code. New code should import `econ.methods.penetrance_horizon`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import penetrance_horizon as _moved

sys.modules[__name__] = _moved
