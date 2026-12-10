# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/hema.py` (restructure Phase 5).

This alias keeps `econ.hema` working: it is the same module object as `econ.methods.hema`, so imports, attributes and
`mock.patch("econ.hema.<name>")` all reach the moved code. New code should import `econ.methods.hema`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import hema as _moved

sys.modules[__name__] = _moved
