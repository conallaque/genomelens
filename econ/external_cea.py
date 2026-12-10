# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/external_cea.py` (restructure Phase 5).

This alias keeps `econ.external_cea` working: it is the same module object as `econ.parameters.external_cea`, so imports, attributes and
`mock.patch("econ.external_cea.<name>")` all reach the moved code. New code should import `econ.parameters.external_cea`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import external_cea as _moved

sys.modules[__name__] = _moved
