# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/value_of_knowing_earlier.py` (restructure Phase 5).

This alias keeps `econ.value_of_knowing_earlier` working: it is the same module object as `econ.research.value_of_knowing_earlier`, so imports, attributes and
`mock.patch("econ.value_of_knowing_earlier.<name>")` all reach the moved code. New code should import `econ.research.value_of_knowing_earlier`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import value_of_knowing_earlier as _moved

sys.modules[__name__] = _moved
