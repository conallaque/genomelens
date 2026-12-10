# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/cohort_simulator.py` (restructure Phase 6).

This alias keeps `tools.cohort_simulator` working: it is the same module object as `econ.methods.cohort_simulator`, so imports, attributes and
`mock.patch("tools.cohort_simulator.<name>")` all reach the moved code. New code should import `econ.methods.cohort_simulator`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import cohort_simulator as _moved

sys.modules[__name__] = _moved
