# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/multi_outcome.py` (restructure Phase 5).

This alias keeps `econ.multi_outcome` working: it is the same module object as `econ.research.multi_outcome`, so imports, attributes and
`mock.patch("econ.multi_outcome.<name>")` all reach the moved code. New code should import `econ.research.multi_outcome`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import multi_outcome as _moved

sys.modules[__name__] = _moved
