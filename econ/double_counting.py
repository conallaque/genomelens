# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/double_counting.py` (restructure Phase 5).

This alias keeps `econ.double_counting` working: it is the same module object as `econ.qualification.double_counting`, so imports, attributes and
`mock.patch("econ.double_counting.<name>")` all reach the moved code. New code should import `econ.qualification.double_counting`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import double_counting as _moved

sys.modules[__name__] = _moved
