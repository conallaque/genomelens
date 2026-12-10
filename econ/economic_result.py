# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/economic_result.py` (restructure Phase 5).

This alias keeps `econ.economic_result` working: it is the same module object as `econ.qualification.economic_result`, so imports, attributes and
`mock.patch("econ.economic_result.<name>")` all reach the moved code. New code should import `econ.qualification.economic_result`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import economic_result as _moved

sys.modules[__name__] = _moved
