# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/qualification_reasons.py` (restructure Phase 5).

This alias keeps `econ.qualification_reasons` working: it is the same module object as `econ.qualification.qualification_reasons`, so imports, attributes and
`mock.patch("econ.qualification_reasons.<name>")` all reach the moved code. New code should import `econ.qualification.qualification_reasons`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import qualification_reasons as _moved

sys.modules[__name__] = _moved
