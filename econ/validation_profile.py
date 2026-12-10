# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/validation_profile.py` (restructure Phase 5).

This alias keeps `econ.validation_profile` working: it is the same module object as `econ.audit.validation_profile`, so imports, attributes and
`mock.patch("econ.validation_profile.<name>")` all reach the moved code. New code should import `econ.audit.validation_profile`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import validation_profile as _moved

sys.modules[__name__] = _moved
