# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/benefit_identity.py` (restructure Phase 5).

This alias keeps `econ.benefit_identity` working: it is the same module object as `econ.qualification.benefit_identity`, so imports, attributes and
`mock.patch("econ.benefit_identity.<name>")` all reach the moved code. New code should import `econ.qualification.benefit_identity`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import benefit_identity as _moved

sys.modules[__name__] = _moved
