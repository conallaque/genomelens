# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/modeled_identity.py` (restructure Phase 5).

This alias keeps `econ.modeled_identity` working: it is the same module object as `econ.qualification.modeled_identity`, so imports, attributes and
`mock.patch("econ.modeled_identity.<name>")` all reach the moved code. New code should import `econ.qualification.modeled_identity`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import modeled_identity as _moved

sys.modules[__name__] = _moved
