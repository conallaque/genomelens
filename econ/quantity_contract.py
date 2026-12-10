# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/quantity_contract.py` (restructure Phase 5).

This alias keeps `econ.quantity_contract` working: it is the same module object as `econ.qualification.quantity_contract`, so imports, attributes and
`mock.patch("econ.quantity_contract.<name>")` all reach the moved code. New code should import `econ.qualification.quantity_contract`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import quantity_contract as _moved

sys.modules[__name__] = _moved
