# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/comparator_admissibility.py` (restructure Phase 5).

This alias keeps `econ.comparator_admissibility` working: it is the same module object as `econ.audit.comparator_admissibility`, so imports, attributes and
`mock.patch("econ.comparator_admissibility.<name>")` all reach the moved code. New code should import `econ.audit.comparator_admissibility`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import comparator_admissibility as _moved

sys.modules[__name__] = _moved
