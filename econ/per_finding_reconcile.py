# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/per_finding_reconcile.py` (restructure Phase 5).

This alias keeps `econ.per_finding_reconcile` working: it is the same module object as `econ.qualification.per_finding_reconcile`, so imports, attributes and
`mock.patch("econ.per_finding_reconcile.<name>")` all reach the moved code. New code should import `econ.qualification.per_finding_reconcile`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import per_finding_reconcile as _moved

sys.modules[__name__] = _moved
