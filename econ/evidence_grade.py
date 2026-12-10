# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/evidence_grade.py` (restructure Phase 5).

This alias keeps `econ.evidence_grade` working: it is the same module object as `econ.audit.evidence_grade`, so imports, attributes and
`mock.patch("econ.evidence_grade.<name>")` all reach the moved code. New code should import `econ.audit.evidence_grade`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import evidence_grade as _moved

sys.modules[__name__] = _moved
