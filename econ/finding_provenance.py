# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/finding_provenance.py` (restructure Phase 5).

This alias keeps `econ.finding_provenance` working: it is the same module object as `econ.qualification.finding_provenance`, so imports, attributes and
`mock.patch("econ.finding_provenance.<name>")` all reach the moved code. New code should import `econ.qualification.finding_provenance`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import finding_provenance as _moved

sys.modules[__name__] = _moved
