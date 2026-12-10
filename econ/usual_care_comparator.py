# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/pgx/usual_care_comparator.py` (restructure Phase 5).

This alias keeps `econ.usual_care_comparator` working: it is the same module object as `econ.pathways.pgx.usual_care_comparator`, so imports, attributes and
`mock.patch("econ.usual_care_comparator.<name>")` all reach the moved code. New code should import `econ.pathways.pgx.usual_care_comparator`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.pgx import usual_care_comparator as _moved

sys.modules[__name__] = _moved
