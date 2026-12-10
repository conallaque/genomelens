# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/hfe_induction_course.py` (restructure Phase 5).

This alias keeps `econ.hfe_induction_course` working: it is the same module object as `econ.research.hfe_induction_course`, so imports, attributes and
`mock.patch("econ.hfe_induction_course.<name>")` all reach the moved code. New code should import `econ.research.hfe_induction_course`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import hfe_induction_course as _moved

sys.modules[__name__] = _moved
