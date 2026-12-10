# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/acmg_secondary_findings.py` (restructure Phase 5).

This alias keeps `econ.acmg_secondary_findings` working: it is the same module object as `econ.research.acmg_secondary_findings`, so imports, attributes and
`mock.patch("econ.acmg_secondary_findings.<name>")` all reach the moved code. New code should import `econ.research.acmg_secondary_findings`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import acmg_secondary_findings as _moved

sys.modules[__name__] = _moved
