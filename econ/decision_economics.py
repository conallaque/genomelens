# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/decisions/decision_economics.py` (restructure Phase 5).

This alias keeps `econ.decision_economics` working: it is the same module object as `econ.decisions.decision_economics`, so imports, attributes and
`mock.patch("econ.decision_economics.<name>")` all reach the moved code. New code should import `econ.decisions.decision_economics`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.decisions import decision_economics as _moved

sys.modules[__name__] = _moved
