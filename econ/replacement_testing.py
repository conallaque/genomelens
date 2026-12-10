# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/replacement_testing.py` (restructure Phase 5).

This alias keeps `econ.replacement_testing` working: it is the same module object as `econ.research.replacement_testing`, so imports, attributes and
`mock.patch("econ.replacement_testing.<name>")` all reach the moved code. New code should import `econ.research.replacement_testing`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import replacement_testing as _moved

sys.modules[__name__] = _moved
