# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/testing/test_substitution.py` (restructure Phase 5).

This alias keeps `econ.test_substitution` working: it is the same module object as `econ.pathways.testing.test_substitution`, so imports, attributes and
`mock.patch("econ.test_substitution.<name>")` all reach the moved code. New code should import `econ.pathways.testing.test_substitution`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.testing import test_substitution as _moved

sys.modules[__name__] = _moved
