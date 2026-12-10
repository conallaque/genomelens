# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/shared_test_cost.py` (restructure Phase 5).

This alias keeps `econ.shared_test_cost` working: it is the same module object as `econ.parameters.shared_test_cost`, so imports, attributes and
`mock.patch("econ.shared_test_cost.<name>")` all reach the moved code. New code should import `econ.parameters.shared_test_cost`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import shared_test_cost as _moved

sys.modules[__name__] = _moved
