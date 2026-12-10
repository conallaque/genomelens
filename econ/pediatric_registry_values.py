# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/pediatric_registry_values.py` (restructure Phase 5).

This alias keeps `econ.pediatric_registry_values` working: it is the same module object as `econ.parameters.pediatric_registry_values`, so imports, attributes and
`mock.patch("econ.pediatric_registry_values.<name>")` all reach the moved code. New code should import `econ.parameters.pediatric_registry_values`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import pediatric_registry_values as _moved

sys.modules[__name__] = _moved
