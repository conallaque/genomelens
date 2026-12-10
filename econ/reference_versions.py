# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/reference_versions.py` (restructure Phase 5).

This alias keeps `econ.reference_versions` working: it is the same module object as `econ.parameters.reference_versions`, so imports, attributes and
`mock.patch("econ.reference_versions.<name>")` all reach the moved code. New code should import `econ.parameters.reference_versions`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import reference_versions as _moved

sys.modules[__name__] = _moved
