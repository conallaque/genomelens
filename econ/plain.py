# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/output/plain.py` (restructure Phase 5).

This alias keeps `econ.plain` working: it is the same module object as `econ.output.plain`, so imports, attributes and
`mock.patch("econ.plain.<name>")` all reach the moved code. New code should import `econ.output.plain`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.output import plain as _moved

sys.modules[__name__] = _moved
