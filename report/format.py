# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `core/format.py` (restructure Phase 6).

This alias keeps `report.format` working: it is the same module object as `core.format`, so imports, attributes and
`mock.patch("report.format.<name>")` all reach the moved code. New code should import `core.format`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from core import format as _moved

sys.modules[__name__] = _moved
