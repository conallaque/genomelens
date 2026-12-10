# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `report/multi_person.py` (restructure Phase 6).

This alias keeps `tools.multi_person` working: it is the same module object as `report.multi_person`, so imports, attributes and
`mock.patch("tools.multi_person.<name>")` all reach the moved code. New code should import `report.multi_person`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from report import multi_person as _moved

sys.modules[__name__] = _moved
