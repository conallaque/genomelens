# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `tools/personal_readiness.py` (restructure Phase 6).

This alias keeps `core.personal_readiness` working: it is the same module object as `tools.personal_readiness`, so imports, attributes and
`mock.patch("core.personal_readiness.<name>")` all reach the moved code. New code should import `tools.personal_readiness`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from tools import personal_readiness as _moved

sys.modules[__name__] = _moved
