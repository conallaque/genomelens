# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/partner/partner_export.py` (restructure Phase 5).

This alias keeps `econ.partner_export` working: it is the same module object as `econ.partner.partner_export`, so imports, attributes and
`mock.patch("econ.partner_export.<name>")` all reach the moved code. New code should import `econ.partner.partner_export`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.partner import partner_export as _moved

sys.modules[__name__] = _moved
