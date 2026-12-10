# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `risk/finding_adapters.py` (2026-11-15: it reads `risk.carrier_clinical`, and `core` may not import `risk`).

This alias keeps `core.finding_adapters` working: it is the same module object as `risk.finding_adapters`, so imports, attributes and
`mock.patch("core.finding_adapters.<name>")` all reach the moved code. New code should import `risk.finding_adapters`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from risk import finding_adapters as _moved

sys.modules[__name__] = _moved
