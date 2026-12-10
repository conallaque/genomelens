# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/cancer/palb2_surveillance.py` (restructure Phase 5).

This alias keeps `econ.palb2_surveillance` working: it is the same module object as `econ.pathways.cancer.palb2_surveillance`, so imports, attributes and
`mock.patch("econ.palb2_surveillance.<name>")` all reach the moved code. New code should import `econ.pathways.cancer.palb2_surveillance`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.cancer import palb2_surveillance as _moved

sys.modules[__name__] = _moved
