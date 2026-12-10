# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/exposure_semantics.py` (restructure Phase 5).

This alias keeps `econ.exposure_semantics` working: it is the same module object as `econ.methods.exposure_semantics`, so imports, attributes and
`mock.patch("econ.exposure_semantics.<name>")` all reach the moved code. New code should import `econ.methods.exposure_semantics`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import exposure_semantics as _moved

sys.modules[__name__] = _moved
