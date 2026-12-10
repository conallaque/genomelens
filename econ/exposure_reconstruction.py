# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/exposure_reconstruction.py` (restructure Phase 5).

This alias keeps `econ.exposure_reconstruction` working: it is the same module object as `econ.research.exposure_reconstruction`, so imports, attributes and
`mock.patch("econ.exposure_reconstruction.<name>")` all reach the moved code. New code should import `econ.research.exposure_reconstruction`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import exposure_reconstruction as _moved

sys.modules[__name__] = _moved
