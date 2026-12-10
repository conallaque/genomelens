# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/parameters/voi_priors.py` (restructure Phase 5).

This alias keeps `econ.voi_priors` working: it is the same module object as `econ.parameters.voi_priors`, so imports, attributes and
`mock.patch("econ.voi_priors.<name>")` all reach the moved code. New code should import `econ.parameters.voi_priors`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.parameters import voi_priors as _moved

sys.modules[__name__] = _moved
