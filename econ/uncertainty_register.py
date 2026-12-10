# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/uncertainty_register.py` (restructure Phase 5).

This alias keeps `econ.uncertainty_register` working: it is the same module object as `econ.methods.uncertainty_register`, so imports, attributes and
`mock.patch("econ.uncertainty_register.<name>")` all reach the moved code. New code should import `econ.methods.uncertainty_register`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import uncertainty_register as _moved

sys.modules[__name__] = _moved
