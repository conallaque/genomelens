# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/pool_inputs.py` (restructure Phase 5).

This alias keeps `econ.pool_inputs` working: it is the same module object as `econ.methods.pool_inputs`, so imports, attributes and
`mock.patch("econ.pool_inputs.<name>")` all reach the moved code. New code should import `econ.methods.pool_inputs`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import pool_inputs as _moved

sys.modules[__name__] = _moved
