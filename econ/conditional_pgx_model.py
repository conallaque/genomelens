# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/conditional_pgx_model.py` (restructure Phase 5).

This alias keeps `econ.conditional_pgx_model` working: it is the same module object as `econ.research.conditional_pgx_model`, so imports, attributes and
`mock.patch("econ.conditional_pgx_model.<name>")` all reach the moved code. New code should import `econ.research.conditional_pgx_model`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import conditional_pgx_model as _moved

sys.modules[__name__] = _moved
