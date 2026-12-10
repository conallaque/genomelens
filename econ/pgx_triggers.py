# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/pgx_triggers.py` (restructure Phase 5).

This alias keeps `econ.pgx_triggers` working: it is the same module object as `econ.research.pgx_triggers`, so imports, attributes and
`mock.patch("econ.pgx_triggers.<name>")` all reach the moved code. New code should import `econ.research.pgx_triggers`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import pgx_triggers as _moved

sys.modules[__name__] = _moved
