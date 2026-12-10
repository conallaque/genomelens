# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/pgx/pgx_cea_resolution.py` (restructure Phase 5).

This alias keeps `econ.pgx_cea_resolution` working: it is the same module object as `econ.pathways.pgx.pgx_cea_resolution`, so imports, attributes and
`mock.patch("econ.pgx_cea_resolution.<name>")` all reach the moved code. New code should import `econ.pathways.pgx.pgx_cea_resolution`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.pgx import pgx_cea_resolution as _moved

sys.modules[__name__] = _moved
