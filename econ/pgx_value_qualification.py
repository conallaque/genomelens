# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/pgx/pgx_value_qualification.py` (restructure Phase 5).

This alias keeps `econ.pgx_value_qualification` working: it is the same module object as `econ.pathways.pgx.pgx_value_qualification`, so imports, attributes and
`mock.patch("econ.pgx_value_qualification.<name>")` all reach the moved code. New code should import `econ.pathways.pgx.pgx_value_qualification`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.pgx import pgx_value_qualification as _moved

sys.modules[__name__] = _moved
