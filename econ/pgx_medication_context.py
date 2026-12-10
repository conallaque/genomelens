# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/pgx_medication_context.py` (restructure Phase 5).

This alias keeps `econ.pgx_medication_context` working: it is the same module object as `econ.research.pgx_medication_context`, so imports, attributes and
`mock.patch("econ.pgx_medication_context.<name>")` all reach the moved code. New code should import `econ.research.pgx_medication_context`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import pgx_medication_context as _moved

sys.modules[__name__] = _moved
