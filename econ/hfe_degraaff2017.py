# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/iron/hfe_degraaff2017.py` (restructure Phase 5).

This alias keeps `econ.hfe_degraaff2017` working: it is the same module object as `econ.pathways.iron.hfe_degraaff2017`, so imports, attributes and
`mock.patch("econ.hfe_degraaff2017.<name>")` all reach the moved code. New code should import `econ.pathways.iron.hfe_degraaff2017`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.iron import hfe_degraaff2017 as _moved

sys.modules[__name__] = _moved
