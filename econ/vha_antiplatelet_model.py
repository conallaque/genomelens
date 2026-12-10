# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/vha_antiplatelet_model.py` (restructure Phase 5).

This alias keeps `econ.vha_antiplatelet_model` working: it is the same module object as `econ.research.vha_antiplatelet_model`, so imports, attributes and
`mock.patch("econ.vha_antiplatelet_model.<name>")` all reach the moved code. New code should import `econ.research.vha_antiplatelet_model`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import vha_antiplatelet_model as _moved

sys.modules[__name__] = _moved
