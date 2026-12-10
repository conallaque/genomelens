# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/audit/attribution_model.py` (restructure Phase 5).

This alias keeps `econ.attribution_model` working: it is the same module object as `econ.audit.attribution_model`, so imports, attributes and
`mock.patch("econ.attribution_model.<name>")` all reach the moved code. New code should import `econ.audit.attribution_model`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.audit import attribution_model as _moved

sys.modules[__name__] = _moved
