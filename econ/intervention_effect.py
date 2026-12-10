# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/methods/intervention_effect.py` (restructure Phase 5).

This alias keeps `econ.intervention_effect` working: it is the same module object as `econ.methods.intervention_effect`, so imports, attributes and
`mock.patch("econ.intervention_effect.<name>")` all reach the moved code. New code should import `econ.methods.intervention_effect`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.methods import intervention_effect as _moved

sys.modules[__name__] = _moved
