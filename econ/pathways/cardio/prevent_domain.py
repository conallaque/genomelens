# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `wellness/prevent_domain.py` (2026-11-15: it guards the PREVENT equation in `wellness/bloodwork.py`, and `wellness` may not import `econ`).

This alias keeps `econ.pathways.cardio.prevent_domain` working: it is the same module object as `wellness.prevent_domain`, so imports, attributes and
`mock.patch("econ.pathways.cardio.prevent_domain.<name>")` all reach the moved code. New code should import `wellness.prevent_domain`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from wellness import prevent_domain as _moved

sys.modules[__name__] = _moved
