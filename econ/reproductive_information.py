# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/reproductive/reproductive_information.py` (restructure Phase 5).

This alias keeps `econ.reproductive_information` working: it is the same module object as `econ.pathways.reproductive.reproductive_information`, so imports, attributes and
`mock.patch("econ.reproductive_information.<name>")` all reach the moved code. New code should import `econ.pathways.reproductive.reproductive_information`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.reproductive import reproductive_information as _moved

sys.modules[__name__] = _moved
