# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/cancer/monogenic_comparator.py` (restructure Phase 5).

This alias keeps `econ.monogenic_comparator` working: it is the same module object as `econ.pathways.cancer.monogenic_comparator`, so imports, attributes and
`mock.patch("econ.monogenic_comparator.<name>")` all reach the moved code. New code should import `econ.pathways.cancer.monogenic_comparator`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.cancer import monogenic_comparator as _moved

sys.modules[__name__] = _moved
