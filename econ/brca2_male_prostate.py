# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/pathways/cancer/brca2_male_prostate.py` (restructure Phase 5).

This alias keeps `econ.brca2_male_prostate` working: it is the same module object as `econ.pathways.cancer.brca2_male_prostate`, so imports, attributes and
`mock.patch("econ.brca2_male_prostate.<name>")` all reach the moved code. New code should import `econ.pathways.cancer.brca2_male_prostate`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.pathways.cancer import brca2_male_prostate as _moved

sys.modules[__name__] = _moved
