# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/qualification/validation_record.py` (restructure Phase 5).

This alias keeps `econ.validation_record` working: it is the same module object as `econ.qualification.validation_record`, so imports, attributes and
`mock.patch("econ.validation_record.<name>")` all reach the moved code. New code should import `econ.qualification.validation_record`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.qualification import validation_record as _moved

sys.modules[__name__] = _moved
