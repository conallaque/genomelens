# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/output/literature_draft.py` (restructure Phase 5).

This alias keeps `econ.literature_draft` working: it is the same module object as `econ.output.literature_draft`, so imports, attributes and
`mock.patch("econ.literature_draft.<name>")` all reach the moved code. New code should import `econ.output.literature_draft`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.output import literature_draft as _moved

sys.modules[__name__] = _moved
