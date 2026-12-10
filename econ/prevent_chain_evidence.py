# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `econ/research/prevent_chain_evidence.py` (restructure Phase 5).

This alias keeps `econ.prevent_chain_evidence` working: it is the same module object as `econ.research.prevent_chain_evidence`, so imports, attributes and
`mock.patch("econ.prevent_chain_evidence.<name>")` all reach the moved code. New code should import `econ.research.prevent_chain_evidence`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from econ.research import prevent_chain_evidence as _moved

sys.modules[__name__] = _moved
