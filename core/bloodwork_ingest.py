# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Moved to `wellness/bloodwork_ingest.py` (2026-11-15: it reads the marker tables of `wellness.bloodwork`, and `core` may not import `wellness`).

This alias keeps `core.bloodwork_ingest` working: it is the same module object as `wellness.bloodwork_ingest`, so imports, attributes and
`mock.patch("core.bloodwork_ingest.<name>")` all reach the moved code. New code should import `wellness.bloodwork_ingest`.
"""
# GENOMELENS-MOVED-MODULE-SHIM
import sys

from wellness import bloodwork_ingest as _moved

sys.modules[__name__] = _moved
