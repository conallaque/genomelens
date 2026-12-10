# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The release and report-format versions printed on every report.

Layer: L0 foundation. Moved verbatim from `analyze.py` (restructure Phase 6).
"""

REPORT_VERSION = "6.23.0"

# The release a reader sees. REPORT_VERSION is the report format, which the JSON outputs carry; the two
# were printed as one number, so the cover of a v1.11 report said "v6.23.0".
# The author named the release v2.0 (2026-11-24). This public release is the final v2.0, so RELEASE_STATE
# is "" and the label is "v2.0". tests/unit/test_release_name.py keeps these in step with the package version in pyproject.toml.
RELEASE_NUMBER = "2.0"
RELEASE_STATE = ""
RELEASE_LABEL = f"v{RELEASE_NUMBER} ({RELEASE_STATE})" if RELEASE_STATE else f"v{RELEASE_NUMBER}"
VERSION_LABEL = f"GenomeLens {RELEASE_LABEL} (report format {REPORT_VERSION})"
CITATION_VERSION = f"{RELEASE_NUMBER}, {RELEASE_STATE}" if RELEASE_STATE else RELEASE_NUMBER      # for "(Version ...)" in a suggested citation
