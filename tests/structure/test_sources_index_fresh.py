# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The sources reference sheet (`docs/reference/SOURCES.md` and `docs/reference/sources/`) is current with the code.

Regenerated offline from the code and `data/reference/pubmed_metadata.json`; a new PMID shows as "not yet looked up"
until `python -m tools.dev.sources_index --fetch` is run, so this never needs the network.
"""
from tools.dev import sources_index


def test_the_sources_index_is_current():
    assert sources_index.main(["--check"]) == 0, "run `python -m tools.dev.sources_index` and commit the result"
