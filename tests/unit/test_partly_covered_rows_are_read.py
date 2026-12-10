# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 H-14: a condition whose genes were covered at adequate depth over only part of their coding exons printed "X was not fully assessed."
The inputs allow a reading of the covered part, so the headline now gives it (no pathogenic variant in the share read) and says the rest was
not read. The status stays not_assessed, so the row is never counted as a clean result. SYNTHETIC blocks -- NOT A REAL PERSON.
"""
from __future__ import annotations

from tests.unit.test_urologic_engine import _block, _run, _vcf


def test_a_thin_brca1_block_is_read_for_the_part_it_covers(tmp_path):
    c = _run(_vcf(tmp_path, [_block("BRCA1", mindp=5)]), conditions=["brca1"])["conditions"]["brca1"]
    assert c["status"] == "not_assessed" and "was not fully assessed" not in c["headline"]
    share = c["coverage"]["BRCA1"]["exon_fraction_adequate"]
    assert c["headline"].startswith(f"No pathogenic {c['short']} variant was found in the part of the coding exons read at adequate depth (BRCA1 {share:.0%})")
    assert "the rest was not read" in c["headline"]
    assert c["headline"].endswith("Small variants only: deletions and rearrangements were not assessed.")     # brca1 flags deletions (RC7 D-A-201)
