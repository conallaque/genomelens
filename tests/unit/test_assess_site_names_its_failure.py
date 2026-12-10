# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""`core.reads.assess_site` names why a site could not be read.

It reported "contig absent from the alignment" for ANY exception from the depth query, so a corrupt or unindexed
alignment read as a missing contig. A missing contig (`resolve_contig` raises `ReadSourceError`) still reports
`not_covered` with that reason; any other failure is `not_assessable` and names the error type. Neither is a negative.
"""
from core.reads import ReadSourceError, assess_site


class _Source:
    def __init__(self, exc):
        self.exc = exc

    def depth_profile(self, chrom, start, end):
        raise self.exc


def test_a_missing_contig_is_not_covered():
    out = assess_site(_Source(ReadSourceError("contig '7' is not in x.bam")), "7", 100, {"alt": "A"}, is_indel=False)
    assert out == {"state": "not_covered", "reason": "contig absent from the alignment"}


def test_any_other_failure_is_not_assessable_and_named():
    out = assess_site(_Source(OSError("truncated BAM")), "7", 100, {"alt": "A"}, is_indel=False)
    assert out["state"] == "not_assessable"
    assert "OSError" in out["reason"] and "contig absent" not in out["reason"]
