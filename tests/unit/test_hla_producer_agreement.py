# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Two producers must not disagree about the same locus in one report.

`pgx/hla.py` counted letters in a genotype string, so a homozygous-reference
tag SNP inside a reference block — which carries no string — returned None and
rendered as "untested", while `pgx/core.py` resolved the identical rsID through
the canonical accessor, got a callable dose of zero, and rendered "Negative
(proxy)". Both appeared in the same report.
"""

import pandas as pd
import pytest

from core.locus_resolution import allele_dose
from pgx.hla import _dose as hla_dose

TAG = "rs2395029"          # HLA-B*57:01 tag


def _frame(source, dose, gt=None):
    df = pd.DataFrame([(TAG, "6", 31431780, gt, source, dose)],
                      columns=["rsid", "chrom", "pos", "genotype", "source",
                               "alt_dosage"]).set_index("rsid")
    df.attrs["genomelens_assay"] = "wgs"
    return df


@pytest.mark.parametrize("source,dose,gt", [
    ("wgs_refblock", 0, None),
    ("wgs", 1, "AG"),
    ("wgs", 2, "GG"),
])
def test_both_producers_agree_on_the_same_locus(source, dose, gt):
    df = _frame(source, dose, gt)
    canonical = allele_dose(df, TAG, "G")
    expected = canonical.dose if canonical.callable else None
    assert hla_dose(df, TAG, "G") == expected


def test_a_reference_block_tag_is_no_longer_reported_untested():
    """The defect: this returned None on a locus the sequencing resolved."""
    assert hla_dose(_frame("wgs_refblock", 0), TAG, "G") == 0


def test_an_absent_tag_is_still_none_not_zero():
    """None must not become a quiet zero — that would assert the tag allele is
    absent at a locus never read."""
    empty = pd.DataFrame(columns=["chrom", "pos", "genotype"])
    assert hla_dose(empty, TAG, "G") is None


def test_the_evidence_class_is_unchanged():
    """A proxy resolved correctly is still a proxy. Fixing the representation
    must not promote a tag SNP to HLA typing."""
    import inspect
    from pgx import hla
    src = inspect.getsource(hla._dose)
    assert "not HLA typing" in src or "still a proxy" in src, \
        "the proxy caveat must remain attached to this accessor"
