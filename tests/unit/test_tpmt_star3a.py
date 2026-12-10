# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""TPMT *3A is one allele (A154T + Y240C): a double heterozygote is presumed
*1/*3A (IM), never scored as two alleles (PM). 2026-09-26. Synthetic only."""
import pandas as pd

from pgx.core import GENES, _analyze_gene


def _frame(gts):
    return pd.DataFrame({"chrom": ["6"] * len(gts), "pos": list(range(len(gts))),
                         "genotype": list(gts.values())},
                        index=pd.Index(list(gts), name="rsid"))


def test_a_double_heterozygote_is_presumed_star3a_and_intermediate():
    r = _analyze_gene("TPMT", GENES["TPMT"], _frame({"rs1142345": "CT", "rs1800460": "CT"}))
    assert r["phenotype_code"] == "IM"
    assert "cannot be excluded" in r["phase_caveat"]


def test_star3a_homozygote_is_poor_and_star3c_alone_is_intermediate():
    assert _analyze_gene("TPMT", GENES["TPMT"],
                         _frame({"rs1142345": "CC", "rs1800460": "TT"}))["phenotype_code"] == "PM"
    r = _analyze_gene("TPMT", GENES["TPMT"], _frame({"rs1142345": "CT", "rs1800460": "CC"}))
    assert r["phenotype_code"] == "IM" and not r["phase_caveat"]
