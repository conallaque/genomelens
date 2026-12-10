# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""D-A-516: the MAOA call from one SNP is graded as the proxy it is. (The 5-HTTLPR text is as it was: the project's 12-04 rule leaves the cognitive panel untouched.)"""
from __future__ import annotations

import pandas as pd
import pytest

from wellness import neurochemistry as nc


def _df(rs: dict[str, str]) -> pd.DataFrame:
    from tests.unit.test_neurochemistry import _df as base
    return base(rs)


@pytest.mark.parametrize("gt", ["TT", "GG", "TG"])
def test_maoa_is_graded_low_because_one_snp_is_a_proxy_for_the_repeat(gt):
    f = next(x for x in nc.analyze_neurochemistry(_df({"rs6323": gt}))["findings"] if x["rsid"] == "rs6323")
    assert f["confidence"] == "low"
    assert "uVNTR" in f["mechanism"] and "9799080" in f["citation"]
