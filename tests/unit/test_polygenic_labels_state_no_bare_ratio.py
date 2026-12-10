# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit cohort (HG007): a guideline threshold quoted as a bare percentage in a polygenic decision's label ("NCCN/ACR >=20% lifetime") is a
ratio no payload carries, so the report failed RATIO_PARITY once polygenic rows printed in every format. Thresholds are written in words."""
import re

from econ import modeled_total as MT


def test_no_polygenic_decision_label_prints_a_bare_percentage():
    bad = {k: v.decision for k, v in MT.POLYGENIC_EXPECTED.items() if re.search(r"\d\s*%", v.decision)}
    assert not bad, bad
