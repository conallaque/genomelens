# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A published figure quoted beside its PMID in a not-valued reason is a
cited input, allowed ONLY inside that sentence -- the same amount anywhere
else in a report stays unmatched. Synthetic text only."""
from tools import econ_parity as P


def _match(text):
    return next(P._MONEY.finditer(text))


def test_the_quoted_figure_is_allowed_beside_its_pmid():
    t = "coronary artery disease (JAHA 2022, PMID 35699184: +0.011 QALYs and -$181 at 10 years)"
    assert P._quoted_beside_its_pmid(t, _match(t))


def test_the_same_amount_elsewhere_is_not():
    t = "Expected value today for this finding: $181 over ten years."
    assert not P._quoted_beside_its_pmid(t, _match(t))
