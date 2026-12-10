# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A non-zero authoritative amount is never printed as a literal $0 by any
money formatter (benchmark pass, 2026-09-28). A true zero stays "$0"."""
import pytest

CASES = [(0.01, "$0.01"), (0.09, "$0.09"), (-0.01, "-$0.01"), (-0.09, "-$0.09"), (0.0, "$0")]


def _formatters():
    from report import renderers as R, economic_opportunity as EO, format as F
    from econ import health_economics as HE
    out = {"format.money": F.money, "health_economics._money": HE._money, "opportunity._m": EO._m}
    return out


@pytest.mark.parametrize("v,want", CASES)
def test_every_shared_formatter_keeps_a_nonzero_nonzero(v, want):
    for name, fn in _formatters().items():
        got = fn(v)
        assert got == want, (name, v, got)


def test_never_false_zero_only_intervenes_where_the_places_would_round_to_zero():
    from report import renderers as R
    # 2 places: 0.09 and 0.01 are representable, so no intervention (None);
    # 0 places: they would print $0, so the digits are kept
    for v in (0.01, 0.09, -0.01, -0.09):
        assert R._never_false_zero(v, 2) is None
        z = R._never_false_zero(v, 0)
        assert z and z.lstrip("-") != "$0", (v, z)
    assert R._never_false_zero(0.0, 0) is None
