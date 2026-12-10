# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-841: CPIC's in-frame RYR1 deletion c.7042_7044delGAG matches, however the row writes it, so its carrier gets the malignant-hyperthermia value."""
from __future__ import annotations

import pytest

from econ.totals import modeled_total as MT


def test_the_deletion_is_in_the_position_set_by_one_key():
    assert "c.7042_7044del" in MT.EMHG_POSITIONS and "c.7300G" in MT.EMHG_POSITIONS


@pytest.mark.parametrize("label", ["RYR1 c.7042_7044delGAG", "RYR1 c.7042_7044del", "RYR1 NM_000540.3:c.7042_7044delGAG (p.Glu2348del)"])
def test_a_row_naming_the_deletion_gets_the_mh_value(label):
    assert MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": label}]) is None


def test_other_variants_are_unchanged():
    assert MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 c.7300G>A"}]) is None
    kind, why = MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 c.7835+2T>G"}])
    assert kind == MT.APPL_NO_CHANGE and "not on that list" in why
    kind, _ = MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 pathogenic (ClinVar)"}])
    assert kind == MT.APPL_UNQUANTIFIED


def test_a_nearby_deletion_not_on_the_list_is_no_change_in_care():
    kind, _ = MT.ryr1_emhg_outcome([{"gene": "RYR1", "label": "RYR1 c.7042_7047delGAGGAG"}])
    assert kind == MT.APPL_NO_CHANGE
