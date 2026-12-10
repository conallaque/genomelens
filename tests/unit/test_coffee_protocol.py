# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The cross-panel coffee insight follows the person's CYP1A2 rs762551 genotype.

SYNTHETIC GENOTYPES -- NOT A REAL PERSON.

Before 2026-11-13 it fired for everyone with a neurochemistry result and told them all they clear caffeine fast, with a
200 mg per-dose ceiling attributed to COMT and MAOA. It looked for CYP1A2 under a `pgx_result` key nothing writes.
"""
from __future__ import annotations

import pandas as pd
import pytest

from wellness.holistic_synthesis import _detect_coffee_synthesis
from wellness.neurochemistry import build_composite


def _neuro(gt: str | None) -> dict:
    return {"composite": {"comt_class": "warrior", "maoa_class": "MAOA-H", "cyp1a2_rs762551": gt}}


def test_no_cyp1a2_genotype_no_coffee_protocol():
    assert _detect_coffee_synthesis(_neuro(None), {}) is None
    assert _detect_coffee_synthesis(None, None) is None


def test_the_slower_genotype_gets_the_slower_advice():
    ins = _detect_coffee_synthesis(_neuro("CC"), None)
    assert "slower caffeine-metabolism genotype" in ins["explanation"]
    assert "200 mg a day" in ins["action"] and "none after noon" in ins["action"]
    assert "clear caffeine and catecholamines fast" not in ins["explanation"]


@pytest.mark.parametrize("gt", ["AA", "AC"])
def test_the_faster_genotypes_get_the_faster_advice(gt):
    ins = _detect_coffee_synthesis(_neuro(gt), None)
    # owner 2026-12-03: AC is named the intermediate genotype; the advice is unchanged
    assert f"rs762551 {gt}: the {'intermediate' if gt == 'AC' else 'faster'}" in ins["explanation"]
    assert "400 mg a day" in ins["action"]


def test_comt_and_maoa_set_no_dose():
    ins = _detect_coffee_synthesis(_neuro("AA"), None)
    assert "do not set a caffeine dose" in ins["explanation"]
    assert "bolus" not in ins["action"]


def test_the_composite_carries_the_cyp1a2_genotype():
    df = pd.DataFrame({"genotype": ["CC", "AG"]}, index=["rs762551", "rs4680"])
    df.index.name = "rsid"
    assert build_composite(df, [])["cyp1a2_rs762551"] == "CC"
