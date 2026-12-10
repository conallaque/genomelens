# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""BRCA2 through the REAL producers and the rendered section (2026-09-26):
a valid pathway must reach the economics and the page, not merely a
refusal be blocked. Synthetic finding; no personal data."""
import re

import pytest

from report.renderers import render_modeled_total_section
from tests.unit.test_audit_regressions_round7 import _run


def _html(p):
    return render_modeled_total_section(p)


@pytest.fixture(scope="module")
def runs():
    return {sx: _run("BRCA2", sx, 45) for sx in ("female", "male", None)}


def test_female_brca2_is_priced_on_the_female_pathway_and_rendered(runs):
    _, r, p = runs["female"]
    mt = r["modeled_total"]
    (d,) = [x for x in mt["decisions"] if x["decision"] == "carrier_hboc"]
    assert d["nmb"] > 0 and mt["evidence_supported_value"] == pytest.approx(d["nmb"])
    assert mt["sex_context"]["state"] == "SEX_KNOWN_FEMALE"
    html = _html(p)
    shown = f"${d['nmb']:,.0f}"
    assert shown in html and "data-econ-key" in html
    assert "INCOMPLETE ASSESSMENT" not in html


def test_male_brca2_is_actionable_unquantified_and_says_so(runs):
    _, r, p = runs["male"]
    mt = r["modeled_total"]
    assert not [x for x in mt["decisions"] if str(x["decision"]).startswith("carrier_hboc")]
    assert any("BRCA1/2 in a man" in x["reason"] for x in mt["excluded"])
    assert mt["assessment"]["state"] == "INCOMPLETE_ASSESSMENT"
    assert "INCOMPLETE ASSESSMENT" in _html(p)


def test_unresolved_sex_brca2_shows_both_branches_on_the_page(runs):
    _, r, p = runs[None]
    mt = r["modeled_total"]
    br = mt["sex_branches"]
    f = br["SEX_KNOWN_FEMALE"]["evidence_supported_value"]
    assert f > 0 and mt["evidence_supported_range_if_sex_unresolved"][1] == pytest.approx(f)
    html = _html(p)
    assert "If female" in html and "If male" in html and "SEX_UNRESOLVED" in html
    assert f"${f:,.0f}" in html
    # the headline is NOT the higher branch
    assert mt["evidence_supported_value"] < f
