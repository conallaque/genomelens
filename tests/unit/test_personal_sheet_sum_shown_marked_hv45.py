# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The personal sheet's cross-item sum is shown, marked, and stays out of every headline and total (inventory HV-45).

HISTORY. `tests/unit/test_cross_item_totals_withheld.py` still pins that the NINE total fields of the personal view are None: a machine reader that takes
`total_health_economic_value` for a quantity finds none. Until 2026-11-29 the sums themselves were computed and never printed (a sum across items the
canonical set classifies UNRESOLVED is not a quantity, §33). The project's ruling ("fix ALL hidden values that are calculated"; then "ideally all of this
would be visible but marked ... the whole point of the calculations was to show it") reversed the hiding: the sums are carried in `personal_view.
calculated_sums` and printed under the sheet's items table in a container that opens with the provenance label and says what the sum is not. They are in
no headline, in no total, and never added to the reference-case result. Synthetic reference scenario only.
"""
from __future__ import annotations

import html as _html
import json
import re

import pytest

from core import provenance_labels as pl
from core.privacy_mode import ExecutionMode, active_mode, set_active_mode
from report.econ_anchor import ILLUSTRATIVE
from report.payload import calculated_sums_of, payload_to_json

LEGACY = ("medical_cost_avoided", "intervention_cost", "net_cash", "qaly_gain", "monetized_qaly_value", "total_health_economic_value",
          "canonical_total_expected_nmb", "legacy_curated_total", "value_per_dollar_of_testing")


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import build
    return build()


@pytest.fixture(scope="module")
def arts(built):
    from tools.econ_reference_scenario import artifacts
    prev = active_mode()
    set_active_mode(ExecutionMode.PERSONAL_LOCAL)
    try:
        return dict(artifacts(built))
    finally:
        set_active_mode(prev)


def _text(h: str) -> str:
    h = re.sub(r"<(script|style)[^>]*>.*?</\1>", " ", h, flags=re.S | re.I)
    return _html.unescape(re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", h)))


def test_the_nine_withheld_fields_stay_none_and_the_sums_are_carried_apart(built):
    pv = built["payload"].personal_view
    for k in LEGACY:
        assert getattr(pv, k) is None, k
    s = pv.calculated_sums
    pe = built["personal_econ"]
    assert s["total_net"] == pe["total_net"] == 28230 and s["total_avoided"] == pe["total_avoided"] and s["total_intervention"] == pe["total_intervention"]
    assert s["label"] == pl.CALCULATED_FROM_PUBLISHED and s["n_items"] == pe["n_items"] == 2
    assert "UNRESOLVED" in s["basis"] and "sits in no headline" in s["basis"]


def test_the_json_carries_the_sum_with_its_label_and_still_no_total_field(built):
    pv = json.loads(payload_to_json(built["payload"]))["personal_view"]
    assert pv["total_health_economic_value"] is None and pv["net_cash"] is None
    assert pv["calculated_sums"]["total_net"] == 28230 and pv["calculated_sums"]["label"] == "Calculated from published data"


def test_the_sheet_prints_the_sum_marked_under_the_items_table(arts):
    html = arts["economic_analysis.html"]
    t = _text(html)
    assert "Sum across the 2 personal-sheet items, before pooling: net $28,230" in t
    assert "health value $26,492 (0.26 QALYs at the threshold)" in t and "cost of acting $3,525" in t and "value per testing dollar 40.3" in t
    assert "illustrative ±50% of the net, not a confidence interval" in t
    assert "it is in no headline and is never added to the reference-case result" in t
    assert t.index("Net value") < t.index("Sum across the 2 personal-sheet items"), "under the table, not above it"
    i = html.index("Sum across the 2 personal-sheet items")
    container = html[html.rindex("<div", 0, i):i]
    assert ILLUSTRATIVE in container and pl.CALCULATED_FROM_PUBLISHED in container and 'data-prov="computed"' in container
    assert "title=" not in container
    assert "a sum across these items is not a quantity this engine can qualify" in t


def test_the_consolidated_page_prints_it_too_and_the_main_report_does_not_need_to(arts):
    assert "Sum across the 2 personal-sheet items" in _text(arts["economics.html"])


def test_the_marked_sum_passes_the_parity_audit(built, arts):
    from tools import econ_parity as ep
    a = ep.audit(built, dict(arts))
    assert a["unmatched"] == [], a["unmatched"][:3]
    for gate in ("ENTITY_LEVEL_PARITY", "SIGN_SENSITIVE_PARITY", "RATIO_PARITY"):
        assert a["gates"][gate] == "PASS", gate


def test_the_sum_without_its_mark_or_its_label_is_not_exempt_from_the_audit(built, arts):
    """The mark alone, or the label alone, buys nothing: the same page with either removed has the sum as an unmatched figure."""
    from tools import econ_parity as ep
    html = arts["economic_analysis.html"]
    no_mark = html.replace(ILLUSTRATIVE, "")
    a = ep.audit(built, {**arts, "economic_analysis.html": no_mark})
    assert any("28,230" in str(u.get("context", "")) or "28,230" in str(u.get("text", "")) for u in a["unmatched"]), a["unmatched"][:2]
    no_label = re.sub(r'<span class="prov-label"[^>]*>Calculated from published data</span>', "", html)
    b = ep.audit(built, {**arts, "economic_analysis.html": no_label})
    assert any("28,230" in str(u.get("context", "")) or "28,230" in str(u.get("text", "")) for u in b["unmatched"]), b["unmatched"][:2]


def test_the_sum_is_in_no_headline_and_no_total(built):
    p = built["payload"]
    sums = {v for v in p.personal_view.calculated_sums.values() if isinstance(v, int | float) and abs(v) > 1000}
    heads = p.qualified_economics.get("headline") or {}
    for k in ("evidence_qualified_total", "partially_supported_total", "assumption_driven_total", "scenario_or_synthetic_total", "legacy_unqualified_total"):
        assert heads.get(k) not in sums, k
    assert getattr(p.projected_values, "total", None) is None or (p.projected_values.total or {}).get("value") not in sums


def test_a_sheet_with_no_items_prints_no_sum():
    assert calculated_sums_of({"n_items": 0, "total_net": 0}) == {} and calculated_sums_of({}) == {}
