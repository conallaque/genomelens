# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""CROSS_ITEM_TOTALS_UNWIRED_FROM_THE_PERSONAL_SHEET, verification (2026-10-21); the sum shown, marked, 2026-11-29.

HISTORY. The stance recorded on 2026-10-21 was that the personal sheet's items are shown one by one with their states and no total across them
is printed; this file pinned that no cross-item figure appeared in any artifact or in the payload JSON. The project's ruling of 2026-11-29 ("fix
ALL hidden values that are calculated"; "visible but marked", inventory HV-45) reversed the printing: the sum is shown under the sheet's items in
a container that opens with the provenance label, and the payload carries it under `personal_view.calculated_sums`. What this file now pins is
that the sum appears ONLY there: in no other place on any artifact, in no other field of the payload, and in no headline or total. Synthetic
inputs only.
"""
from __future__ import annotations

import re

import pytest

TOTAL_KEYS = ("total_avoided", "total_qaly_value", "total_intervention",
              "total_net", "net_low", "net_high", "gross_benefit", "net_cash",
              "downstream_cash_impact", "full_program_cash_impact",
              "testing_cost", "efficacy_net")


@pytest.fixture(scope="module")
def built():
    from tools.econ_reference_scenario import build
    return build()


@pytest.fixture(scope="module")
def artifacts(built):
    from tools.econ_reference_scenario import artifacts
    return artifacts(built)


def _text(html: str) -> str:
    t = re.sub(r"<(script|style).*?</\1>", "", html, flags=re.S)
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", t))


def _per_item_numbers(pe) -> set[int]:
    out = set()
    for it in pe["items"]:
        for k in ("avoided", "qaly_value", "intervention", "net"):
            out.add(abs(round(it[k])))
    return out


def test_the_sheet_still_computes_the_totals_so_the_check_is_not_vacuous(built):
    pe = built["personal_econ"]
    assert len(pe["items"]) == 2
    assert pe["total_net"] == 28230           # 26,644 + 1,586 (the DPP item is intention-to-treat since the final audit, M6; was 7,968); was 24,020 = 22,765 + 1,255 at WTP $100,000 (2019 USD)
    assert abs(pe["total_net"]) not in _per_item_numbers(pe)


def _probes(pe) -> dict[str, int]:
    own = _per_item_numbers(pe)
    probes = {}
    for k in TOTAL_KEYS:
        v = pe.get(k)
        if isinstance(v, (int, float)):
            n = abs(round(v))
            if n >= 1000 and n not in own:        # a coincidence with an item is not a leak
                probes[k] = n
    assert "total_net" in probes
    return probes


SUM_HEAD = "Sum across the"


def test_a_cross_item_figure_is_printed_only_inside_the_marked_sum(built, artifacts):
    """Every printed cross-item figure sits in the sum's own container, after its label; none appears anywhere else on any artifact."""
    from core import provenance_labels as pl
    probes = _probes(built["personal_econ"])
    seen = 0
    for name, html in artifacts.items():
        t = _text(html)
        for k, n in probes.items():
            for m in re.finditer(rf"-?\${n:,}(?![\d,])", t):
                seen += 1
                before = t[max(0, m.start() - 700):m.start()]
                assert SUM_HEAD in before and pl.CALCULATED_FROM_PUBLISHED in before, (name, k, n, before[-200:])
        if SUM_HEAD not in t:
            assert not any(re.search(rf"-?\${n:,}(?![\d,])", t) for n in probes.values()), name
    assert seen, "anti-vacuity: the sum is printed somewhere"
    assert SUM_HEAD not in _text(artifacts.get("report.html", "")), "the main report prints no cross-item sum"


def test_a_cross_item_figure_is_in_the_payload_json_only_under_calculated_sums(built):
    import json
    from report.payload import payload_to_json
    pe = built["personal_econ"]
    d = json.loads(payload_to_json(built["payload"]))
    cs = d["personal_view"].pop("calculated_sums")
    assert cs["total_net"] == pe["total_net"] and cs["label"] == "Calculated from published data"
    s = json.dumps(d)
    for k, n in _probes(pe).items():
        assert not re.search(rf"(?<![\d.]){n}(?![\d])", s), (k, n)


def test_the_sheet_says_the_sum_is_in_no_headline_and_no_result(artifacts):
    t = _text(artifacts["economic_analysis.html"])
    assert "it is in no headline and is never added to the reference-case result" in t
    assert "a sum across these items is not a quantity this engine can qualify" in t
