# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-892 (project rule: nothing hidden): every population testing strategy that applies to a genome appears on report.html, on
economic_report.html and on economic_genomics_summary.html. A capped list used to push a strategy off both economic pages as soon as another
one ranked above it (public HG006: the Lynch, hereditary breast and ovarian cancer and familial hypercholesterolemia screening strategy,
after a thiopurine strategy was added). The top ones lead and the rest follow under 'Other strategies that apply'."""
from __future__ import annotations

import gzip
import html
import json
import re
from pathlib import Path

import pytest

from report import economic_editions as ED
from report import economic_opportunity as eo
from report import economic_report as er
from report import economic_views as V
from report.public_export import payload_from_json

FX = Path(__file__).resolve().parents[1] / "fixtures" / "presentation"
NAMES = ("hu4AE0F2", "hu9B70F8", "huB74692", "HG003", "huFE0257", "huC8266A", "NA12878")


def _payload(name: str):
    with gzip.open(FX / f"{name}.json.gz") as f:
        return payload_from_json(json.load(f))


def _norm(s: str) -> str:
    return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", s))).strip().rstrip(".")


def _report_labels(h: str) -> set:
    block = re.search(r"POPULATION TESTING STRATEGY: the.*?</ul>", h, re.S)
    return {_norm(x) for x in re.findall(r"<li><strong>(.*?)</strong>", block.group(0), re.S)} if block else set()


def _page_labels(h: str) -> set:
    labs = {_norm(x) for x in re.findall(r"<b>POPULATION TESTING STRATEGY: ([^<]*)</b>", h)}
    return {x for x in labs if not any(y != x and y.startswith(x.rstrip("…").rstrip()) for y in labs)}   # drop the compact page's clipped copy


@pytest.mark.parametrize("name", NAMES)
def test_the_same_strategies_on_all_three_pages(name):
    p = _payload(name)
    f = f"{name}.vcf.gz"
    want = _report_labels(eo.render_economic_opportunity(p, f))
    assert _page_labels(er.render_economic_report(p, f)) == want
    assert _page_labels(ED.render_genomics_summary(p, f)) == want


def test_a_third_strategy_follows_the_leaders_under_its_own_heading():
    items = [{"cls": eo.TESTING, "finding": f"s{i}", "ts": {"label": f"Strategy {i}", "printed": f"text {i}", "nmb_per_patient_tested": 100.0 * i,
                                                              "dqaly": 0.01, "dcost_2019": 5.0, "value_age": 40}} for i in range(1, 5)]
    out = V.population_html({"items": items})
    assert out.count("POPULATION TESTING STRATEGY:") == 4
    assert out.index("Other strategies that apply") > out.index("Strategy 2") and out.index("Other strategies that apply") < out.index("Strategy 3")
    assert "net monetary benefit" in out[out.index("Strategy 4"):]
    assert "Other strategies that apply" not in V.population_html({"items": items[:2]})
