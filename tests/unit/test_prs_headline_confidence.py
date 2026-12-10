# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The "Elevated / High" headline sentences carry each score's confidence label and coverage exactly as its card does (2026-12-07). A Low-confidence score stays in the headline, labeled; nothing is dropped, and no tier, percentile or dollar figure changes. Synthetic panels only."""
from __future__ import annotations

import re

from report.pages.polygenic import build_expanded_pgs_html, build_prs_html


def _panel(label: str, tier: str, cls: str, pct: float, conf: str, pct_callable: float) -> dict:
    return {"label": label, "short": "", "pgs_id": "PGS000000", "population_lifetime_risk": "n/a",
            "result": {"status": "computed", "tier": tier, "tier_class": cls, "percentile": pct, "confidence": conf, "z_score": 1.5, "coverage": {"pct_callable": pct_callable, "chip": 10, "imputed": 0, "total": 26}}}


PANELS = {"t2d": _panel("Type 2 Diabetes", "High", "tier-high", 100.0, "low", 38), "af": _panel("Atrial Fibrillation", "High", "tier-high", 100.0, "low", 39),
          "lung": _panel("Lung Cancer", "High", "tier-high", 99.0, "high", 91), "pad": _panel("Peripheral Artery Disease", "Elevated", "tier-elevated", 93.0, "moderate", 74)}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html)).strip()


def _headline(html: str) -> str:
    return html[html.index('class="prs-headline"'):html.index("</ul>", html.index('class="prs-headline"'))]


def _expanded() -> str:
    return build_expanded_pgs_html({"available": True, "panels": PANELS, "headline_findings": list(PANELS.items()), "n_panels": 4})


def test_each_headline_item_carries_its_confidence_label_and_coverage():
    head = _text(_headline(_expanded()))
    assert "Type 2 Diabetes — High (100th percentile; Low confidence, 38% of variants)" in head
    assert "Atrial Fibrillation — High (100th percentile; Low confidence, 39% of variants)" in head
    assert "Lung Cancer — High (99th percentile; High confidence, 91% of variants)" in head
    assert "Peripheral Artery Disease — Elevated (93rd percentile; Moderate confidence, 74% of variants)" in head


def test_the_items_keep_their_order_and_a_low_confidence_item_is_not_dropped():
    head = _text(_headline(_expanded()))
    order = [head.index(n) for n in ("Type 2 Diabetes", "Atrial Fibrillation", "Lung Cancer", "Peripheral Artery Disease")]
    assert order == sorted(order)


def test_every_headline_items_confidence_and_coverage_equal_its_cards():
    html = _expanded()
    head = _text(_headline(html))
    for p in PANELS.values():
        card = html[html.index(p["label"], html.index('class="prs-card"')):]
        card = card[:card.index("prs-ref")]
        label = {"low": "Low confidence", "high": "High confidence", "moderate": "Moderate confidence"}[p["result"]["confidence"]]
        cov = p["result"]["coverage"]["pct_callable"]
        assert label in _text(card) and f"Coverage: {cov}%" in _text(card)
        assert f"{p['label']} — {p['result']['tier']}" in head and f"{label}, {cov}% of variants" in head


def test_the_curated_panel_headline_carries_the_same_basis():
    panel = {"label": "Coronary artery disease", "short": "", "result": {**PANELS["lung"]["result"], "confidence": "low", "coverage": {"pct_callable": 40}}}
    html = build_prs_html({"panels": {"x": {"result": {"status": "not_applicable", "reason": "r"}}}, "headline_findings": [("Coronary artery disease", panel)]})
    assert "Coronary artery disease — High (99th percentile; Low confidence, 40% of variants)" in _text(_headline(html))
