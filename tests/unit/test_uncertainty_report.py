# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""uncertainty.html (report/uncertainty_report.py): three layers, one set of numbers, plain language, and the probability label.

Synthetic pooled reference scenario only (tools/econ_reference_scenario.py, BRCA1).
"""
from __future__ import annotations

import copy
import html as _html
import re

import pytest

from econ import hema as H
from report import uncertainty_report as U


def _text(h: str) -> str:
    return re.sub(r"\s+", " ", _html.unescape(re.sub(r"<[^>]+>", " ", h)))


_NUM = re.compile(r"-?\$?\d[\d,]*(?:\.\d+)?")


@pytest.fixture(scope="module")
def h():
    from tools.econ_reference_scenario import POOLED_GENE, build
    return build(pooled_gene=POOLED_GENE)["voi_result"]["pooled_economics"]["hema"]


@pytest.mark.parametrize("qualified", [False, True])
def test_the_public_layer_is_plain_language(h, qualified):
    t = _text(U.build_layers(h, qualified)["layer1"])
    assert H.plain_language_problems(t) == [], H.plain_language_problems(t)
    assert "value for money" in t and "does not mean that acting on the findings fails to help" in t


@pytest.mark.parametrize("qualified", [False, True])
def test_one_set_of_numbers_across_the_layers(h, qualified):
    """Every number printed in layers 1 and 2 is also printed in layer 3 (HEMA 6.3)."""
    L = U.build_layers(h, qualified)
    l3 = _text(L["layer3"])
    refs = re.compile(r"(HEMA|Table|section|sections)\s+\d+(\.\d+)*(\s*(and|,)\s*\d+(\.\d+)*)*")   # citations, not figures
    for name in ("layer1", "layer2"):
        for n in _NUM.findall(refs.sub(" ", _text(L[name]))):
            if n.strip("-$").replace(",", "") in {"1", "2", "3", "4", "5", "6", "7", "8", "9", "10", "20", "19"}:
                continue      # ordinals, HEMA section numbers and the "in 10" / "in 20" frequency frame
            assert n in l3, (name, n)


def test_unqualified_results_show_every_probability_claim_with_the_label(h):
    """Owner, 2026-11-29: a probability claim about a pooled result that is not evidence-qualified is shown, marked "Computed, not based on
    published data" with its basis, in every block that holds one; it used to be replaced by "not stated"."""
    page = U.render(h, False)
    t = _text(page)
    pp = h["per_person"]
    assert "not stated: the pooled result it describes is unresolved" not in t
    label = "Calculated from published data"
    assert t.count(label) >= 8, "each block of claims (layer 1, the decision table, scenarios, price range, options, thresholds, figures, EVPI) carries it"
    for x in (f"{pp['p_best']['testing']:.3f}", h["text"]["expected_loss_testing"], h["text"]["population_evpi"],
              h["text"]["testing_best_frequency"]):
        assert x in t, x
    assert h["text"]["mean_inhb_per_person"] in t and h["text"]["population_inhb"] in t
    # the label is words in the page, never a tooltip
    assert "title=" not in "".join(re.findall(r'<span class="prov-label"[^>]*>', page))


def test_the_label_sits_above_each_block_of_claims_not_after_the_page(h):
    page = U.render(h, False)
    decision = page.index("Decision uncertainty and its consequences")
    first_figure = page.index("Probability that testing is the option with the highest net benefit", decision)
    label = page.index("Calculated from published data", decision)
    assert label < first_figure, "the label comes before the table it marks"


def test_qualified_results_state_them(h):
    t = _text(U.render(h, True))
    assert f"{h['per_person']['p_best']['testing']:.3f}" in t and h["text"]["population_evpi"] in t
    assert "Calculated from published data" not in t, "a qualified pool needs no label"
    assert "not stated: the pooled result it describes is unresolved" not in t


def test_every_register_row_is_in_the_technical_layer_and_outside_rows_in_the_brief(h):
    L = U.build_layers(h, True)
    for r in h["register"]:
        assert r["id"] in L["layer3"], r["id"]
    for k in ("not_represented", "scenario_only"):
        for r in h["outside_psa"][k]:
            assert r["id"] in L["layer2"], r["id"]


def test_text_is_escaped(h):
    bad = copy.deepcopy(h)
    bad["register"][0]["title"] = "<script>alert(1)</script>"
    assert "<script>alert(1)</script>" not in U.render(bad, True)


def test_an_unavailable_block_says_so():
    page = U.render({"available": False, "reason": "no finding enters the pooled model"}, False)
    assert "Not produced for this run" in page and "no finding enters the pooled model" in page


def test_the_page_renders_from_the_payload():
    from tools.econ_reference_scenario import POOLED_GENE, build
    page = U.render_uncertainty_report(build(pooled_gene=POOLED_GENE)["payload"])
    assert "Decision brief" in page and "Technical report" in page and "What this means" in page
