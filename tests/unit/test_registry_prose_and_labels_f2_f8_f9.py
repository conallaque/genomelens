# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""F2, F8 and F9 (2026-11-28, review R2): what the engine's documents and labels say about three published evaluations is what the papers print.

F2: the evidence registry's Schofield 2025 lines called a TOTAL a gain (78,974 QALYs) and said the result was robust "unless test price rises >75%" when Table 2 shows it already misses the A$50,000 threshold against the
300-condition panel at +75%. F8: the Guzauskas 2023 ex-ante row printed "everyone screened" although the paper's decision trees account for persons who declined screening. F9: the Dong 2023 module's docstring said uptake was
"observed, not assumed" with 580 and 524 eligible people (the paper's adherence of 85% and 90% is an input from randomized trials, and the eligible are 583 and 516), and the registry called the Veterans' own mix the "observed
US mix". Published figures only."""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from econ.modeled_total import hereditary_panel_ex_ante
from econ.parameters import external_cea as ec
from econ.parameters import params as ep
from econ.pathways.pgx import usual_care_comparator as ucc
from econ.research import vha_antiplatelet_model as vha

ROOT = Path(__file__).resolve().parents[2]
REGISTRY = (ROOT / "docs" / "evidence" / "ECONOMIC-EVIDENCE-REGISTRY.md").read_text(encoding="utf-8")


def _flat(text: str) -> str:
    return re.sub(r"\s+", " ", text)


# ── F2: the registry's Schofield lines ─────────────────────────────────────────────────────────────────────────────

def test_the_registry_no_longer_calls_a_total_a_gain_or_says_robust_up_to_a_75_percent_price_rise():
    assert "+78,974 per cohort" not in REGISTRY and "robust unless test price rises >75%" not in REGISTRY
    row = next(line for line in REGISTRY.splitlines() if line.startswith("| QALY | 78,974"))
    assert "a TOTAL, not a gain" in row and "Table 1" in row
    result = next(line for line in REGISTRY.splitlines() if line.startswith("| Result | **cost-saving**"))
    for must in ("A$68,377", "A$50,000", "A$9,718", "already not cost-effective", "−75%", "applies −25%"):
        assert must in result, must


def test_the_gains_the_registry_gives_are_the_differences_of_table_1s_totals():
    """Table 1's total QALYs (thousands): none 68.9, expanded 78.9, three-gene 69.5, 300-condition 78.3; the text prints 78,974 and 69,536 for the first and third."""
    assert round(78.9 - 68.9, 1) == 10.0 and round(78.9 - 69.5, 1) == 9.4 and round(78.9 - 78.3, 1) == 0.6
    assert 78_974 - 69_536 == 9_438
    assert "10.0 thousand against no screening" in REGISTRY and "9.4 thousand against the 3-gene panel" in REGISTRY and "0.6 thousand against the 300-condition panel" in REGISTRY
    assert 113_253 > 102_817                                                          # life-years fall with screening while QALYs rise: a convention the paper does not define
    assert "113,253 to 102,817" in REGISTRY


def test_table_2s_minus_75_row_applies_minus_25_percent_and_plus_75_applies_plus_75():
    base = 146.6                                                                      # the up-front screening cost of the expanded panel, A$ million (Table 1)
    minus, plus = 0.75 * base, 1.75 * base
    assert minus == pytest.approx(109.8, abs=0.2) and plus == pytest.approx(256.7, abs=0.2)
    assert 68_377 > 50_000 > 9_718                                                    # at +75%: not cost-effective against the 300-condition panel, cost-effective against the three-gene panel


# ── F8: the Guzauskas ex-ante row ──────────────────────────────────────────────────────────────────────────────────

def test_the_ex_ante_row_does_not_say_everyone_is_screened_and_names_the_price_year_of_its_cost():
    r = hereditary_panel_ex_ante(30, 100_000.0)
    assert "everyone screened" not in r["printed"] and "screening offered to everyone with some declining it" in r["printed"]
    assert r["printed"].startswith("Hypothetical, based on assumptions")
    # the field's legacy name holds price-year dollars, and the row says which year (F8)
    assert r["dcost_price_year"] == ep.price_year() and r["price_year"] == 2020 and r["dcost_2019"] != pytest.approx(339.0)


def test_the_source_comment_says_uptake_is_below_100_percent():
    src = (ROOT / "econ" / "totals" / "modeled_total.py").read_text(encoding="utf-8")
    assert "full screening uptake" not in src and "screening uptake below 100%" in src
    assert "legacy name" in src and src.count("`dcost_2019` is") >= 2


# ── F9: the Dong module's docstring and the registry's label ───────────────────────────────────────────────────────

def test_the_eligible_counts_and_the_adherence_inputs_reproduce_the_printed_switches():
    clopidogrel, potent, lof = 2083, 151 + 566, 0.28                                  # the paper's printed baseline assignments and carrier prevalence
    assert round(clopidogrel * lof) == 583 and round(potent * (1 - lof)) == 516
    assert round(clopidogrel * lof * 0.85) == vha.PUBLISHED_SWITCHES.escalations == 496
    assert round(potent * (1 - lof) * 0.90) == vha.PUBLISHED_SWITCHES.de_escalations == 465


def test_the_switch_docstring_says_the_adherence_is_an_input_and_gives_the_right_eligible_counts():
    doc = _flat(vha.SwitchCounts.__doc__)
    assert "583 carriers" in doc and "516 non-carriers" in doc and "INPUT" in doc and "RCTs" in doc
    assert "580" not in doc and "524" not in doc and "observed, not assumed" not in doc


def test_the_registry_names_the_veterans_mix_as_the_veterans_and_the_us_mix_is_the_other_one():
    c = ec.EXTERNAL_CEAS["clopidogrel_vha"]
    assert "observed US mix" not in c.comparator and "Veterans Health Administration's own mix" in c.comparator
    assert ucc.US_P2Y12_MIX == {"clopidogrel": 0.552, "potent_p2y12": 0.448} and vha.USUAL_CARE_MIX["clopidogrel"] == 0.74
