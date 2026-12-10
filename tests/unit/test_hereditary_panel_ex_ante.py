# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The ex-ante hereditary-panel row (project, 2026-10-20): a population average per person screened, labeled
"Hypothetical, based on assumptions", never this genome's value and never in a total."""
from __future__ import annotations

import gzip
import html
import json
import re
from pathlib import Path

import pytest

from econ.modeled_total import (
    HEREDITARY_PANEL_ICER,
    HEREDITARY_PANEL_LABEL,
    hereditary_panel_ex_ante,
    price_factor,
)
from econ.parameters import params as ep


def test_it_reproduces_the_sources_per_person_figures():
    r = hereditary_panel_ex_ante(30, 100_000.0)
    assert r["dqaly"] == pytest.approx(495 / 100_000)
    assert r["dcost_2019"] == pytest.approx(339.0 * price_factor(2020), abs=0.01)
    assert r["nmb_per_patient_tested"] == pytest.approx(495.0 - 339.0 * price_factor(2020), abs=0.01)
    assert r["sources"] == ["PMID 37155986"] and r["price_year"] == 2020


def test_it_is_labelled_hypothetical_and_never_a_personal_value():
    r = hereditary_panel_ex_ante(24, 100_000.0)
    assert r["finding"].startswith(HEREDITARY_PANEL_LABEL) and r["printed"].startswith(HEREDITARY_PANEL_LABEL)
    assert HEREDITARY_PANEL_LABEL == "Hypothetical, based on assumptions"
    assert "not this genome's value" in r["estimand"] and "never added to any total" in r["estimand"]
    assert r["assumption_based"] is True
    # a non-30 age says the per-person figures are the age-30 case; the verdict quotes the source's ICER at the person's age, printed
    # at a printed age, otherwise a straight line between the two printed ages around it (L4-02; it was the nearer age's, 20 here)
    assert "per-person results only for 30-year-olds" in r["printed"]
    assert "At 24, the source's ICER is about $70,640 per QALY" in r["age_verdict"]
    assert "between its $72,000 at 20 and $68,600 at 30" in r["age_verdict"]


@pytest.mark.parametrize("age", [None, "", "unknown", 19, 61, 75])
def test_outside_the_sources_ages_or_without_an_age_there_is_no_row(age):
    assert hereditary_panel_ex_ante(age, 100_000.0) is None


def test_the_page_heading_carries_the_owners_wording_and_the_illustrative_badge():
    src = (Path(__file__).resolve().parents[2] / "report" / "economic_opportunity.py").read_text()
    i = src.index("POPULATION TESTING STRATEGY:")
    assert "hypothetical, based on assumptions" in src[i:i + 300]


# ── THE AGE THE VALUE IS FOR, AND THE VERDICT AT THE PERSON'S AGE (HEOR-RWE review 2026-11-18, L4-02) ─────────────────────────
# The per-person value is the source's for a 30-year-old screened at every age, and it was printed unlabeled: from about 44 the
# source's own results put screening above the threshold, so the figure showed the opposite sign. It is labeled now, never withheld.
WTP = ep.value("wtp_per_qaly")


@pytest.mark.parametrize("age", [20, 30, 45, 50, 60])
def test_the_value_is_the_age_30_case_labeled_so_and_never_withheld(age):
    r = hereditary_panel_ex_ante(age, WTP)
    assert r["value_age"] == 30 and r["age"] == age
    assert r["nmb_per_patient_tested"] == pytest.approx(0.00495 * WTP - 339.0 * price_factor(2020), abs=0.01)
    assert r["age_verdict"].startswith("The value is for a 30-year-old screened.")
    assert r["dcost_price_year"] == ep.price_year()


@pytest.mark.parametrize("age,sign", [(20, 1), (30, 1), (40, 1), (43, 1), (44, -1), (45, -1), (50, -1), (60, -1)])
def test_the_verdict_at_the_persons_age_follows_the_sources_icers(age, sign):
    r = hereditary_panel_ex_ante(age, WTP)
    icer = r["icer_at_age"]
    assert r["sign_at_wtp"] == sign and (icer["usd"] <= WTP) == (sign > 0)
    assert icer["usd"] == pytest.approx(icer["source_usd"] * price_factor(2020), abs=0.01) and icer["source_price_year"] == 2020
    assert ("not cost-effective" in r["age_verdict"]) == (sign < 0)


def test_a_printed_age_uses_the_printed_icer_and_any_other_a_straight_line():
    for a, icer in HEREDITARY_PANEL_ICER.items():
        r = hereditary_panel_ex_ante(a, WTP)["icer_at_age"]
        assert r["basis"] == "printed" and r["source_usd"] == icer and r["printed_ages"] == [a]
    r = hereditary_panel_ex_ante(45, WTP)["icer_at_age"]
    assert r["basis"] == "interpolated" and r["printed_ages"] == [40, 50] and r["printed_icers"] == [89_400.0, 135_000.0]
    assert r["source_usd"] == pytest.approx((89_400 + 135_000) / 2)


def test_the_sources_own_age_limit_travels_with_the_verdict():
    r = hereditary_panel_ex_ante(45, WTP)
    assert r["max_age_at_100k"] == 43 and "only up to about age 43" in r["age_verdict"]
    assert r["source_threshold_usd"] == 100_000.0 and r["threshold_usd"] == pytest.approx(WTP, abs=0.01)


def test_the_payer_brief_labels_the_age_and_prints_the_verdict_from_the_payload():
    """A public fixture (cut 2026-10-22, before these fields) with its testing rows replaced by today's panel row at 45."""
    from report import economic_editions as ED
    from report.public_export import payload_from_json
    from tools import econ_parity
    fx = Path(__file__).resolve().parents[1] / "fixtures" / "presentation" / "NA12878.json.gz"
    with gzip.open(fx) as f:
        raw = json.load(f)
    raw["modeled_total"]["testing_strategy"] = [hereditary_panel_ex_ante(45, WTP)]
    raw.setdefault("metadata", {}).setdefault("willingness_to_pay", float(WTP))
    h = ED.render_payer_brief(payload_from_json(raw), "NA12878.vcf.gz")
    text = re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", " ", re.sub(r"<style.*?</style>", " ", h, flags=re.S))))
    assert "NMB per 30-year-old screened" in text and "at 45, not cost-effective by the source's own results" in text
    assert "Per 30-year-old screened:" in text and f"above the {ep.wtp_text()} threshold" in text and "2019 USD" not in text
    assert not econ_parity.purity(raw, h)["not_in_payload"]
