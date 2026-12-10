# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (ledger E-721, E-722): four HLA tags carry their measured performance, by ancestry, beside the call; the drug-related rows are untouched (2026-12-04).

DRB1*15:01's tag finds 9% of East Asian and 8% of South Asian carriers; B*27's positives are mostly not carriers (positive predictive value 18%); B*51's tag finds 1 of 6 African carriers; DQB1*06:02's tag, after the allele fix,
still marks some non-carriers, most in South Asian ancestry. The figures are a measurement against the 1000 Genomes HLA types (computed from exomes, not laboratory-typed), read from `data/hla_tag_performance.json`
(`tools/builders/build_hla_tag_performance.py`); this file checks the data, the rows, the printed words, and that no drug-related tag definition changed. Synthetic inputs and the committed measurement only.
"""
from __future__ import annotations

import hashlib
import json
import re
from pathlib import Path

import pandas as pd
import pytest

import pgx.hla as ph
from report.pages.wellness import build_hla_html

DATA = json.loads((Path(__file__).resolve().parents[2] / "data" / "hla_tag_performance.json").read_text())
FOUR = ("HLA-DQB1*06:02", "HLA-DRB1*15:01", "HLA-B*27", "HLA-B*51")
#: sha1 of each drug-related tag definition as it stood before this change (main 1e3cc276): it must not move
DRUG_ROWS = {"HLA-B*57:01": "160ae97f6330d7841514f30426a19dda75e8ffac", "HLA-B*58:01": "0cf3abf9de9a8d0e77fa033159bdcaf3247c302f",
             "HLA-A*31:01": "af100c6176e308cf0452e6311e5daa00e9d712ec", "HLA-B*15:02": "fba36ecc3c6d59e5c5f2c2a804caa03496b67323"}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_measurement_covers_exactly_the_four_alleles_and_its_arithmetic_is_consistent():
    assert tuple(sorted(DATA["alleles"])) == tuple(sorted(FOUR)) and DATA["people_scored"] > 800 and "not laboratory-typed" in DATA["truth"]
    for allele, v in DATA["alleles"].items():
        for group, r in v["by_ancestry"].items():
            if r["tp"] + r["fn"]:
                assert r["sensitivity"] == pytest.approx(r["tp"] / (r["tp"] + r["fn"]), abs=1e-4), (allele, group)
            if r["tp"] + r["fp"]:
                assert r["ppv"] == pytest.approx(r["tp"] / (r["tp"] + r["fp"]), abs=1e-4), (allele, group)


def test_the_measured_failures_are_in_the_data_the_labels_print():
    d = DATA["alleles"]
    assert d["HLA-DRB1*15:01"]["by_ancestry"]["EAS"]["sensitivity"] < 0.15 and d["HLA-DRB1*15:01"]["by_ancestry"]["SAS"]["sensitivity"] < 0.15
    assert d["HLA-B*27"]["by_ancestry"]["ALL"]["ppv"] < 0.25
    assert d["HLA-B*51"]["by_ancestry"]["AFR"]["sensitivity"] < 0.25
    q = d["HLA-DQB1*06:02"]["by_ancestry"]
    assert q["ALL"]["sensitivity"] > 0.9 and q["ALL"]["ppv"] > 0.6, "the allele fix: the old tag had a positive predictive value of 13%"


def test_the_four_rows_carry_the_performance_and_the_drug_rows_do_not():
    res = ph.analyze_hla(pd.DataFrame({"genotype": []}, index=pd.Index([], name="rsid")))
    rows = {r["allele"]: r for r in next(v for v in res.values() if isinstance(v, list) and v and isinstance(v[0], dict) and "allele" in v[0])}
    for a in FOUR:
        assert rows[a]["performance"]["by_ancestry"]["ALL"] and rows[a]["performance"]["label"]
    for a in DRUG_ROWS:
        assert "performance" not in rows[a], a


def test_no_drug_related_tag_definition_changed():
    now = {a["allele"]: hashlib.sha1(json.dumps(a, sort_keys=True, default=str).encode()).hexdigest() for a in ph.HLA_TAGS if a["allele"] in DRUG_ROWS}
    assert now == DRUG_ROWS


def _page(allele: str, ancestry=None) -> str:
    row = {"allele": allele, "status": "negative", "confidence": "moderate", "frequency": "x", "called_tags": [], "clinical": [], "performance": ph.tag_performance(allele)}
    return _text(build_hla_html({"alleles": [row], "n_alleles_called": 1, "n_alleles_tested": 1, "n_carrier_alleles": 0}, ancestry))


def test_the_drb1_label_says_where_the_tag_is_validated_and_what_a_negative_does_not_rule_out():
    t = _page("HLA-DRB1*15:01")
    assert "Tag validated in European ancestry; a negative does not rule out carriage in East or South Asian ancestry." in t
    assert "East Asian 9% (3 of 32)" in t and "South Asian 8% (3 of 37)" in t and "European 100%" in t


def test_an_ancestry_call_puts_that_ancestrys_figure_first_and_a_suppressed_call_does_not():
    assert "For your ancestry (East Asian) the tag found 9% (3 of 32) of carriers." in _page("HLA-DRB1*15:01", {"primary_population": "EAS"})
    assert "For your ancestry" not in _page("HLA-DRB1*15:01", {"primary_population": "EAS", "ancestry_call_suppressed": True})
    assert "For your ancestry" not in _page("HLA-DRB1*15:01", {"primary_population": "EAS", "ambiguous": True})
    assert "For your ancestry" not in _page("HLA-DRB1*15:01", None)


@pytest.mark.parametrize("allele, words", [("HLA-B*27", "Most positive calls are not B*27 carriers"), ("HLA-B*51", "does not rule out carriage in African ancestry"),
                                           ("HLA-DQB1*06:02", "A positive is a screen, not a typing")])
def test_the_other_three_tags_say_what_they_are_good_for_with_their_numbers(allele, words):
    t = _page(allele)
    assert words in t and "carriers found, by ancestry" in t and "Of the people it called positive" in t and "from exomes, not laboratory-typed" in t
