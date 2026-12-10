# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-102 (2026-11-25): the row-level price-year scan finds a row that names a past year's dollars and carries no restatement of that year.

The scan exists because a ratio screen over the rows the audit's broad bands explain missed the CAD in-band row; each row's own inputs are what say which year its cost is in. Synthetic payloads only.
"""
from __future__ import annotations

import json

import pytest

from tools.audit import price_year_scan as S


def _row(*names, **extra):
    return {"decision": "d1", "inputs": [{"name": n, "value": 1.0} for n in names], **extra}


RESTATED = "medical-care price index 2019 to 2026"


def test_a_row_that_names_2019_dollars_and_does_not_restate_them_is_found():
    got = S.scan_payload({"modeled_total": {"decisions": [_row("cost saved per in-band adult, 2019 USD")]}})
    assert got == [("modeled_total.decisions[0]", "d1", 2019)]


def test_a_row_that_restates_the_year_is_not_found():
    assert S.scan_payload({"decisions": [_row("cost saved per in-band adult, 2019 USD", RESTATED)]}) == []


def test_a_restatement_of_another_year_does_not_excuse_it():
    assert S.scan_payload([_row("cost, 2019 USD", "medical-care price index 2018 to 2026")]) == [("[0]", "d1", 2019)]


def test_a_row_naming_the_price_year_or_no_year_is_not_found():
    assert S.scan_payload([_row("cost, 2026 USD"), _row("cost per tested patient"), _row("cost, EUR")]) == []


@pytest.mark.parametrize("name", ["cost, 2019 US$", "cost, 2019 dollars", "cost (2019 USD)"])
def test_the_spellings_of_a_year_s_dollars_are_all_read(name):
    assert S.scan_payload([_row(name)]) == [("[0]", "d1", 2019)]


def test_two_years_in_one_row_are_both_required():
    row = _row("cost, 2019 USD", "second cost, 2016 USD", RESTATED)
    assert S.scan_payload([row]) == [("[0]", "d1", 2016)]


def test_the_price_year_is_a_parameter():
    assert S.scan_payload([_row("cost, 2026 USD")], price_year=2030) == [("[0]", "d1", 2026)]


def test_the_command_line_scans_a_run_root_and_exits_one_while_a_row_is_found(tmp_path, capsys):
    for sample, rows in {"a/s1": [_row("cost, 2019 USD")], "b/s2": [_row("cost, 2019 USD", RESTATED)]}.items():
        d = tmp_path / sample
        d.mkdir(parents=True)
        (d / "economics-payload.json").write_text(json.dumps({"modeled_total": {"decisions": rows}}), encoding="utf-8")
    assert S.main([str(tmp_path)]) == 1
    out = capsys.readouterr().out
    assert "2 payloads; 1 (row, year) groups" in out and "a/s1" not in out and "d1" in out
    (tmp_path / "a" / "s1" / "economics-payload.json").write_text(json.dumps({"decisions": [_row("cost, 2019 USD", RESTATED)]}), encoding="utf-8")
    assert S.main([str(tmp_path)]) == 0


def test_the_shipped_payload_shape_of_the_cad_row_is_what_the_scan_reads():
    """The CAD in-band row as the engine emits it carries both the dated input and, since E-102, its restatement."""
    from econ.totals import modeled_total as MT
    labs = {"ldl": 120.0, "hdl": 50.0, "total_cholesterol": 200.0, "systolic_bp": 125.0, "hba1c": 5.4, "fasting_glucose": 90.0, "smoker": False, "bp_treated": False, "race": "white"}
    dec, exc, cond = [], [], []
    MT._prs_decisions([{"kind": "prs", "condition": "Coronary Artery Disease", "finding": "CAD PRS high", "prs_percentile": 91.0}], dec, exc, cond,
                      labs=labs, age=55, sex="male", current=(), wtp=118891.36)
    assert any("2019 USD" in i["name"] for i in dec[0]["inputs"])
    assert S.scan_payload({"modeled_total": {"decisions": dec}}) == []
    unrestated = [dict(dec[0], inputs=[i for i in dec[0]["inputs"] if not i["name"].startswith("medical-care price index")])]
    assert S.scan_payload({"modeled_total": {"decisions": unrestated}}) == [("modeled_total.decisions[0]", "prs_cad_statin", 2019)]


def test_the_same_row_naming_two_different_years_in_two_genomes_is_two_groups(tmp_path):
    for sample, year in {"a/s1": 2019, "b/s2": 2016}.items():
        d = tmp_path / sample
        d.mkdir(parents=True)
        (d / "economics-payload.json").write_text(json.dumps({"decisions": [_row(f"cost, {year} USD")]}), encoding="utf-8")
    groups = S.scan_files([str(tmp_path / "a/s1/economics-payload.json"), str(tmp_path / "b/s2/economics-payload.json")])
    assert sorted(y for _p, _l, y in groups) == [2016, 2019] and all(len(v) == 1 for v in groups.values())
