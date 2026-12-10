# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The economics fallbacks that Phase 7 kept broad now say why they fell back.

Phase 7 (2026-11-15) narrowed or logged every silent catch-all handler. Four in the economics package stayed broad,
because what they guard is large (the engine's target pooling, the registry repricing with its price index and three
calculators, the personal-economics run behind a validation check), and were made to log the failure instead. Each
test forces the failure and checks both halves: the documented fallback still happens, and the run log names it.
Synthetic inputs only.
"""
from __future__ import annotations

import logging

import pandas as pd
import pytest

from econ.audit import report_checks as rc
from econ.methods import engine
from econ.parameters import params
from econ.totals import health_economics as he


def _engine_fails(*_args, **_kwargs):
    raise RuntimeError("engine unavailable")


def _items():
    return [{"finding": "CYP2C19 intermediate metabolizer", "category": "pgx", "net": 120.0, "qaly": 0.01},
            {"finding": "CYP2C19 clopidogrel guidance", "category": "pgx", "net": 80.0, "qaly": 0.0}]


def test_personal_pooling_failure_sums_the_lines_and_logs_it(monkeypatch, caplog):
    monkeypatch.setattr(engine, "deduplicate_by_target", _engine_fails)
    items = _items()
    with caplog.at_level(logging.WARNING):
        out, pooled, applied = he._pool_personal_items(items)
    assert out == _items() and pooled == [] and applied is False
    assert "pooling correlated targets on the personal sheet failed (RuntimeError: engine unavailable)" in caplog.text


def test_personal_pooling_reports_that_it_ran(caplog):
    with caplog.at_level(logging.WARNING):
        _out, _pooled, applied = he._pool_personal_items(_items())
    assert applied is True
    assert "pooling correlated targets" not in caplog.text


def test_cohort_pooling_failure_is_flagged_and_logged(monkeypatch, caplog):
    profile = {"pgx_summary": {"CYP2C19": {"phenotype": "Intermediate Metabolizer (IM)"},
                               "TPMT": {"phenotype": "Intermediate Metabolizer (IM)"}},
               "prs_summary": {"Coronary Artery Disease": {"tier": "Elevated", "percentile": 90}}}
    res = he.analyze_health_economics(profile, pd.DataFrame())
    monkeypatch.setattr(engine, "deduplicate_by_target", _engine_fails)
    with caplog.at_level(logging.WARNING):
        _items_out, correction = he._corrected_cohort_items(res)
    assert correction["pooling_applied"] is False
    assert "pooling correlated targets failed (RuntimeError: engine unavailable)" in caplog.text


def test_an_unreadable_registry_leaves_the_row_curated_and_logs_it(monkeypatch, caplog):
    key = next(iter(engine.COI_KEY_TO_PARAM))

    def unreadable(*_args, **_kwargs):
        raise OSError("parameter registry missing")

    monkeypatch.setattr(params, "value", unreadable)
    row = {"finding": "synthetic row", "outcome_value": 900.0, "qaly_gain": 0.2, "intervention_cost": 150.0}
    before = dict(row)
    with caplog.at_level(logging.WARNING):
        he._reprice_from_registry(row, key)
    assert row.pop("registry_basis") == "curated"
    assert row == before, "a failed repricing must leave the curated values as they were"
    assert f"repricing {key!r} from the registry failed (OSError: parameter registry missing)" in caplog.text


def test_a_failed_cash_identity_check_is_reported_as_not_run(monkeypatch, caplog):
    def broken(*_args, **_kwargs):
        raise RuntimeError("personal economics unavailable")

    monkeypatch.setattr(he, "analyze_personal_economics", broken)
    with caplog.at_level(logging.WARNING):
        checks = dict(rc.validation_checks())
    assert checks["Cash perspective identities"] == rc.NOT_RUN
    assert "the cash-perspective identity check failed (RuntimeError: personal economics unavailable)" in caplog.text


@pytest.mark.parametrize("name", ["Cash reported from both perspectives", "Full-program cash = downstream − testing cost"])
def test_the_cash_identity_checks_run_when_the_economics_run(name):
    assert name in dict(rc.validation_checks())


def test_a_calculator_failing_midway_leaves_the_row_untouched_but_for_its_label(monkeypatch, caplog):
    key = next(iter(engine.COI_KEY_TO_PARAM))

    def broken_npv(*_args, **_kwargs):
        raise ArithmeticError("npv unavailable")

    monkeypatch.setattr(he, "calculate_npv", broken_npv)
    row = {"finding": "synthetic row", "outcome_value": 900.0, "qaly_gain": 0.2, "intervention_cost": 150.0}
    before = dict(row)
    with caplog.at_level(logging.WARNING):
        he._reprice_from_registry(row, key)
    assert row.pop("registry_basis") == "curated"
    assert row == before, "a failure after the registry values were computed must not leave any of them on the row"
    assert f"repricing {key!r} from the registry failed (ArithmeticError: npv unavailable)" in caplog.text
