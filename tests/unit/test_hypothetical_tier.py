# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The project's hypothetical category (2026-10-21): refused findings shown with what they could be worth on their assumptions,
labeled, with the reason, and never in a total."""
from __future__ import annotations

from report.payload import hypothetical_rows_from
from econ.value_of_information import HYPOTHETICAL_LABEL, hypothetical_terms


def _row(**kw):
    base = {"finding": "COMT worrier", "category": "Neurochemistry", "outcome_value": 0, "curated_outcome_value": 15000,
            "curated_qaly_gain": 0.3, "intervention_cost": 200, "prevalence": 0.25, "registry_basis": "source-genre-mismatch",
            "src": "SOURCE-GENRE MISMATCH. no clinical outcome", "clinical_benefit": "COMT-guided SSRI selection",
            "not_valued_reason": "a guideline: care does not change"}
    base.update(kw)
    return base


def test_a_refused_curated_row_keeps_its_figure_assumptions_source_and_reason():
    [h] = hypothetical_rows_from({"findings_with_economics": [_row()]})
    assert h["label"] == HYPOTHETICAL_LABEL == "Hypothetical, based on assumptions"
    assert h["value"] == 15000 and h["qaly"] == 0.3 and "SOURCE-GENRE" in h["source"]
    assert {"name": "cost of acting (USD)", "value": 200} in h["assumptions"]
    assert h["why_not_counted"] == "a guideline: care does not change"


def test_counted_rows_double_counts_and_rows_without_a_figure_are_left_out():
    rows = [_row(outcome_value=4000),                                    # still counted: not hypothetical
            _row(not_valued_reason="already priced elsewhere; counting it would value it twice"),
            _row(curated_outcome_value=None), _row(curated_outcome_value=0)]
    assert hypothetical_rows_from({"findings_with_economics": rows}) == []


def test_the_model_route_needs_a_refused_row_with_some_effect():
    f = {"econ_inert": True, "kind": "coi", "coi_key": "CAD", "p_event": 0.2, "rrr": 0.3, "qaly": 0.5, "intervention": 500,
         "horizon": 10, "label": "x", "confidence": "moderate", "refusal_reason": "unsourced effect"}
    h = hypothetical_terms(f, 100_000.0, 0.03)
    assert h is not None and h["dqaly"] > 0 and h["label"] == HYPOTHETICAL_LABEL
    assert hypothetical_terms({**f, "econ_inert": False}, 100_000.0, 0.03) is None       # a counted row is not hypothetical
    assert hypothetical_terms({**f, "qaly": 0.0, "haircut": 0.0}, 100_000.0, 0.03) is None   # no effect: nothing to show
