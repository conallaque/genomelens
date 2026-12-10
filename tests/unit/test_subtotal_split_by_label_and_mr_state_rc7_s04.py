# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A subtotal of mixed labels shows its split, and a Mendelian-randomization row with a calculated figure is not "model not implemented"
(RC7 S-04, 2026-12-04; coordinator ruling on the b63 hold). Synthetic inputs only; no run touches any person's data.
"""
from __future__ import annotations

import re

from core import provenance_labels as _pl
from econ.qualification.monetization_state import State, classify_exclusion
from econ.totals import modeled_total as MT
from report.calculated_total import CalculatedBeside, _rider


def _lookup(entries):
    lookup = CalculatedBeside({}, {})
    lookup.entries = entries
    return lookup


def _plain(html: str) -> str:
    return " ".join(re.sub(r"<[^>]+>", " ", html).split())


def test_a_subtotal_of_two_labels_shows_each_labels_share():
    entries = [
        {"finding": "Row A", "gene": "", "state": "population_average", "projected_value": 1000.0, "shown_values": None},
        {"finding": "Row B", "gene": "", "state": "no_model_yet", "projected_value": None,
         "shown_values": [{"label": _pl.ESTIMATED, "value_usd": 500.0, "text": "x", "basis": "y"}]},
        {"finding": "Row C", "gene": "", "state": "no_model_yet", "projected_value": None,
         "shown_values": [{"label": _pl.ESTIMATED, "value_usd": 250.0, "text": "x", "basis": "y"}]}]
    out = _rider(_lookup(entries), ["Row A", "Row B", "Row C"])
    text = _plain(out)
    assert "$1,750 over 3 of 3 rows" in text                                 # the whole, as before
    assert "split by label:" in text
    assert "$750 over 2 rows" in text and "$1,000 over 1 row" in text        # each label's own share
    assert out.count(_pl.ESTIMATED) >= 2 and out.count(_pl.CALCULATED_FROM_PUBLISHED) >= 1
    assert "in no total" in text


def test_a_subtotal_of_one_label_prints_as_before_with_no_split():
    entries = [{"finding": "Row A", "gene": "", "state": "population_average", "projected_value": 1000.0, "shown_values": None},
               {"finding": "Row B", "gene": "", "state": "population_average", "projected_value": 20.0, "shown_values": None}]
    text = _plain(_rider(_lookup(entries), ["Row A", "Row B"]))
    assert "$1,020 over 2 of 2 rows" in text and "split by label" not in text


def test_a_mendelian_randomization_row_is_evidence_insufficient_not_a_missing_model():
    from econ.totals.health_economics import _MR_NOT_VALUED, _mr_findings
    mr = {"findings": [{"status": "ok", "exposure": "BMI", "outcome": "Coronary Artery Disease", "outcome_relative_risk": 1.14, "exposure_z": 1.0,
                        "exposure_percentile": 70, "n_used": 20, "explanation": "e", "reference": "ref", "mr_beta": 0.13, "mr_unit": "per SD",
                        "outcome_shift_log_or": 0.14}]}
    rows = _mr_findings(mr)
    assert rows and all(r.get("not_valued_reason") == _MR_NOT_VALUED for r in rows)
    row = {"kind": "coi", "label": rows[0]["finding"], "econ_inert": True, "coi_key": "CAD", "refusal_reason": rows[0]["not_valued_reason"],
           "gene": "", "condition": "coronary artery disease"}
    _inc, excluded = MT.classify_disease_rows([row])
    assert len(excluded) == 1 and excluded[0]["reason"] == MT.EXCL_MR_NO_INTERVENTION_EFFECT
    assert classify_exclusion(excluded[0]) is State.EVIDENCE_INSUFFICIENT
    assert excluded[0]["reason"] != MT.EXCL_NO_MODEL


def test_a_row_with_no_other_refusal_still_reads_no_disease_model():
    row = {"kind": "coi", "label": "Unanchored priced row", "econ_inert": True, "coi_key": "CAD", "refusal_reason": "", "gene": "", "condition": "x"}
    _inc, excluded = MT.classify_disease_rows([row])
    assert excluded and excluded[0]["reason"] == MT.EXCL_NO_MODEL
