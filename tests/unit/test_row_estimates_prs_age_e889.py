# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A top-decile polygenic finding the engine leaves unpriced for age carries the model's own value at the nearer reference age, labeled and flagged (E-889). SYNTHETIC ROWS ONLY."""
from __future__ import annotations

from core import provenance_labels as pl
from econ.totals import modeled_total as M
from econ.totals import projected_value as pv
from econ.totals import row_estimates as re_

WTP = 118_891.36
ROW = {"finding": "Elevated type-2-diabetes polygenic risk", "category": "Polygenic Risk", "condition": "Type 2 Diabetes", "prs_percentile": 96.0, "kind": "prs", "gene": ""}


def _kinds(row, age):
    return [e["kind"] for e in re_.build(pgx_unresolved=[], wtp=WTP, rows=[row], age=age)]


def test_the_estimate_is_the_engines_own_reference_value_at_the_nearer_age():
    (e,) = re_.build(pgx_unresolved=[], wtp=WTP, rows=[ROW], age=24.0)
    pe = M.POLYGENIC_EXPECTED["t2d_prs"]
    assert e["kind"] == "prs_nearest_age" and e["value_usd"] == pe.value_age40 and e["near_age"] == 40.0 and e["label"] == pl.ESTIMATED
    assert "PMID 36186460" in e["basis"] and "16 years from 40" in e["basis"] and "Not in any total" in e["basis"] and "extrapolat" in e["flag"]
    (old,) = re_.build(pgx_unresolved=[], wtp=WTP, rows=[ROW], age=70.0)
    assert old["near_age"] == 55.0 and old["value_usd"] == pe.value_age55


def test_only_a_top_decile_finding_the_engine_skipped_for_age_gets_one():
    assert _kinds(ROW, 45.0) == []                                   # inside the window: priced by the decision itself
    assert _kinds({**ROW, "prs_percentile": 60.0}, 24.0) == []       # below the top decile: the stated trigger is not met
    assert _kinds(ROW, None) == []                                   # no age: the engine prices it at the lower value
    assert _kinds({**ROW, "finding": "Elevated height polygenic score", "condition": "Height"}, 24.0) == []


def test_it_replaces_the_curated_placeholder_as_the_rows_one_figure_and_is_never_summed():
    est = re_.build(pgx_unresolved=[], wtp=WTP, rows=[ROW], age=24.0)
    e = pv.entry_for({**ROW, "not_valued_reason": "x"}, {"row_estimates": est, "decisions": [], "testing_strategy": []})
    assert e["state"] == pv.PERSON_ESTIMATE and e["projected_value"] == est[0]["value_usd"]
    from report import calculated_total as ct
    assert "person_estimate" not in ct._SUMMED
    other = pv.entry_for({**ROW, "finding": "Elevated asthma polygenic risk", "condition": "Asthma", "not_valued_reason": "x"}, {"row_estimates": est, "decisions": [], "testing_strategy": []})
    assert other["state"] != pv.PERSON_ESTIMATE
