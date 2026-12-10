# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Final audit cohort (1000 Genomes HG01378): a sequence-model "predicted-pathogenic PMS2" row was refused the ten-year pool with the reason
"priced per carrier identified", which is false for an unconfirmed prediction, and the monetization ledger left it UNCLASSIFIED."""
from econ import monetization_state as M
from econ import pool_inputs as P


def _prepare(row):
    kept, excluded, _ = P.prepare([row], sex="female", age=45.0, horizon=10)[:3]
    return excluded


def test_a_predicted_lynch_variant_is_not_assessable_not_counted_elsewhere():
    row = {"kind": "coi", "label": "predicted-pathogenic PMS2 (7:5977638)", "gene": "PMS2", "coi_key": "lynch",
           "pathogenicity_basis": "predicted", "p_event": 0.1}
    [e] = _prepare(row)
    assert e["reason"].startswith("predicted pathogenic") and M.classify_exclusion(e) is M.State.NOT_ASSESSABLE


def test_a_confirmed_lynch_carrier_is_counted_by_its_per_carrier_value():
    [e] = _prepare({"kind": "coi", "label": "PMS2 pathogenic", "gene": "PMS2", "coi_key": "lynch", "p_event": 0.1})
    assert e["reason"].startswith("priced per carrier identified") and M.classify_exclusion(e) is M.State.COUNTED_ELSEWHERE
