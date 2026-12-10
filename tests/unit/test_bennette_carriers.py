# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Bennette 2015 (Genet Med, PMID 25394171) Table 2: per carrier identified
at 45, sequencing excluded, 2013 USD, with Table 1's post-test counseling
and variant review ($250 + $95) charged. Every usable row is wired, the
negative ones too. Synthetic inputs only."""
from __future__ import annotations

import pytest

from econ import modeled_total as MT
from econ.parameters import params as _ep
from econ.parameters.currency import cpi_medical_care
from econ.value_of_information import _evidence_haircut

_CPI = cpi_medical_care()
F = _CPI[_ep.price_year()] / _CPI[2013]     # BLS medical care, 2013 -> the price year (2026, D-038)
WTP = _ep.value("wtp_per_qaly")             # the one threshold, in the price year's dollars


_CONDITION = {"MYBPC3": "Hypertrophic cardiomyopathy",
              "PKP2": "Arrhythmogenic right ventricular cardiomyopathy",
              "KCNQ1": "Long QT syndrome", "MLH1": "Lynch syndrome",
              "RYR1": "Malignant hyperthermia susceptibility"}


def _row(gene):
    # the cardiac rows must name their condition (audit round 2)
    return {"kind": "coi", "gene": gene, "label": f"{gene} pathogenic variant",
            "coi_key": "Pathogenic", "condition": _CONDITION.get(gene, gene),
            "econ_inert": True,
            "econ_status": "econ_needs_state_specific_pathway"}


@pytest.mark.parametrize("gene,key,cost,qaly,status", [
    # modeled since B1 (2026-09-27): the source population is family-
    # indicated testing, not an unselected incidental finding
    ("MLH1", "carrier_lynch_b45", 3_500.0, 0.95, MT.STATUS_MODELLED),
    # modeled since audit round 2: a tenfold mortality-input conflict
    ("RYR1", "carrier_mh_b45", -900.0, 0.09, MT.STATUS_MODELLED),
    ("MYBPC3", "carrier_hcm_b45", 65_500.0, 1.85, MT.STATUS_MODELLED),
    ("PKP2", "carrier_arvc_b45", 169_500.0, 0.55, MT.STATUS_MODELLED),
    ("KCNQ1", "carrier_lqt_b45", 91_900.0, 0.35, MT.STATUS_MODELLED),
])
def test_each_row_is_the_table_value_with_counselling_charged(gene, key, cost,
                                                              qaly, status):
    out, _exc, _routed, _ = MT.carrier_rows([_row(gene)], wtp=WTP,
                                            sex="male", age=45)
    (r,) = [x for x in out if x["decision"] == key]
    assert r["nmb"] == pytest.approx(qaly * WTP - (cost + 345.0) * F, abs=0.5)
    assert r["if_exposed_status"] == status


def test_a_negative_row_counts_where_it_is_evidence_supported_or_research():
    out = MT.build(disease_rows=[_row("KCNQ1")], fwe_rows=[], pgx_table={},
                   evidence_haircut=_evidence_haircut, wtp=100_000.0,
                   test_cost=599.0, sex="male", age=45)
    # release gate 2026-09-26: Bennette's long QT value assumes
    # family-ascertained penetrance, so it is context-conditional and counted
    # in neither total (it was -$73,145 in research)
    (d,) = [x for x in out["conditional"] if x["decision"] == "carrier_lqt_b45"]
    assert d["value_if_context"] < 0 and d["in_total"] is False
    assert out["research_value"] == 0.0 and out["evidence_supported_value"] == 0.0


def test_older_than_the_source_age_is_modelled_not_evidence():
    out = MT.build(disease_rows=[_row("MLH1")], fwe_rows=[], pgx_table={},
                   evidence_haircut=_evidence_haircut, wtp=100_000.0,
                   test_cost=599.0, sex="female", age=55)
    # Bennette's Lynch value is an alternative model of the strategy: its
    # penetrance is mainly from selected high-risk populations (the source's
    # caveat, review round 2 2026-09-28). F6 (2026-10-23) made the engine's own
    # age-conditional model the decision row at the person's age. Decision D-045
    # (2026-11-19) retiered the marginal-cost fraction that model rests on to
    # `assumption`, so it is DEFAULT / ASSUMPTION and the status-first ranking
    # selects the population-screening model (age 30): decision row
    # carrier_lynch_mlh1_female (RECOMPUTED) -> carrier_lynch, applied past its
    # source age with that caveat and modeled, not evidence; the engine model is
    # the alternative
    assert any(c["decision"] == "carrier_lynch_b45" for c in out["alternatives"])
    assert not any(c["decision"] == "carrier_lynch_b45" for c in out["conditional"])
    (d,) = [x for x in out["decisions"] if x["decision"] == "carrier_lynch"]
    assert d["status"] == MT.STATUS_MODELLED and d["age_basis"]["class"] == "TRANSFERRED"
    assert "age at identification" in {i["name"] for i in d["inputs"]}
    (g,) = [x for x in out["alternatives"] if x["decision"] == "carrier_lynch_mlh1_female"]
    assert g["status"] == MT.STATUS_DEFAULT and g["model_basis"] == "HYPOTHETICAL"     # D-045: was EXPECTED / MODELED, the decision row
    assert out["evidence_supported_value"] == 0.0


def test_fh_is_not_wired_from_bennette():
    assert not any(c.key.startswith("carrier_fh_b") for c in MT.CARRIER_VALUES)
