# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Row-level uncertainty from source-printed ranges (econ/modeled_uncertainty.py).
Synthetic rows only."""
from __future__ import annotations

import pytest

from econ import modeled_total as MT
from econ import modeled_uncertainty as MU
from econ.parameters import params as ep

_LYNCH = {"kind": "coi", "gene": "MLH1", "label": "MLH1 pathogenic",
          "coi_key": "Colorectal", "condition": "Colorectal",
          "econ_inert": False, "clinical_state": ""}


def _b(age=40):
    return MT.build(disease_rows=[_LYNCH], fwe_rows=[], pgx_table={},
                    evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                    alt_wtp=None, sex="female", age=age)


def test_it_is_deterministic():
    assert _b()["uncertainty"] == _b()["uncertainty"]


#: Decision D-045 (2026-11-19) retiered the marginal-cost fraction to `assumption`. The engine's own Lynch model rests on it, so for an
#: MLH1 or MSH2 carrier it is DEFAULT / ASSUMPTION, ranks below Guzauskas's age-30 row and is an alternative, with no sampled interval of
#: its own. It stays the primary decision for MSH6 and PMS2 (no published model of identification exists for them), so the engine row the
#: tests below sample is an MSH6 woman's: carrier_lynch_mlh1_female -> carrier_lynch_msh6_female.
_LYNCH_ENGINE = dict(_LYNCH, gene="MSH6", label="MSH6 pathogenic")


def _engine_row(age=40):
    """The engine's own Lynch model (hypothetical; the primary decision for an MSH6 or PMS2 carrier at every age) as a row, with the
    uncertainty the engine samples for it: the printed hazard-ratio ends and the registered cost intervals."""
    out = MT.build(disease_rows=[_LYNCH_ENGINE], fwe_rows=[], pgx_table={},
                   evidence_haircut=lambda c: 1.0, wtp=1e5, test_cost=599.0,
                   alt_wtp=None, sex="female", age=age)
    row = next(d for d in out["decisions"] if d["decision"] == "carrier_lynch_msh6_female")
    return out, row, out["uncertainty"]


def test_the_interval_brackets_the_point_and_uses_the_printed_ends():
    out, row, u = _engine_row()
    # the engine's own model at 40 is a primary decision recomputed at the person's age (research tier), so the interval is the
    # research pool's and the evidence pool is empty
    rv = out["research_value"]
    assert u["research"]["p05"] < rv < u["research"]["p95"]
    assert u["evidence"]["p05"] == u["evidence"]["p95"] == 0
    r = u["rows"]["carrier_lynch_msh6_female"]
    assert r["p05"] < r["point"] < r["p95"]        # sampled from the ends the sources print
    assert r["p05"] > 0 and not u["unranged_rows"]
    # D-045: an MLH1 woman at 40 (this helper's subject before) samples the selected age-30 row; her engine model is an alternative
    mlh1 = _b()["uncertainty"]["rows"]
    assert "carrier_lynch" in mlh1 and "carrier_lynch_mlh1_female" not in mlh1


def test_the_published_row_at_its_own_age_has_its_registered_range():
    out = _b(age=30)
    (d,) = [x for x in out["decisions"] if x["decision_key"] == "colorectal_surveillance"]
    assert d["decision"] == "carrier_lynch" and d["model_basis"] == "PUBLISHED"
    r = out["uncertainty"]["rows"]["carrier_lynch"]
    assert r["p05"] < r["point"] < r["p95"] and r["p05"] > 0           # Guzauskas's registered range


def test_the_engine_models_interval_is_sampled_from_printed_ends_and_names_what_is_held():
    r = _engine_row()[2]["rows"]["carrier_lynch_msh6_female"]       # D-045: was carrier_lynch_mlh1_female (see _LYNCH_ENGINE)
    assert r["sampled"] == ["surveillance hazard ratio", "cost of illness per colorectal cancer", "marginal cost fraction"]
    assert any("baseline colorectal-cancer risk" in h for h in r["held"]) and any("case fatality" in h for h in r["held"])
    # the hazard ratio runs between Jarvinen's 0.387 and Kang's reduced-effect fit (Table S12); MLH1 is yearly: 0.702 - 0.1
    from econ import lynch_surveillance as ls
    assert ls.hazard_ratio_range("MLH1", 1) == (0.387, 0.487, 0.602)
    assert ls.hazard_ratio_range("PMS2", 3)[2] == 0.775


def test_the_acceptability_curve_rises_with_willingness_to_pay_and_the_tornado_is_sorted():
    r = _engine_row()[2]["rows"]["carrier_lynch_msh6_female"]       # D-045: was carrier_lynch_mlh1_female (see _LYNCH_ENGINE)
    ps = [p for _, p in r["ceac"]]
    # 2026 dollars (D-038): the grid is 0 to 2x the registered threshold in tenths of it (0, 11,889.14, ..., 237,782.72), not
    # the fixed 0 to 200,000 in steps of 10,000
    wtp = float(ep.value("wtp_per_qaly"))
    assert [w for w, _ in r["ceac"]] == [round(wtp * k / 10, 2) for k in range(21)]
    assert ps == sorted(ps) and ps[0] == 0.0 and ps[-1] == 1.0
    sw = [t["swing"] for t in r["tornado"]]
    assert sw == sorted(sw, reverse=True) and len(sw) == 3
    assert all(t["nmb_at_low"] != t["nmb_at_high"] and "Gallagher" not in t["source"] for t in r["tornado"])


def test_the_point_of_the_engine_model_is_its_own_value():
    from econ import modeled_uncertainty as mu
    _, row, _u = _engine_row()
    sp = mu._lynch_spec(row, 40)
    assert mu._lynch_nmb(sp, 1e5)[0] == pytest.approx(row["nmb"], abs=0.01)


def test_a_row_without_a_printed_range_is_held_at_its_point_and_listed():
    rows = [{"decision": "no_such_row", "label": "unranged", "nmb": 100.0,
             "status": MT.STATUS_DERIVED, "inputs": []}]
    u = MU.summarize(rows, wtp=1e5, evidence=MT.EVIDENCE_SUPPORTED,
                     research=MT.RESEARCH, n=50)
    assert u["evidence"]["p05"] == u["evidence"]["p95"] == 100.0
    assert u["unranged_rows"] == ["unranged"]


def test_research_rows_never_enter_the_evidence_interval():
    out = _b(age=55)            # Lynch at 55 is research (age extension)
    u = out["uncertainty"]
    assert out["evidence_supported_value"] == 0.0
    assert u["evidence"]["p05"] == u["evidence"]["p95"] == 0.0
    assert u["research"]["p95"] > 0
