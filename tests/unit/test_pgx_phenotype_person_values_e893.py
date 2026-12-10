# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-893 (project: person-level values, estimate-don't-refuse): the actionable PGx phenotypes that had no economic anchor now carry a calculated, cited, flagged,
confidence-labeled value beside the row, in no total. SYNTHETIC: parameters come from the program's own decision table; nothing here reads a genome."""
from __future__ import annotations

import pytest

from core import provenance_labels as pl
from econ.totals import row_estimates as RE
from econ.totals.health_economics import PGX_ECONOMICS as P

ROWS = {
    "SLCO1B1 Decreased Function (simvastatin)": "slco1b1_simvastatin_decreased",
    "SLCO1B1 Poor Function (simvastatin)": "slco1b1_simvastatin_poor",
    "SLCO1B1 Increased Function (simvastatin)": "slco1b1_simvastatin_increased",
    "TPMT Intermediate Metabolizer (IM) (thiopurines (azathioprine / 6-MP))": "tpmt_thiopurine_im",
    "TPMT Poor Metabolizer (PM) (thiopurines (azathioprine / 6-MP))": "tpmt_thiopurine_pm",
    "UGT1A1 Poor Metabolizer (PM) (irinotecan)": "ugt1a1_irinotecan_pm",
}


def _row(finding: str) -> dict:
    return {"gene": finding.split()[0], "finding": finding, "label": "", "drug": ""}


def _shown(finding: str) -> list:
    rows = [_row(f) for f in ROWS]
    return RE.shown_for(_row(finding), RE.build(pgx_unresolved=[], wtp=118_891.36, rows=rows), 118_891.36)


@pytest.mark.parametrize("finding,kind", sorted(ROWS.items()))
def test_each_row_gets_exactly_its_own_labeled_flagged_value(finding, kind):
    got = [s for s in _shown(finding) if s.get("estimate") == kind]
    assert len(got) == 1 and len([s for s in _shown(finding)]) == 1, (finding, [s.get("estimate") for s in _shown(finding)])
    s = got[0]
    assert s["label"] in (pl.ESTIMATED, pl.CALCULATED_FROM_PUBLISHED) and s["flag"] and "Not in any total" in s["basis"] and "PMID" in s["basis"]
    assert "Low confidence" in s["text"]


def test_the_single_gene_warfarin_rows_get_no_second_figure_from_this_table():
    """CYP2C9 and VKORC1 warfarin rows carry the one joint warfarin value (E-885, one verdict per finding); this table adds none beside it."""
    for f in ("CYP2C9 Intermediate Metabolizer (IM) (warfarin)", "VKORC1 High Warfarin Sensitivity (warfarin)"):
        assert not [s for s in _shown(f) if s.get("estimate") in set(ROWS.values())], f


def test_simvastatin_values_use_the_papers_printed_risks_and_state_the_dose_and_follow_up():
    d, p = RE.slco1b1_estimate("decreased"), RE.slco1b1_estimate("poor")
    assert 0 < d["value_usd"] < p["value_usd"]
    t = P["SLCO1B1"]
    assert d["value_usd"] == round(0.03 * t["rrr"] * t["adr_cost"], 2) and p["value_usd"] == round(0.18 * t["rrr"] * t["adr_cost"], 2)
    for e, pct in ((d, "3%"), (p, "18%")):
        assert "80 mg" in e["text"] and "five years" in e["text"] and pct in e["text"] and "PMID 18650507" in e["basis"] and "Low confidence" in e["text"]
        assert "no interval is printed" in e["basis"] and "40 mg" in e["basis"] and e["flag"]
    assert RE.slco1b1_estimate("increased")["value_usd"] == 0.0


def test_no_allocated_risk_exceeds_the_risk_its_source_printed_for_the_same_genotype():
    printed = {"decreased": 0.03, "poor": 0.18}                       # SEARCH, Figure 3: about 3% for TC and about 18% for CC over five years at 80 mg
    for kind, cap in printed.items():
        assert RE.slco1b1_estimate(kind)["risk"] <= cap
    assert printed == RE.SLCO1B1_PRINTED_5Y_RISK_80MG


def test_thiopurine_and_irinotecan_values_are_the_trees_products():
    t, u = P["TPMT"], P["UGT1A1"]
    assert RE.tpmt_estimate("im")["value_usd"] == round(t["p_rx"] * t["p_adr"] * t["rrr"] * t["adr_cost"], 2)
    assert "labeled default" in RE.tpmt_estimate("pm")["basis"] and "PMID:26072396" in RE.tpmt_estimate("pm")["basis"].replace("PMID: ", "PMID:").replace("PMID 26072396", "PMID:26072396")
    assert RE.ugt1a1_estimate()["value_usd"] == round(u["p_rx"] * u["p_adr"] * u["rrr"] * u["adr_cost"], 2)


def test_other_rows_of_the_same_genes_get_none_of_them():
    for f in ("NUDT15 Poor Metabolizer (PM) (thiopurines (azathioprine / 6-MP))", "CYP2C19 Poor Metabolizer (PM) (clopidogrel)", "UGT1A1 Intermediate Metabolizer (IM) (irinotecan)"):
        assert not [s for s in _shown(f) if s.get("estimate") in set(ROWS.values())], f


def test_a_row_that_already_carries_a_published_trial_figure_still_gets_its_person_level_value_first():
    import pandas as pd

    import pgx.core as pc
    from econ.totals import health_economics as he
    from econ.totals.projected_value import projected_values
    from econ.voi.value_of_information import analyze_value_of_information
    from pipeline.stages import wellness
    base = wellness._pgx_summary(pc.analyze_pgx(pd.DataFrame.from_dict({"rs4244285": {"genotype": "AA"}}, orient="index")))
    base["SLCO1B1"] = {"phenotype": "Poor Function", "phenotype_code": "X", "confidence": "moderate", "indeterminate": False, "activity_score": None}
    econ = he.analyze_health_economics({"pgx_summary": base}, None)
    mt = analyze_value_of_information(economics_result=econ, n_mc=20, seed=0)["modeled_total"]
    pv = projected_values(econ, mt)
    e = next(x for x in pv["entries"] if x["finding"].startswith("SLCO1B1 Poor Function"))
    assert e["shown_values"][0]["estimate"] == "slco1b1_simvastatin_poor" and e["projected_value"] is None
    assert any(sv.get("label") == "Published" for sv in e["shown_values"][1:])                 # the trial's measured figure stays beside it
    assert not any(str(x.get("label")) == e["finding"] for x in mt.get("entries") or [])         # booked in no total
