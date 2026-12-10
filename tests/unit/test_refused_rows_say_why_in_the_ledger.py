# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A row its own source refused is not told its value lives elsewhere.

The personal sheet's not-monetized ledger routed rows by `not_valued_reason`
alone. A row refused by its source (registry_basis "source-genre-mismatch":
COMT, OPRM1, nutrition, detox) carries none, fell through to the branch for
rows the parametric path prices, and was told "the parametric figure is the
report's answer" -- of a figure the refusal withheld. Synthetic genotypes.
"""
from __future__ import annotations

import pandas as pd

import econ.health_economics as he
from econ.pathway import economic_refusal
from report.pages.economics import personal_sheet as ps


def _df(rows):
    return pd.DataFrame(rows, columns=["rsid", "chromosome", "position",
                                       "genotype"]).set_index("rsid",
                                                              drop=False)


def _ledger():
    from wellness.neurochemistry import analyze_neurochemistry
    df = _df([("rs4680", "22", 19963748, "AA"),
              ("rs1799971", "6", 154039662, "AG")])
    res = he.analyze_health_economics(
        {"pgx_summary": {"CYP2C19": {"phenotype": "Poor Metabolizer"}}}, df,
        neurochemistry_result=analyze_neurochemistry(df))
    return res, {n.get("gene"): n for n in
                 he.analyze_personal_economics(res)["not_monetized"]}


def test_a_source_refused_row_states_its_refusal():
    res, rows = _ledger()
    refused = {f["gene"] for f in res["findings_with_economics"]
               if economic_refusal(f) and not f.get("not_valued_reason")}
    assert {"COMT", "OPRM1"} <= refused              # anti-vacuity
    for gene in ("COMT", "OPRM1"):
        assert not rows[gene].get("valued_upstream"), gene
        assert rows[gene]["withheld_by_policy"] is True
        assert "does not estimate" in rows[gene]["reason"], gene


def test_a_row_the_parametric_path_prices_still_points_there():
    _, rows = _ledger()
    assert rows["CYP2C19"]["valued_upstream"] is True


def test_a_refused_row_carries_no_price_for_the_action_it_refused():
    res, rows = _ledger()
    for gene in ("COMT", "OPRM1"):
        assert rows[gene]["indicative_cost"] is None, gene
    t = ps._render_not_monetized_html([rows["COMT"]])
    assert "Indicative cost of acting: not established" in t
    # anti-vacuity: the refused record does carry a curated cost
    (comt,) = [f for f in res["findings_with_economics"]
               if f.get("gene") == "COMT"]
    assert comt.get("intervention_cost")
