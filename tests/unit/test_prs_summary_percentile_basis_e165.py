# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-165 (2026-11-26, Lane B's ledger row; Lane A's decision): the saved tier-1 summary carries each panel's `percentile_basis`, so the economics rows say what their percentile is a percentile OF.

`_prs_summary` saved {tier, percentile} (and, since E103c, `percentile_normal_curve`); `_prs_findings` reads `percentile_basis` from the same dict for each row's `prs_percentile_basis`, so in a real run every row said
"European-centered normal curve", which has been false since E-103 made the percentile the exact rank. Carrying the basis is a LABEL change: this file pins that no number moves with it (the instrument scenario reads the
label only for a within-ancestry group, and none is named). `z_score`, which turns the within-ancestry percentile on and moves numbers, was NOT carried with it; it is carried by its own change (E-165, second half:
`test_prs_summary_z_score_e165b.py`), and the last test of this file says what that change leaves alone. SYNTHETIC genotypes only.
"""
from __future__ import annotations

import pandas as pd

from econ.parameters import instrument_check as ic
from econ.totals import health_economics as he
from econ.totals import modeled_total as mt
from pipeline.stages.wellness import _prs_summary
from risk import prs

CAD = "Coronary Artery Disease"
DEFAULT = "European-centered normal curve (the engine's analytic percentile)"


def _frame(dose: int) -> pd.DataFrame:
    rows = {}
    for v in prs.PRS_PANELS[CAD]["variants"]:
        ea = v["effect_allele"]
        rows[v["rsid"]] = ea * dose + ("A" if ea != "A" else "G") * (2 - dose)
    return pd.DataFrame({"genotype": list(rows.values())}, index=pd.Index(list(rows), name="rsid"))


def _saved() -> dict:
    return _prs_summary(prs.analyze_polygenic_scores(_frame(2)))


def test_the_saved_summary_carries_the_engines_own_statement_of_its_percentile():
    out = _saved()
    assert out[CAD]["percentile_basis"] == prs.PERCENTILE_BASIS                                                          # the panel that was scored carries it
    assert all(v["percentile_basis"] == (prs.PERCENTILE_BASIS if v["percentile"] is not None else None) for v in out.values())   # a panel with no percentile has no basis to state
    assert "normal curve" not in prs.PERCENTILE_BASIS


def test_the_row_a_real_run_produces_states_the_exact_basis_not_the_stale_normal_curve():
    """From the dict the pipeline saves (not the full panel result), the economics row's label is the engine's own basis."""
    rows = he._prs_findings(_saved())
    assert rows and all(r["prs_percentile_basis"] == prs.PERCENTILE_BASIS for r in rows)
    assert all(r["prs_percentile_basis"] != DEFAULT for r in rows)


def test_nothing_but_wording_moves_when_the_basis_is_carried():
    """The same saved dict with and without the basis gives the same rows except the label, and the CAD row's instrument scenario (the one number that reads the label) is the same either way."""
    with_basis = _saved()
    without = {n: {k: v for k, v in d.items() if k != "percentile_basis"} for n, d in with_basis.items()}
    a, b = he._prs_findings(with_basis), he._prs_findings(without)
    assert len(a) == len(b) and a
    for x, y in zip(a, b, strict=True):
        assert {k: v for k, v in x.items() if k != "prs_percentile_basis"} == {k: v for k, v in y.items() if k != "prs_percentile_basis"}
        assert x["prs_percentile_basis"] != y["prs_percentile_basis"]
    cad_a = next(r for r in a if r["condition"] == CAD)
    cad_b = next(r for r in b if r["condition"] == CAD)
    rsids = mt._engine_cad_rsids()
    assert ic.scenario(cad_a["prs_percentile_basis"], rsids) == ic.scenario(cad_b["prs_percentile_basis"], rsids)         # a number: the same
    assert mt._cad_instrument_scenario(cad_a, 1000.0) == mt._cad_instrument_scenario(cad_b, 1000.0)


def test_the_instrument_transfer_wording_stops_calling_the_exact_rank_a_normal_curve():
    """The assumption text that quotes the basis (a string): 'normal curve' before, the exact rank after, and its numeric factor (1.0, carried over unchanged) the same."""
    rows = he._prs_findings(_saved())
    row = next(r for r in rows if r["condition"] == CAD)
    new = mt._cad_transfer_assumptions(row)
    old = mt._cad_transfer_assumptions(dict(row, prs_percentile_basis=DEFAULT))

    def reference_text(items: list) -> str:
        return next(i for i in items if i.name.startswith("percentile reference")).ref

    assert "a European-centered normal curve" in reference_text(old) and "a European-centered normal curve" not in reference_text(new)
    assert "the exact rank in the distribution of the panel's own model" in reference_text(new)
    assert [i.value for i in new] == [i.value for i in old]                                                             # the factors are the same


def test_the_z_score_changes_no_row_of_a_genome_without_an_ancestry_call():
    """Carrying `z_score` (E-165, second half) only matters to a genome whose ancestry call is an OBSERVATION naming a 1000 Genomes group: with no call the rows are what they were."""
    out = _saved()
    assert all("z_score" in v for v in out.values())
    without = {n: {k: v for k, v in d.items() if k != "z_score"} for n, d in out.items()}
    assert he._prs_findings(out) == he._prs_findings(without)
    assert he._prs_findings(out, ancestry=None) == he._prs_findings(without, ancestry=None)
