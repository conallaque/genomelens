# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""UPSTREAM_ROWS_WITHOUT_CANONICAL_IDENTITY (audit close-out 2026-10-21).

Compound interactions, expanded polygenic panels, Mendelian randomization and
PheWAS built their records without a `kind`/`condition`, so their pathway ids
were slugs of display text ("mr_elevated_ldl_cad_rr_1_40": the id moved with
the relative risk printed in the finding). Each producer now passes the key its
table is keyed on, as the PRS, wellness and carrier producers do. Synthetic
inputs only.

Measured side effect, pinned below: a row that carries a `kind` is no longer
stamped "pharmacogenomic" by the ledger's fallback, so these rows leave the
CONDITIONAL disposition ("real value awaiting a drug trigger"), which they
never were.
"""
from __future__ import annotations

import pytest

import econ.health_economics as he
from econ.finding_disposition import FindingDisposition, disposition_for
from econ.identity import is_legacy
from econ.pathway import economic_refusal
from econ.qualified_surface import collect

INTERACTIONS = {"findings": [{"title": t, "severity": "high"}
                             for t in he.INTERACTION_ECONOMICS]}
PGS = {"panels": {k: {"result": {"tier": "High"}}
                  for k in he.EXPANDED_PGS_ECONOMICS}}


def _mr(rr=1.4, exposure="LDL cholesterol"):
    return {"findings": [{"status": "ok", "outcome": k, "exposure": exposure,
                          "outcome_relative_risk": rr, "n_used": 50}
                         for k in he.MR_OUTCOME_COSTS]}


PHEWAS = {"headline": [{"category": k, "trait": k, "tier": "High", "percentile": 99}
                       for k in he.PHEWAS_CATEGORY_ECONOMICS]}


def _econ(**over):
    kw = dict(interactions_result=INTERACTIONS, expanded_pgs_result=PGS,
              mr_result=_mr(), phewas_result=PHEWAS)
    kw.update(over)
    return he.analyze_health_economics({}, None, **kw)


@pytest.fixture(scope="module")
def econ():
    return _econ()


def _rows(econ, category):
    return [f for f in econ["findings_with_economics"] if f["category"] == category]


@pytest.mark.parametrize("category,prefix,n", [
    ("Compound Interaction", "interaction:", len(he.INTERACTION_ECONOMICS)),
    ("Expanded Polygenic Score", "prs:", len(he.EXPANDED_PGS_ECONOMICS)),
    ("Mendelian Randomization", "mr:", len(he.MR_OUTCOME_COSTS)),
    ("PheWAS Biomarker", "phewas:", len(he.PHEWAS_CATEGORY_ECONOMICS)),
])
def test_every_row_carries_a_declared_semantic_id(econ, category, prefix, n):
    rows = _rows(econ, category)
    assert len(rows) == n
    for f in rows:
        assert f["pathway_id_is_legacy"] is False
        assert not is_legacy(f["economic_pathway_id"])
        assert f["economic_pathway_id"].startswith(prefix), f["economic_pathway_id"]
        assert f["condition_id"]
    ids = [f["economic_pathway_id"] for f in rows]
    assert len(set(ids)) == len(ids), "two pathways share one id"


def test_the_two_mthfr_genotypes_stay_two_pathways(econ):
    mthfr = [f["economic_pathway_id"] for f in _rows(econ, "Compound Interaction")
             if "MTHFR" in f["finding"]]
    assert len(mthfr) == 2 and len(set(mthfr)) == 2
    # no gene symbol was attached: that would key both on one provisional gene id
    for f in _rows(econ, "Compound Interaction"):
        assert not f.get("gene")


def test_an_mr_id_does_not_move_with_the_figure_printed_in_the_finding():
    a = {f["economic_pathway_id"] for f in
         _rows(_econ(mr_result=_mr(rr=1.4)), "Mendelian Randomization")}
    b = {f["economic_pathway_id"] for f in
         _rows(_econ(mr_result=_mr(rr=1.9)), "Mendelian Randomization")}
    assert a == b and len(a) == len(he.MR_OUTCOME_COSTS)


def test_an_id_does_not_move_when_the_display_text_is_reworded(monkeypatch):
    before = {f["economic_pathway_id"] for f in _econ()["findings_with_economics"]
              if f["category"] in ("Expanded Polygenic Score", "PheWAS Biomarker",
                                   "Compound Interaction")}
    for table in (he.EXPANDED_PGS_ECONOMICS, he.PHEWAS_CATEGORY_ECONOMICS,
                  he.INTERACTION_ECONOMICS):
        for k, v in list(table.items()):
            monkeypatch.setitem(table, k, dict(v, finding=v["finding"] + " (reworded)"))
    after = {f["economic_pathway_id"] for f in _econ()["findings_with_economics"]
             if f["category"] in ("Expanded Polygenic Score", "PheWAS Biomarker",
                                  "Compound Interaction")}
    assert before == after and len(before) > 10


def test_no_figure_and_no_refusal_changed(econ):
    """Identity only: each row keeps its refusal and its curated figure."""
    for f in _rows(econ, "Expanded Polygenic Score") + _rows(econ, "Mendelian Randomization") \
            + _rows(econ, "PheWAS Biomarker"):
        assert economic_refusal(f)
        assert f["outcome_value"] in (None, 0) and f["curated_outcome_value"] > 0   # refused: no counted value, figure kept
    mthfr = [f for f in _rows(econ, "Compound Interaction") if "MTHFR" in f["finding"]]
    assert all(economic_refusal(f) and f["registry_basis"] == "source-genre-mismatch"
               for f in mthfr)
    (hfe,) = [f for f in _rows(econ, "Compound Interaction") if "HFE" in f["finding"]]
    assert hfe["canonical_benefit_id"] == "benefit:ctx:HFE-HH1:recessive_affected"
    assert not economic_refusal(hfe) and hfe["outcome_value"] == 1560


def test_these_rows_are_no_longer_stamped_pharmacogenomic_or_conditional(econ):
    q = collect(economics_result=econ)
    named = ("MTHFR", "Elevated", "MR:", "Extreme-tier")
    got = [r for r in q.results if r.arm == "individual_health"
           and any(n in str(r.source_finding) for n in named)]
    assert got
    for r in got:
        assert r.mechanism != "pharmacogenomic", r.source_finding
        assert disposition_for(r) is not FindingDisposition.CONDITIONAL, r.source_finding


def test_plant_a_row_without_a_kind_still_falls_back_to_a_legacy_id(monkeypatch):
    """The test above is not vacuous: a producer that passes no components is
    still given a legacy slug."""
    from econ import identity
    assert is_legacy(identity.legacy_pathway_id("MR: elevated LDL -> CAD (RR 1.40)"))
    rec = he._econ_record("x", "y", 1.0, 1.0, "low", source="Mendelian Randomization")
    assert rec["pathway_id_is_legacy"] is True
