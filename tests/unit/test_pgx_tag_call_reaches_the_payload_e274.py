# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A tag-only UGT1A1 call reaches the economics through the PIPELINE'S OWN projection (E-274, third time).

WHY A THIRD TEST. E-274's fix emits an unvalued econ row for a call that rests on the rs887829 (*80) tag, so the
exclusion EXCL_UGT1A1_TAG_ONLY can say why it is not priced. Batch 21 tested the two ends of that path; batch 22's test
fed `analyze_pgx(...)["per_gene"]` straight to `_pgx_findings` and the exclusion. Both passed, and on every real genome
the payload still carried no UGT1A1 row and no reason -- NA12877 and NA12878 in two batches' smoke runs.

The pipeline never hands `per_gene` to the economics. It hands `findings["pgx_summary"]`, a projection built in
`pipeline/stages/wellness.py` that kept eight named keys, and `phenotype_code` and `estimated_phenotype_code` -- the two
the fix decides on -- were not among them. The real artifacts showed it: NA12878's `tier1_results.json`, written from
the same dict, holds UGT1A1 with exactly those eight keys.

So these tests start from genotypes, cross the pipeline's own projection (`wellness._pgx_summary`), run the economics
and the value-of-information entry the pipeline calls, and read the excluded list the payload is written from.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc
from econ.totals import health_economics as he
from econ.totals.modeled_total import EXCL_UGT1A1_TAG_ONLY
from econ.voi.value_of_information import analyze_value_of_information
from pipeline.stages import wellness

#: CYP2C19 *2/*2 is priced (clopidogrel), so the value-of-information step has something to model and builds its
#: modeled total -- as on any real genome; with only an unvalued row it would return early and the test would prove
#: nothing about the exclusion.
PRICED = {"rs4244285": "AA"}


def _frame(**gts: str) -> pd.DataFrame:
    return pd.DataFrame.from_dict({k: {"genotype": v} for k, v in gts.items()}, orient="index")


def _through_the_pipeline(tag: str) -> tuple[dict, dict, dict]:
    pgx = pc.analyze_pgx(_frame(rs887829=tag, **PRICED))
    summary = wellness._pgx_summary(pgx)
    econ = he.analyze_health_economics({"pgx_summary": summary}, None)
    voi = analyze_value_of_information(economics_result=econ, n_mc=50, seed=0)
    return summary, econ, voi


def _ugt1a1_rows(econ: dict) -> list[dict]:
    return [r for r in econ.get("findings_with_economics") or [] if "UGT1A1" in str(r.get("gene") or r.get("finding"))]


def _excluded(voi: dict) -> list[dict]:
    return list(((voi.get("modeled_total") or {}).get("excluded")) or [])


@pytest.mark.parametrize("tag", ["CT", "TT"], ids=["*1/*80", "*80/*80"])
def test_the_projection_carries_the_estimate_the_economics_decides_on(tag):
    summary, _econ, _voi = _through_the_pipeline(tag)
    ugt = summary["UGT1A1"]
    assert ugt["phenotype_code"] == "IND", ugt
    assert ugt["estimated_phenotype_code"] in ("IM", "PM"), ugt
    assert ugt["estimated_phenotype"], "the label the reason quotes must cross too"


@pytest.mark.parametrize("tag", ["CT", "TT"], ids=["*1/*80", "*80/*80"])
def test_a_tag_only_call_reaches_the_payload_unvalued_with_its_reason(tag):
    _summary, econ, voi = _through_the_pipeline(tag)
    rows = _ugt1a1_rows(econ)
    assert rows, "no UGT1A1 row in findings_with_economics: the projection dropped the estimate again"
    for row in rows:
        assert row["estimated_genotype"] is True and row["valuation_state"] == "actionable_but_unvalued"
        assert row["qaly_gain"] is None and row["outcome_value"] is None, "an inferred genotype carries no value"
    assert voi.get("modeled_total"), "nothing was modeled, so the exclusion was never reached; the frame lost its priced call"
    reasons = [e.get("reason") for e in _excluded(voi) if "UGT1A1" in str(e.get("genes") or e.get("label"))]
    assert reasons == [EXCL_UGT1A1_TAG_ONLY] * len(reasons) and reasons, (
        f"the payload's excluded list does not state why UGT1A1 is not priced: {reasons}")


def test_no_other_gene_s_summary_moves():
    """The keys are written only where a call carries an estimate, as `_carried_rsids` is, so a genome without the
    tag writes the tier-1 summary it wrote before, and no gene but UGT1A1 ever gains them."""
    pgx = pc.analyze_pgx(_frame(rs887829="CC", **PRICED))
    summary = wellness._pgx_summary(pgx)
    for gene, entry in summary.items():
        for key in wellness._TAG_ESTIMATE_KEYS:
            assert key not in entry, f"{gene} gained {key} with no estimate to carry"


def test_only_ugt1a1_can_carry_an_estimate_today():
    """Pins why the keys cannot create an econ row for another gene: the estimate comes from an allele CPIC classes
    "Unknown function", and rs887829 is the only one on the panel. A new one must be decided, not inherited."""
    unknown = {g for g, d in pc.GENES.items()
               for v in d.get("variants", []) if v.get("cpic_function") == "Unknown function"}
    assert unknown == {"UGT1A1"}, unknown


# ── batch 23's corrections (Lane C's gate on the 50 genomes): D1, D2, D3 ─────────────────────────────────────────────────

@pytest.mark.parametrize("tag", ["CT", "TT"], ids=["*1/*80", "*80/*80"])
def test_d1_the_exclusion_is_classified_not_a_defect(tag):
    """D1. `classify_exclusion` had no entry for EXCL_UGT1A1_TAG_ONLY, so all 20 carriers' main reports printed "1 a defect
    (unclassified)". The entry is read from the payload's own excluded list, not from the constant."""
    from econ.qualification.monetization_state import State, classify_exclusion
    _s, _e, voi = _through_the_pipeline(tag)
    mine = [e for e in _excluded(voi) if "UGT1A1" in str(e.get("genes") or e.get("label"))]
    assert mine, "no UGT1A1 exclusion to classify"
    assert {classify_exclusion(e) for e in mine} == {State.NOT_ASSESSABLE}, [classify_exclusion(e) for e in mine]


@pytest.mark.parametrize("tag", ["CT", "TT"], ids=["*1/*80", "*80/*80"])
def test_d3_the_estimated_value_is_shown_labeled_and_in_no_total(tag):
    """D3 (project: "estimate, don't refuse", "nothing should remain hidden"). The restored row carried no calculated value; at
    rc19 a carrier showed about $48.91 against $100 to act. It is shown on the exclusion, labeled Estimated with its basis,
    and the row books nothing."""
    from core import provenance_labels as pl
    _s, econ, voi = _through_the_pipeline(tag)
    for row in _ugt1a1_rows(econ):
        assert row["outcome_value"] is None and row["qaly_gain"] is None, "an inferred genotype books nothing"
    shown = [v for e in _excluded(voi) if "UGT1A1" in str(e.get("genes") or e.get("label"))
             for v in e.get("shown_values") or ()]
    assert shown, "the estimated value is hidden again: the exclusion carries no shown value"
    assert {v["label"] for v in shown} == {pl.ESTIMATED}
    assert "tag" in shown[0]["basis"]
    if tag == "CT":
        # a heterozygous tag implies an intermediate metabolizer: an Estimated zero, with DPWG's reason
        assert "$0.00" in shown[0]["text"] and "DPWG" in shown[0]["text"] and "needs no action" in shown[0]["text"], shown[0]
    else:
        # a homozygous tag implies a poor metabolizer: the tree's figure, with Hulshof 2022 as its source
        assert "$" in shown[0]["text"] and "$0.00" not in shown[0]["text"] and "to act" in shown[0]["text"], shown[0]
        assert "Hulshof" in shown[0]["basis"], shown[0]
    mt = voi["modeled_total"]
    assert not any("UGT1A1" in str(d.get("genes") or d.get("label")) for d in mt.get("decisions") or ()), "it reached a decision"
    assert _excluded(voi), "and it is still excluded, with its reason"


def _rosuvastatin_card(read_sites, slco1b1=("Normal Function", "NM")):
    import json
    from pathlib import Path

    from report.pages.pgx import _build_drug_database_html
    rec = max((d for d in json.loads((Path(pc.__file__).resolve().parents[1] / "data/cpic_cc0/drug_table.json").read_text())["drugs"]
               if d["drug_name"] == "rosuvastatin"), key=lambda d: len(d["recommendations"]))
    finding = {"drug": "rosuvastatin", "genes": rec["genes"], "snp_markers": rec["snp_markers"], "n_matched": 1,
               "matched_snps": [{"rsid": rec["snp_markers"][0], "genotype": "CC"}], "n_markers": 1,
               "phenotypes": rec["phenotypes"], "recommendation": rec["dosing_recommendation"],
               "recommendations": rec["recommendations"], "source": "CPIC (CC0)"}
    return _build_drug_database_html(
        [finding], {"SLCO1B1": {"phenotype": slco1b1[0], "phenotype_code": slco1b1[1]}}, read_sites)


def test_d2_the_abcg2_sentence_needs_an_rs2231142_result():
    """D2. "ABCG2 is genotyped on this genome (rs2231142)" was printed on 28 genomes with no rs2231142 result, holding back CPIC's
    "ABCG2 No Result + SLCO1B1 ..." row there. Said only where the genome has a result."""
    held = _rosuvastatin_card({"ABCG2": True})
    assert "ABCG2 is genotyped on this genome (rs2231142)" in held and "ABCG2 No Result" not in held.split("For your phenotype")[-1][:600]
    untested = _rosuvastatin_card({"ABCG2": False})
    assert "genotyped on this genome" not in untested, "a false statement on a genome with no rs2231142 result"
    assert "ABCG2 No Result + SLCO1B1 Normal Function" in untested.split("For your phenotype")[1][:800]


def test_d2_the_pipeline_records_whether_the_genome_has_the_result():
    """The page cannot tell from the card's own markers (rs2231142 is not one of rosuvastatin's), so the PGx result says."""
    with_site = pc.analyze_pgx(_frame(rs2231142="GG", **PRICED))
    without = pc.analyze_pgx(_frame(**PRICED))
    assert with_site["read_not_phenotyped"] == {"ABCG2": True}
    assert without["read_not_phenotyped"] == {"ABCG2": False}
