# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Audit round 9 (2026-09-26): ratchets through the real producer path."""
from __future__ import annotations

import contextlib
import io

import pandas as pd
import pytest

import econ.health_economics as he
import econ.value_of_information as voi
from econ import modeled_total as MT
from econ import pool_inputs as PI
from risk.clinical_variants import _classify
from wellness.neurochemistry import analyze_neurochemistry


def _econ_voi(df=None, cvr=None, neuro=None, sex="male", age=45):
    person = {"sex": sex, "age": age}
    with contextlib.redirect_stdout(io.StringIO()):
        e = he.analyze_health_economics({}, df, clinical_variants_result=cvr,
                                        neurochemistry_result=neuro,
                                        person=person)
        r = voi.analyze_value_of_information(e, cvr, None, input_type="wgs",
                                             n_mc=30, seed=1, person=person)
    return e, r


@pytest.mark.parametrize("gt", ["GA", "AA"])
def test_p6_a_guideline_no_change_gene_carries_no_second_price(gt):
    """DRD2 Taq1A (live since the strand repair) and BDNF Val66Met were
    priced on page one, in the pooled reference case and in the per-finding
    table ($18,000, 90:1) while the modeled total said $0 under ISPG 2019."""
    df = pd.DataFrame({"genotype": [gt, "CT"]},
                      index=pd.Index(["rs1800497", "rs6265"], name="rsid"))
    e, r = _econ_voi(df=df, neuro=analyze_neurochemistry(df))
    for f in e["findings_with_economics"]:
        if MT.guideline_no_change(f):
            assert not f.get("outcome_value"), f.get("finding")
            assert "No change in care (guideline)" in f["not_valued_reason"]
    assert not any(x["nmb"] for x in r["nmb_rows"])
    assert not (r.get("pooled_economics") or {}).get("available")


def test_p6_the_table_is_the_modeled_totals_own():
    assert "ISPG 2019" in MT.guideline_no_change({"gene": "DRD2/ANKK1"})
    assert "ISPG 2019" in MT.guideline_no_change({"gene": "BDNF"})
    # source-scoped: CHEK2 only for I157T
    assert MT.guideline_no_change({"gene": "CHEK2", "label": "CHEK2 1100delC"}) == ""
    assert MT.guideline_no_change({"gene": "CHEK2", "label": "CHEK2 I157T"})


def _cv(gene):
    return {"chrom": "1", "pos": 100, "ref": "C", "alt": "T", "gene": gene,
            "condition": "", "significance": "Pathogenic", "stars": 2,
            "vc": "SNV", "is_vus": False, "zygosity": "heterozygous"}


@pytest.mark.parametrize("age", [70, 75, 80, 90])
def test_p8_past_the_quote_age_no_carrier_value(age):
    """MLH1 women of 70-90 were priced at Bennette's age-45 value beside
    'past the age the penetrance is quoted to; nothing left to price'."""
    cvr = _classify([_cv("MLH1")], 1000, "female")
    _, r = _econ_voi(cvr=cvr, sex="female", age=age)
    mt = r["modeled_total"]
    assert not (mt["evidence_supported_value"] or 0)
    assert not (mt["research_value"] or 0)


@pytest.mark.parametrize("gene", ["BRCA1", "BRCA2", "PALB2"])
@pytest.mark.parametrize("age", [50, 55, 60, 65])
def test_p10_no_breast_pool_value_in_the_mammography_only_years(gene, age):
    """From 50 the charged schedule is mammography, which average-risk women
    already receive, yet the 0.45 'screening + surgery' effect was credited
    and the value peaked there (BRCA1 $8,411 DOMINANT at 50-60)."""
    rows = [{"kind": "coi", "label": f"{gene} x", "gene": gene,
             "coi_key": "BreastOvarian", "p_event": 0.6}]
    kept, excl, _ = PI.prepare(rows, sex="female", age=age, horizon=10.0)
    assert not kept and excl
    # PALB2 is priced by its natural-history pathway at every age (2026-09-26)
    assert ("mammography" in excl[0]["reason"]
            or (gene == "PALB2" and "natural-history" in excl[0]["reason"]))


def test_p10_the_mri_years_still_price():
    rows = [{"kind": "coi", "label": "BRCA1 x", "gene": "BRCA1",
             "coi_key": "BreastOvarian", "p_event": 0.6}]
    kept, _, _ = PI.prepare(rows, sex="female", age=35, horizon=10.0)
    assert kept and kept[0]["p_event"] > 0 and kept[0]["intervention"] > 0
