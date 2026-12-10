# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A read-based CYP2D6 diplotype scored with CPIC's CC0 activity values and fed through the PGx module. 2026-10-20."""
from __future__ import annotations

import pandas as pd
import pytest

from core.cyp2d6_cyrius import Cyp2d6Call
from pgx import core as pc
from pgx.cyp2d6_reads import METHOD, allele_values, diplotype_activity


@pytest.mark.parametrize("dip,score", [
    ("*1/*1", 2.0), ("*1/*4", 1.0), ("*4/*5", 0.0), ("*3/*4+*68", 0.0), ("*1/*10", 1.25),
    ("*1x2/*1", 3.0), ("*2x2/*41", 2.25), ("*10/*36+*10", 0.5), ("*5/*56", 0.0),
])
def test_diplotype_activity_uses_cpics_values_and_adds_copies(dip, score):
    a, unknown = diplotype_activity(dip)
    assert unknown == [] and a == pytest.approx(score)


def test_an_uncertain_function_allele_gives_no_score():
    a, unknown = diplotype_activity("*106/*29")
    assert a is None and unknown == ["*106"]
    assert allele_values()["*106"] is None


def _call(d, flt="PASS"):
    return Cyp2d6Call("called", diplotype=d, filter=flt, provenance={"tool": "Cyrius", "tag": "v1.1.1", "status": "ran"})


def _df():
    return pd.DataFrame({"genotype": ["CC"]}, index=["rs3892097"])


def test_a_duplication_now_reaches_ultrarapid():
    g = pc.analyze_pgx(_df(), cyp2d6_read_call=_call("*1x2/*1"))["per_gene"]["CYP2D6"]
    assert g["phenotype_code"] == "UM" and g["activity_score"] == 3.0
    assert g["method"] == METHOD and g["structural_status"] == "RESOLVED_FROM_READS"
    assert "unreachable_phenotypes" not in g and g["um_caveat"] == ""


def test_a_hybrid_poor_metabolizer_the_snv_panel_misses():
    g = pc.analyze_pgx(_df(), cyp2d6_read_call=_call("*3/*4+*68"))["per_gene"]["CYP2D6"]
    assert g["phenotype_code"] == "PM" and g["diplotype"] == "*3/*4+*68"
    assert g["snv_based_result"]["phenotype_code"] != "PM" or g["snv_based_result"]["phenotype_code"] is None


def test_unknown_function_or_disagreeing_options_are_indeterminate_never_normal():
    g = pc.analyze_pgx(_df(), cyp2d6_read_call=_call("*106/*29"))["per_gene"]["CYP2D6"]
    assert g["phenotype_code"] == "IND" and "*106" in g["phenotype"]
    g2 = pc.analyze_pgx(_df(), cyp2d6_read_call=_call("*1/*46;*43/*45", "More_than_one_possible_genotype"))["per_gene"]["CYP2D6"]
    assert g2["phenotype_code"] == "IND"


def test_no_call_or_no_tool_leaves_the_snv_result_untouched():
    base = pc.analyze_pgx(_df())["per_gene"]["CYP2D6"]
    for c in (Cyp2d6Call("no_call"), Cyp2d6Call("not_assessed", reason="x"), None):
        assert pc.analyze_pgx(_df(), cyp2d6_read_call=c)["per_gene"]["CYP2D6"] == base
