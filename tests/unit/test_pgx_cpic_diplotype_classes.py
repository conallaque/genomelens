# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Every CYP2C19 and CYP2C9 diplotype the panel can type gives CPIC's phenotype (E-336, E-337).

CPIC's answers are pinned here, not vendored: CPIC API table `diplotype` (api.cpicpgx.org/v1), retrieved 2026-11-30;
CYP2C19 file 117,676 bytes, SHA-256 5cdf5fe051cffa09f9663435be354737f1d61af2356ef67b5918054c63714084;
CYP2C9 file 490,619 bytes, SHA-256 193671631fa3ca5d876738c72b87193e0e39f85b8c8ea73ad330c288d31f859b.
CPIC gives CYP2C9 a total activity score and CYP2C19 none ("n/a"), so only CYP2C9's score is pinned; CYP2C19's is the program's proxy.

E-336: *2/*17 scored 2.0 - 1.0 + 0.5 = 1.5, a Normal Metabolizer, where CPIC says Intermediate; the clopidogrel line read "Standard dosing".
E-337: *5 was scored no function (-1.0); CPIC assigns decreased function, activity value 0.5.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Genotypes are hand-written frames; no genome is involved.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc

# Plus-strand reference and effect letters of each typed site, and the star allele it defines.
SITES = {
    "CYP2C19": {"*2": ("rs4244285", "G", "A"), "*17": ("rs12248560", "C", "T")},
    "CYP2C9": {"*2": ("rs1799853", "C", "T"), "*3": ("rs1057910", "A", "C"), "*5": ("rs28371686", "C", "G")},
}

# CPIC `diplotype.generesult` (and `totalactivityscore` for CYP2C9), 2026-11-30.
CPIC = {
    "CYP2C19": {
        "*1/*1": ("NM", None), "*1/*2": ("IM", None), "*1/*17": ("RM", None),
        "*2/*2": ("PM", None), "*2/*17": ("IM", None), "*17/*17": ("UM", None),
    },
    "CYP2C9": {
        "*1/*1": ("NM", 2.0), "*1/*2": ("IM", 1.5), "*1/*3": ("IM", 1.0), "*1/*5": ("IM", 1.5),
        "*2/*2": ("IM", 1.0), "*2/*3": ("PM", 0.5), "*2/*5": ("IM", 1.0),
        "*3/*3": ("PM", 0.0), "*3/*5": ("PM", 0.5), "*5/*5": ("IM", 1.0),
    },
}


def _frame(gene: str, diplotype: str) -> pd.DataFrame:
    alleles = diplotype.split("/")
    rows = {}
    for star, (rsid, ref, alt) in SITES[gene].items():
        n = alleles.count(star)
        rows[rsid] = {"genotype": ref * (2 - n) + alt * n}
    return pd.DataFrame.from_dict(rows, orient="index")


def _call(gene: str, diplotype: str) -> dict:
    return pc._analyze_gene(gene, pc.GENES[gene], _frame(gene, diplotype))


CASES = [(g, d, code, score) for g, table in CPIC.items() for d, (code, score) in table.items()]


@pytest.mark.parametrize(("gene", "diplotype", "code", "score"), CASES, ids=[f"{g} {d}" for g, d, *_ in CASES])
def test_each_typed_diplotype_gives_cpics_phenotype(gene, diplotype, code, score):
    r = _call(gene, diplotype)
    assert r["call_status"] == pc.CALL_COMPLETE and not r["indeterminate"]
    assert r["phenotype_code"] == code, f"{gene} {diplotype}: program {r['phenotype_code']}, CPIC {code}"
    if score is not None:
        assert r["activity_score"] == pytest.approx(score)


def test_the_table_covers_every_pair_of_the_typed_alleles():
    for gene, sites in SITES.items():
        stars = ["*1", *sites]
        pairs = {f"{a}/{b}" for i, a in enumerate(stars) for b in stars[i:]}
        assert pairs == set(CPIC[gene]), gene


def test_cyp2c9_star5_is_decreased_function_at_activity_value_one_half():
    v = next(v for v in pc.GENES["CYP2C9"]["variants"] if v["star_allele"] == "*5")
    assert v["rsid"] == "rs28371686" and v["function_impact"] == -0.5 and "Decreased function" in v["notes"]


def test_star17_is_kept_on_the_call_but_adds_nothing_beside_a_no_function_allele():
    r = _call("CYP2C19", "*2/*17")
    c17 = next(c for c in r["variant_calls"] if c["rsid"] == "rs12248560")
    assert c17["dosage"] == 1 and c17["applied_impact"] == 0.0 and "CPIC" in c17["masked_note"]
    assert r["activity_score"] == pytest.approx(1.0)
    r = _call("CYP2C19", "*1/*17")
    c17 = next(c for c in r["variant_calls"] if c["rsid"] == "rs12248560")
    assert c17["applied_impact"] == pytest.approx(0.5) and "masked_note" not in c17


def test_star2_star17_gets_the_intermediate_clopidogrel_line_and_is_actionable_in_the_economics():
    from econ.pathways.pgx.pgx_pathways import DRUG_GENE_PATHWAYS, is_actionable_phenotype
    r = _call("CYP2C19", "*2/*17")
    clop = next(d for d in r["drug_recs"] if d["drug"].startswith("Clopidogrel"))
    assert clop["IM"].startswith("AVOID standard dose") and r["phenotype"] == "Intermediate Metabolizer (IM)"
    pathway = next(p for p in DRUG_GENE_PATHWAYS if p.gene == "CYP2C19" and p.drug == "clopidogrel")
    assert is_actionable_phenotype(pathway, r["phenotype"])


def test_through_analyze_pgx_the_star2_star17_call_is_intermediate():
    df = pd.concat([_frame("CYP2C19", "*2/*17"), _frame("CYP2C9", "*2/*5")])
    res = pc.analyze_pgx(df)
    c19, c9 = res["per_gene"]["CYP2C19"], res["per_gene"]["CYP2C9"]
    assert c19["phenotype_code"] == "IM" and c9["phenotype_code"] == "IM" and c9["activity_score"] == pytest.approx(1.0)
    found = {(f["gene"], f["drug"]) for f in res["actionable_findings"]}
    assert any(g == "CYP2C19" and d.startswith("Clopidogrel") for g, d in found), "the IM call reaches the actionable findings"
