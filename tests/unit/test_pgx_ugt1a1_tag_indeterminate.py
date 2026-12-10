# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The UGT1A1 *80 tag gives CPIC's Indeterminate, with the phenotype it implies beside it, estimated (E-455).

CPIC's own tables, retrieved 2026-11-30 (api.cpicpgx.org/v1): `allele?genesymbol=eq.UGT1A1` gives *80 "Unknown function"
(2,428 bytes, SHA-256 4432423b0295690ae29246dcab7a7523bf1b82d0c10de5aba42407c4e9fab1f4 for the frequency selection;
1,818 bytes, 8a5127623f0729c0d6f6ad9282ea0cce840ed6b53ce698b875621e7eee77562f for the function selection) and
`diplotype?genesymbol=eq.UGT1A1` (34,324 bytes, 745c4e2c760fcce2c664c132f159e9ea50a5ce5486cacd94cf9f1c52c5cdd84f)
gives *1/*80 and *80/*80 "Indeterminate", while only the phased *80+*28 and *80+*37 haplotypes are decreased function.
The files were deleted after use; the answers are pinned here, not vendored.

Before the fix the tag was scored -1.0 as a decreased-function allele, so one copy read Intermediate Metabolizer and two
read "Poor Metabolizer (PM, *28/*28 - Gilbert syndrome phenotype)" - a measured claim about a repeat the panel never reads.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. Genotypes are hand-written frames; no genome is involved.
"""
from __future__ import annotations

import pandas as pd
import pytest

import pgx.core as pc
from pgx.frequencies import tag_allele_chance

RSID = "rs887829"

#: CPIC `diplotype.generesult` for the diplotypes this panel's single tag can produce, and what the tag licenses instead.
CPIC = {"CC": ("*1/*1", "Normal Metabolizer", None), "CT": ("*1/*80", "Indeterminate", "IM"), "TT": ("*80/*80", "Indeterminate", "PM")}


def _call(genotype: str) -> dict:
    return pc._analyze_gene("UGT1A1", pc.GENES["UGT1A1"], pd.DataFrame.from_dict({RSID: {"genotype": genotype}}, orient="index"))


def test_cpic_calls_the_star80_allele_unknown_function_and_scores_it_at_zero():
    v = next(v for v in pc.GENES["UGT1A1"]["variants"] if v["rsid"] == RSID)
    assert v["cpic_function"] == "Unknown function" and v["function_impact"] == 0.0
    assert v["inferred_impact"] == -1.0, "what CPIC's consultation text licenses from the tag, kept apart from the allele's function"
    assert pc.GENES["UGT1A1"]["unknown_function_indeterminate"] is True


@pytest.mark.parametrize(("genotype", "diplotype", "result", "implied"), [(g, *v) for g, v in CPIC.items()], ids=list(CPIC))
def test_each_diplotype_the_tag_can_produce_gives_cpics_own_result(genotype, diplotype, result, implied):
    r = _call(genotype)
    assert result.split()[0].lower() in r["phenotype"].lower(), f"{diplotype}: program {r['phenotype']!r}, CPIC {result!r}"
    if implied is None:
        assert not r["indeterminate"] and r["phenotype_code"] == "NM" and r["activity_score"] == pytest.approx(2.0)
        assert "estimated_phenotype_code" not in r
    else:
        assert r["indeterminate"] and r["phenotype_code"] == "IND" and r["activity_score"] is None
        assert r["estimated_phenotype_code"] == implied


def test_the_estimate_carries_its_own_activity_label_basis_and_source():
    r = _call("TT")
    assert r["estimated_activity"] == pytest.approx(0.0) and r["estimated_phenotype"] == "Poor Metabolizer (PM)"
    assert "*28/*28" not in r["estimated_phenotype"], "the panel reads the tag, not the repeat, so no diplotype is claimed"
    assert r["estimated_activity_label"] == "Estimated" and "consultation text" in r["estimated_activity_basis"]
    assert "Gammal 2015" in r["estimated_activity_source"]
    assert _call("CT")["estimated_activity"] == pytest.approx(1.0)


def test_the_published_chance_the_tag_carries_the_repeat_is_shown_by_ancestry_and_cited():
    c = tag_allele_chance("UGT1A1", RSID)["tag_allele_chance"]
    # p = r2 / (1 - f(1 - r2)) with CPIC's own tag frequency f; r2 from the study's Table 2.
    assert c["European"] == pytest.approx(0.9437 / (1 - 0.31424528 * (1 - 0.9437)), abs=1e-6)
    assert c["African American/Afro-Caribbean"] == pytest.approx(0.7646 / (1 - 0.4503211 * (1 - 0.7646)), abs=1e-6)
    assert max(c.values()) < 1.0 and min(c.values()) > 0.8
    assert set(c) == {"European", "Latino", "African American/Afro-Caribbean"}, "only groups with both published figures"
    r = _call("CT")
    assert "85.5%" in r["tag_allele_chance_line"] and "96.1%" in r["tag_allele_chance_line"]
    assert "PMID 36297516" in r["tag_allele_chance_source"] and r["tag_allele_chance_label"] == "Calculated from published data"


def test_the_page_prints_the_estimate_beside_the_indeterminate_and_marks_the_line_it_points_to():
    from report.pages.pgx import build_pgx_html
    html = build_pgx_html({"available": True, "n_genes_tested": 1, "n_actionable": 0, "per_gene": {"UGT1A1": _call("TT")},
                           "actionable_findings": [], "interactions": []})
    assert "Indeterminate" in html and "Estimated activity score" in html
    assert "pgx-rec-estimated" in html, "the recommendation the estimate points to is marked as the estimate's"
    assert "Chance one copy of this tag really carries" in html and "36297516" in html


def test_the_economics_states_why_a_tag_only_call_is_not_priced_rather_than_dropping_it():
    from econ.totals.modeled_total import EXCL_UGT1A1_TAG_ONLY, technically_unresolved_pgx
    row = {"kind": "pgx", "gene": "UGT1A1", "label": "UGT1A1 irinotecan dosing",
           "phenotype": _call("TT")["phenotype"]}
    kept, excl = technically_unresolved_pgx([row])
    assert kept == [] and len(excl) == 1
    assert excl[0]["reason"] == EXCL_UGT1A1_TAG_ONLY and "no dollar value is booked" in excl[0]["reason"]
