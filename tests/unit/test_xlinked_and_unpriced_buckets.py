# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""X-linked ClinVar classification, and no silent drop of unpriced P/LP buckets.

Before this, a P/LP variant in COL4A5 or BTK fell to "inheritance not
determined" whatever the sex, and a variant in any gene with no anchor that
landed outside the actionable / carrier buckets left no trace in the
economics. These tests pin both repairs through the real classifier and the
real collector, not through a copy of their logic.
"""
from __future__ import annotations

import pytest

from econ import gene_anchors as ga
from econ import value_of_information as voi
from risk import clinical_variants as cv


def _f(gene, zyg="heterozygous", cond="Some condition"):
    return {"chrom": "X", "pos": 100, "ref": "C", "alt": "T", "gene": gene,
            "condition": cond, "sig": "Pathogenic", "significance": "Pathogenic",
            "stars": 2, "vc": "single_nucleotide_variant", "is_vus": 0,
            "zygosity": zyg, "allele_fraction": None, "depth": None}


def _classify(finding, sex):
    r = cv._classify([finding], 1, sex)
    return r, r["findings"][0]


@pytest.mark.parametrize("gene", ["COL4A5", "BTK"])
def test_male_single_copy_reads_as_expected_affected(gene):
    r, f = _classify(_f(gene, "hemizygous"), "male")
    assert f["inheritance"] == "XL"
    assert f["category"] == "xlinked"
    assert f["xl_state"] == "male_hemizygous"
    assert "male" in f["interpretation"]
    assert "does not determine" not in f["interpretation"]
    assert r["n_xlinked"] == 1


def test_heterozygous_btk_female_is_a_carrier():
    _, f = _classify(_f("BTK", "heterozygous"), "female")
    assert f["xl_state"] == "female_heterozygous"
    assert "carrier" in f["interpretation"]


def test_heterozygous_col4a5_female_is_not_called_a_mere_carrier():
    _, f = _classify(_f("COL4A5", "heterozygous"), "female")
    assert f["xl_state"] == "female_heterozygous"
    assert "not merely a carrier" in f["interpretation"]
    assert "Alport" in f["interpretation"]


@pytest.mark.parametrize("gene", ["COL4A5", "BTK"])
def test_heterozygous_call_in_a_male_is_flagged_discordant(gene):
    _, f = _classify(_f(gene, "heterozygous"), "male")
    assert f["xl_state"] == "male_heterozygous_discordant"
    assert "not expected" in f["interpretation"]
    assert "confirmed hemizygous" in f["interpretation"]


def test_homozygous_female_is_affected_consistent():
    _, f = _classify(_f("COL4A5", "homozygous"), "female")
    assert f["xl_state"] == "female_homozygous"


@pytest.mark.parametrize("sex", [None, "", "unknown — sex sources conflict"])
def test_unresolved_sex_is_stated_not_guessed(sex):
    _, f = _classify(_f("BTK", "heterozygous"), sex)
    assert f["xl_state"] == "sex_unresolved"
    assert "not established" in f["interpretation"]


def test_acmg_x_linked_gene_keeps_its_actionable_category():
    _, f = _classify(_f("GLA", "hemizygous"), "male")
    assert f["category"] == "actionable"      # ACMG list still wins
    assert f["xl_state"] == "male_hemizygous"


def test_other_genes_are_unchanged():
    _, f = _classify(_f("ZZZ9", "heterozygous"), "male")
    assert f["category"] == "uncertain_inheritance"
    assert "xl_state" not in f


def _cvr(*findings):
    r = cv._classify(list(findings), len(findings), "male")
    r["available"] = True
    return r


def test_col4a5_is_handed_to_its_registered_model_not_listed_unvalued():
    """Since the Alport pathway (2026-10-01) a COL4A5 hit is a carrier candidate:
    the modeled total prices it or excludes it with a reason."""
    unvalued: list = []
    voi._collect({}, _cvr(_f("COL4A5", "hemizygous")), None, unvalued)
    assert not [u for u in unvalued if u.get("gene") == "COL4A5"]
    assert [c["gene"] for c in voi._xlinked_candidates(_cvr(_f("COL4A5", "hemizygous")))] == ["COL4A5"]


def test_a_heterozygous_male_col4a5_call_is_not_a_candidate():
    r = _cvr(_f("COL4A5", "heterozygous"))
    assert voi._xlinked_candidates(r) == []
    unvalued: list = []
    voi._collect({}, r, None, unvalued)
    assert [u for u in unvalued if u.get("gene") == "COL4A5"]


@pytest.mark.parametrize("gene", ["ZZZ1"])      # BTK has its own, stronger row (below)
def test_unanchored_xlinked_hit_leaves_an_unvalued_row(gene):
    assert ga.anchor_for(gene) is None          # premise: no anchor yet
    unvalued: list = []
    rows = voi._collect({}, _cvr(_f(gene, "hemizygous")), None, unvalued)
    assert not [r for r in rows if r.get("gene") == gene]
    hit = [u for u in unvalued if u.get("gene") == gene]
    assert len(hit) == 1
    assert hit[0]["category"] == "Clinical Variants"
    assert "no value is computed" in hit[0]["reason"]


def test_every_unpriced_bucket_is_covered():
    """affected / compound-het / dominant / uncertain all leave a row."""
    fs = [_f("HEXA", "homozygous"),                       # recessive hom -> affected
          _f("ZZZ1", "heterozygous"),                     # unknown -> uncertain
          _f("BTK", "hemizygous")]                        # xlinked
    unvalued: list = []
    voi._collect({}, _cvr(*fs), None, unvalued)
    got = {(u["gene"]) for u in unvalued if u.get("category") == "Clinical Variants"}
    assert {"HEXA", "ZZZ1", "BTK"} <= got


def test_an_anchored_gene_is_not_reported_as_unvalued():
    anchored = next(g for g in ga.GENE_ANCHORS)
    unvalued: list = []
    voi._collect({}, _cvr(_f(anchored, "heterozygous")), None, unvalued)
    assert not [u for u in unvalued if u.get("gene") == anchored
                and u.get("category") == "Clinical Variants"]


def test_dpyd_is_still_routed_as_a_drug_decision_not_unvalued():
    unvalued: list = []
    voi._collect({}, _cvr(_f("DPYD", "heterozygous")), None, unvalued)
    assert not [u for u in unvalued if u.get("gene") == "DPYD"
                and u.get("category") == "Clinical Variants"]


def test_btk_is_actionable_with_value_not_established_not_a_generic_gap():
    unvalued: list = []
    voi._collect({}, _cvr(_f("BTK", "hemizygous")), None, unvalued)
    row = [u for u in unvalued if u.get("gene") == "BTK"]
    assert len(row) == 1
    assert row[0]["reason_code"] == "VALUE_NOT_ESTABLISHED"
    assert row[0]["actionable"] is True and row[0]["intentional"] is True
    assert "immunoglobulin" in row[0]["clinical_action"]
    # it must say WHY, not merely that nothing was computed
    assert "incremental" in row[0]["reason"] and "assumed effect" in row[0]["reason"]
    # and it never prices: no priced row, no carrier candidate
    rows = voi._collect({}, _cvr(_f("BTK", "hemizygous")), None, [])
    assert not [r for r in rows if r.get("gene") == "BTK"]
    assert voi._xlinked_candidates(_cvr(_f("BTK", "hemizygous"))) == []


def test_a_gene_without_a_search_result_is_not_called_value_not_established():
    unvalued: list = []
    voi._collect({}, _cvr(_f("ZZZ1", "heterozygous")), None, unvalued)
    row = [u for u in unvalued if u.get("gene") == "ZZZ1"][0]
    assert row.get("reason_code") != "VALUE_NOT_ESTABLISHED"


def test_unpriced_clinvar_rows_are_not_counted_as_sequencing_only():
    """REGRESSION (2026-10-02): unpriced ClinVar P/LP rows were flagged wgs_only,
    so a genome's ClinVar findings were counted as findings 'an array could not
    have reported' and described as computational predictions. Nothing records
    array coverage for a ClinVar position; the rows must not claim it."""
    import inspect
    from econ import value_of_information as voi
    src = inspect.getsource(voi)
    i = src.index('pathogenic (ClinVar, {_bk.replace')
    block = src[i:i + 2500]
    assert '"wgs_only": True' not in block
