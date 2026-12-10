# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC2b: an expected-burden figure for a ClinVar pathogenic finding in a gene with no model (econ/totals/unanchored_variants.py).

THE RULE: inheritance decides. A recessive carrier is never priced as affected; mixed or unknown inheritance is a range; Limited or unclassified
genes are labeled as such."""
from __future__ import annotations

import json

import pytest

from core import provenance_labels as pl
from econ.totals import row_estimates as re_
from econ.totals import unanchored_variants as uv

WTP = 118_891.36
DEFAULTS = json.loads(uv.DEFAULTS_PATH.read_text(encoding="utf-8"))


def _t(**genes):
    def rel(moi, cls="Definitive"):
        return {"disease": "d", "mondo": "MONDO:1", "moi": moi, "classification": cls, "date": "2024-01-01"}
    return {"source": "ClinGen test", "genes": {g: [rel(m, c) for m, c in (v if isinstance(v, list) else [v])] for g, v in genes.items()}}


TABLE = _t(DOM=("AD", "Definitive"), REC=("AR", "Definitive"), XLG=("XL", "Strong"), LIM=("AD", "Limited"), BOTH=[("AD", "Moderate"), ("AR", "Definitive")],
           UND=("UD", "Definitive"), MTG=("MT", "Definitive"))


def test_a_dominant_gene_gets_the_expected_burden_labeled_estimated():
    e = uv.estimate("DOM", TABLE, DEFAULTS, WTP)
    assert e["label"] == pl.CALCULATED_FROM_PUBLISHED and e["value_usd"] == pytest.approx(uv.burden(DEFAULTS, WTP, "dominant"), abs=0.01) and e["value_usd"] > 0
    assert "Not in any total" in e["basis"] and "no action is attached" in e["basis"] and e["flag"]


def test_a_recessive_carrier_is_never_priced_as_affected():
    e = uv.estimate("REC", TABLE, DEFAULTS, WTP)
    assert e["value_usd"] == 0.0 and "zero as a carrier of one copy" in e["text"] and "only with two pathogenic copies" in e["text"]


def test_an_x_linked_gene_prices_a_man_and_not_a_woman():
    e = uv.estimate("XLG", TABLE, DEFAULTS, WTP)
    assert e["value_usd"] == pytest.approx(uv.burden(DEFAULTS, WTP, "x_linked_male"), abs=0.01)
    assert "for a man" in e["text"] and "a woman with one copy is a carrier (zero" in e["text"] and "range from zero" in e["text"]


def test_a_gene_with_a_dominant_and_a_recessive_disease_says_both():
    e = uv.estimate("BOTH", TABLE, DEFAULTS, WTP)
    assert "two pathogenic copies" in e["text"] and "range from zero" in e["text"]


def test_limited_undetermined_and_unlisted_genes_are_labeled_not_priced_as_affected():
    lim = uv.estimate("LIM", TABLE, DEFAULTS, WTP)
    assert lim["label"] == pl.ESTIMATED and "Limited" in lim["text"] and lim["flag"] == "ClinGen: Limited evidence only"
    und = uv.estimate("UND", TABLE, DEFAULTS, WTP)
    assert und["value_usd"] is None and "undetermined" in und["text"]
    nc = uv.estimate("ZZZ9", TABLE, DEFAULTS, WTP)
    assert nc["flag"] == "not curated by ClinGen" and "zero (a recessive gene" in nc["text"] and nc["value_usd"] == pytest.approx(uv.burden(DEFAULTS, WTP, "dominant"), abs=0.01)


def test_a_limited_gene_carries_a_labeled_estimate_scaled_down_for_its_evidence_and_a_paralog_locus_is_flagged_d_a_101():
    """D-A-101 (coordinator, 2026-12-02): "estimate, don't refuse". A gene ClinGen classes Limited printed no figure while an uncurated gene printed
    the dominant-class ceiling. The Limited gene now carries an Estimated figure, the burden weighted down for how little evidence supports it; the
    uncurated gene keeps its labeled range (the 2026-12-01 ruling); a T-cell-receptor, immunoglobulin or other paralog locus keeps the range under a
    flag that a call there is more likely a mapping artifact."""
    top = uv.burden(DEFAULTS, WTP, "dominant")
    lim = uv.estimate("LIM", TABLE, DEFAULTS, WTP)
    assert lim["value_usd"] == pytest.approx(top * uv.LIMITED_WEIGHT, abs=0.01) and 0 < lim["value_usd"] < top
    assert "assumption" in lim["basis"] and "Not in any total" in lim["basis"]
    for gene in ("TRGV9", "TRAV12-1", "IGHV3-23", "IGKV1-5", "TRBC2"):
        e = uv.estimate(gene, TABLE, DEFAULTS, WTP)
        assert e["flag"] == "likely mapping artifact" and "mapping artifact" in e["text"] and e["value_usd"] == pytest.approx(top, abs=0.01), gene
    assert uv.estimate("TRIM28", TABLE, DEFAULTS, WTP)["flag"] == "not curated by ClinGen"          # a gene that only begins with TR is not a TR locus


def test_the_rows_gene_comes_from_its_own_name_only():
    assert uv.gene_of({"finding": "PRSS1 pathogenic (ClinVar, uncertain inheritance)"}) == "PRSS1"
    assert uv.gene_of({"finding": "MT-ND5 pathogenic (ClinVar)"}) == "MT-ND5"
    assert uv.gene_of({"finding": "CFTR carrier — heterozygote health"}) is None


def test_the_defaults_are_labeled_cited_and_inside_their_ranges():
    for k in ("annual_medical_cost_usd", "years_of_illness", "utility_decrement"):
        v = DEFAULTS[k]
        assert v["label"] in ("Published", "Estimated") and v["source"] and v["range"][0] <= v["value"] <= v["range"][1], k
    for k, v in DEFAULTS["penetrance"].items():
        assert v["label"] == "Estimated" and v["source"] and v["range"][0] <= v["value"] <= v["range"][1], k
    assert "PMID 35414039" in DEFAULTS["annual_medical_cost_usd"]["source"]


def test_the_figure_is_restated_to_2026_dollars():
    from econ.parameters import currency as c
    d = json.loads(json.dumps(DEFAULTS))
    one = uv.burden(d, 0.0, "dominant")
    a = uv.annuity(d["years_of_illness"]["value"], d["discount_rate"])
    assert one == pytest.approx(d["penetrance"]["dominant"]["value"] * float(c.usd(d["annual_medical_cost_usd"]["value"], 2019)) * a)
    assert one > d["penetrance"]["dominant"]["value"] * d["annual_medical_cost_usd"]["value"] * a      # a price index above 1


def test_the_inheritance_table_is_reproducible_from_its_named_source():
    import hashlib

    from tools.builders import build_gene_inheritance as b
    t = json.loads(uv.INHERITANCE_PATH.read_text(encoding="utf-8"))
    assert t["sha256"] == hashlib.sha256(b.SRC.read_bytes()).hexdigest() and t["license"] == "CC0 1.0"
    assert t["genes_n"] == len(t["genes"]) and t["genes"]["PRSS1"] and all(r["classification"] in b.SUPPORTED for rs in t["genes"].values() for r in rs)


def test_the_estimate_reaches_only_an_unanchored_pathogenic_row_and_moves_no_total():
    out = re_.shown_for({"finding": "PRSS1 pathogenic (ClinVar, uncertain inheritance)"}, [], WTP)
    assert [x["estimate"] for x in out] == ["unanchored_variant"]
    assert [x["estimate"] for x in re_.shown_for({"finding": "HFE carrier — heterozygote health"}, [], WTP)] == ["carrier_health"]
    assert not re_.shown_for({"finding": "Telomere length"}, [], WTP)
    assert [x["estimate"] for x in re_.shown_for({"finding": "Nonsyndromic Cleft Lip / Palate carrier -- uncertain"}, [], WTP)] == ["modifier_allele"]


def test_a_recessive_gene_carrier_row_is_zero_and_a_trait_prediction_is_not_a_condition():
    c = uv.carrier_or_trait({"finding": "CFTR carrier — heterozygote health"}, TABLE)
    assert c["value_usd"] == 0.0 and c["label"] == pl.CALCULATED_FROM_PUBLISHED and "two copies" in c["text"] and "Not in any total" in c["basis"]
    t = uv.carrier_or_trait({"finding": "Lipoprotein extreme prediction"}, TABLE)
    assert t["value_usd"] == 0.0 and "not a condition" in t["text"]
    assert uv.carrier_or_trait({"finding": "PRSS1 pathogenic (ClinVar)"}, TABLE) is None


def test_a_wellness_genetics_row_is_not_a_condition():
    e = uv.carrier_or_trait({"finding": "Oxidative Stress Defense — Reduced antioxidant enzyme efficiency", "category": "Wellness Genetics"}, TABLE)
    assert e["value_usd"] == 0.0 and e["label"] == pl.CALCULATED_FROM_PUBLISHED and "not a condition" in e["text"] and "Not in any total" in e["basis"]
    assert uv.carrier_or_trait({"finding": "Sleep depth", "category": "Pharmacogenomics"}, TABLE) is None


def test_a_research_tier_gene_gets_no_money_whatever_its_inheritance():
    e = uv.estimate("POT1", TABLE, DEFAULTS, WTP)
    assert e["value_usd"] is None and "research tier" in e["text"] and "No figure" in e["text"]


def test_a_rare_disease_row_reads_the_calls_zygosity_e23():
    """E-23: the row said "FLAG: the person's own zygosity is not read here" and printed one range for every call, though the report has the call's
    zygosity. With it, the applicable figure is the value and the other is context: one copy of a recessive gene is a carrier (zero), two copies
    carry the recessive burden; one copy of a dominant gene carries the dominant burden; a man's one X carries the X-linked burden."""
    dom, rec, xl = (uv.burden(DEFAULTS, WTP, k) for k in ("dominant", "recessive_two_copies", "x_linked_male"))
    het, hom = uv.estimate("REC", TABLE, DEFAULTS, WTP, zygosity="heterozygous"), uv.estimate("REC", TABLE, DEFAULTS, WTP, zygosity="homozygous")
    assert het["value_usd"] == 0.0 and "one copy" in het["text"] and "carrier" in het["text"] and "not read here" not in het["basis"]
    assert hom["value_usd"] == pytest.approx(rec, abs=0.01) and "two copies" in hom["text"]
    assert uv.estimate("DOM", TABLE, DEFAULTS, WTP, zygosity="heterozygous")["value_usd"] == pytest.approx(dom, abs=0.01)
    assert uv.estimate("XLG", TABLE, DEFAULTS, WTP, zygosity="hemizygous")["value_usd"] == pytest.approx(xl, abs=0.01)
    assert uv.estimate("XLG", TABLE, DEFAULTS, WTP, zygosity="heterozygous")["value_usd"] == 0.0
    both_het = uv.estimate("BOTH", TABLE, DEFAULTS, WTP, zygosity="heterozygous")
    both_hom = uv.estimate("BOTH", TABLE, DEFAULTS, WTP, zygosity="homozygous")
    assert both_het["value_usd"] == pytest.approx(dom, abs=0.01) and both_hom["value_usd"] == pytest.approx(max(dom, rec), abs=0.01)
    unread = uv.estimate("REC", TABLE, DEFAULTS, WTP)                                   # no zygosity: the range, as before
    assert unread["value_usd"] == 0.0 and "zygosity is not read here" in unread["basis"]
    assert uv.estimate("REC", TABLE, DEFAULTS, WTP, zygosity="homozygous")["label"] == pl.CALCULATED_FROM_PUBLISHED


def test_zygosity_travels_from_the_clinvar_row_to_the_payload_finding_and_the_rare_disease_figure_e23(monkeypatch):
    """E-23 on the payload shape: the unvalued ClinVar finding the value-of-information model records carries the call's zygosity into
    `FindingEconomics`, the projected row reads it, and the shown figure is the one for the person's copies."""
    from econ.totals import projected_value as pv
    from report.payload import FindingEconomics
    monkeypatch.setattr(uv, "_load", lambda p: TABLE if p == uv.INHERITANCE_PATH else DEFAULTS)
    het = FindingEconomics(finding_id="REC pathogenic (ClinVar, affected)", display_name="REC pathogenic (ClinVar, affected)", is_monetized=False, zygosity="heterozygous")
    hom = FindingEconomics(finding_id="REC pathogenic (ClinVar, affected)", display_name="REC pathogenic (ClinVar, affected)", is_monetized=False, zygosity="homozygous")
    mt = {"wtp": WTP}
    texts = {}
    for name, f in (("het", het), ("hom", hom)):
        out = pv.projected_values({"findings_with_economics": []}, mt, findings=[f])
        (entry,) = [e for e in out["entries"] if "REC" in e["finding"]]
        texts[name] = " ".join(v["text"] for v in entry.get("shown_values") or ())
    assert "Your call is one copy: a carrier of one copy of a recessive or X-linked gene: zero" in texts["het"]
    assert "Your call is two copies: about $" in texts["hom"] and texts["het"] != texts["hom"]


def test_the_value_of_information_model_records_the_calls_zygosity_on_its_unvalued_clinvar_row_e23():
    from econ.voi.value_of_information import _log_clinvar_unpriced
    unvalued: list = []
    _log_clinvar_unpriced({"uncertain_inheritance": [{"gene": "GP9", "zygosity": "homozygous"}, {"gene": "PRSS1", "zygosity": "heterozygous"}]},
                          set(), unvalued)
    assert {u["gene"]: u["zygosity"] for u in unvalued} == {"GP9": "homozygous", "PRSS1": "heterozygous"}
