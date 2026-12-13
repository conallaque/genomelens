# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC9 (exceed-plan item 2): the HLA drug-gene calls from the T1K typing reach the drug rows, labeled, with a stated confidence floor and the tag beside them; no recommendation string changes."""
from __future__ import annotations

import hashlib

from core.hla_t1k import HlaAllele, HlaTyping, hla_input_from_typing
from pgx import hla_drug_rows as H
from pgx.medications import lookup_medication


def _typing(genes: dict) -> dict:
    ht = HlaTyping("called", genes={g: (HlaAllele(a, q1, 1.0), HlaAllele(b, q2, 1.0)) for g, (a, q1, b, q2) in genes.items()}, provenance={"tag": "v1.0.10"})
    return hla_input_from_typing(ht)


def _row(rows, allele):
    return next(r for r in rows if r["allele"] == allele)


def test_a_confidently_typed_carrier_is_carried_and_shows_the_existing_clinical_text():
    t = _typing({"HLA-B": ("B*15:02", 5.0, "B*40:01", 5.0), "HLA-A": ("A*02:01", 5.0, "A*24:02", 5.0)})
    r = _row(H.build(t), "HLA-B*15:02")
    assert r["state"] == "carried" and r["copies"] == 1 and r["label"] == "direct typing from reads (T1K)"
    assert r["typed_alleles"] == ["B*15:02", "B*40:01"] and "quality above 0" in r["confidence"]
    from pgx.hla import HLA_TAGS
    assert r["recommendation"] == " ".join(x for _, x in next(d for d in HLA_TAGS if d["allele"] == "HLA-B*15:02")["clinical"])


def test_a_confidently_typed_non_carrier_is_not_carried():
    t = _typing({"HLA-B": ("B*07:02", 5.0, "B*40:01", 5.0), "HLA-A": ("A*02:01", 5.0, "A*24:02", 5.0)})
    rows = H.build(t)
    for a in ("HLA-B*15:02", "HLA-B*58:01", "HLA-B*57:01", "HLA-A*31:01"):
        r = _row(rows, a)
        assert r["state"] == "not_carried" and r["recommendation"] is None, a


def test_a_gene_typed_below_the_floor_is_not_determined_never_not_carried():
    t = _typing({"HLA-B": ("B*07:02", 5.0, "B*40:01", 0.0), "HLA-A": ("A*02:01", 5.0, "A*24:02", 5.0)})
    assert t["typed_not_confident"] == ["HLA-B"]
    for a in ("HLA-B*15:02", "HLA-B*58:01", "HLA-B*57:01"):
        r = _row(H.build(t), a)
        assert r["state"] == "not_determined" and "not determined from reads" in r["reason"] and r["state"] != "not_carried", a
    assert _row(H.build(t), "HLA-A*31:01")["state"] == "not_carried"


def test_a_gene_the_typing_did_not_cover_and_no_typing_at_all_are_not_determined():
    t = _typing({"HLA-A": ("A*02:01", 5.0, "A*24:02", 5.0)})
    assert _row(H.build(t), "HLA-B*58:01")["state"] == "not_determined"
    assert H.build(None) == []
    r = H._row("HLA-B*58:01", {"method": "tag"}, None)
    assert r["state"] == "not_determined"


def test_a_null_allele_is_not_a_carrier():
    t = _typing({"HLA-B": ("B*15:02N", 5.0, "B*40:01", 5.0)})
    assert _row(H.build(t), "HLA-B*15:02")["state"] == "not_carried"


def test_a_disagreement_with_the_tag_shows_both_and_is_flagged():
    t = _typing({"HLA-B": ("B*07:02", 5.0, "B*40:01", 5.0)})
    r = _row(H.build(t, {"HLA-B*57:01": "carried"}), "HLA-B*57:01")
    assert r["state"] == "not_carried" and r["tag_result"] == "carried" and r["disagrees_with_tag"] is True
    assert "tag SNP says carried" in r["flag"] and "direct typing says not carried" in r["flag"]
    agree = _row(H.build(t, {"HLA-B*57:01": "not_carried"}), "HLA-B*57:01")
    assert agree["disagrees_with_tag"] is False and "flag" not in agree


def test_an_allele_with_no_tag_says_so_and_cannot_disagree():
    t = _typing({"HLA-B": ("B*15:02", 5.0, "B*40:01", 5.0)})
    r = _row(H.build(t), "HLA-B*15:02")
    assert r["tag_exists"] is False and r["tag_result"] is None and r["disagrees_with_tag"] is False


def test_the_medication_lookup_carries_the_call_and_adds_no_recommendation_text():
    t = _typing({"HLA-B": ("B*15:02", 5.0, "B*40:01", 5.0)})
    pgx = {"per_gene": {}, "hla_drug_calls": H.build(t)}
    f = lookup_medication("carbamazepine", pgx)["findings"][0]
    assert f["gene"] == "HLA-B*15:02" and f["hla_direct_call"]["state"] == "carried" and f["recommendation"] is None
    plain = lookup_medication("carbamazepine", {"per_gene": {}})["findings"][0]
    assert "hla_direct_call" not in plain and plain["pathway_note"] == f["pathway_note"]


def test_the_report_block_labels_each_row_and_prints_the_pointer_only_for_a_carrier():
    from report.pages.pgx import build_hla_drug_calls_html
    t = _typing({"HLA-B": ("B*15:02", 5.0, "B*40:01", 5.0), "HLA-A": ("A*02:01", 5.0, "A*24:02", 0.0)})
    html = build_hla_drug_calls_html({"hla_drug_calls": H.build(t)})
    assert html.count("direct typing from reads (T1K)") == 4 and "Not determined from reads" in html and "Carried" in html
    # DRUG-HIDE-01: the carrier's existing clinical text prints as the pointer to the guideline (core/pgx_display_policy.py), once
    assert "DIRECT HLA TYPING is required" not in html and build_hla_drug_calls_html({}) == ""
    assert html.count("See the CPIC guideline for this drug and phenotype (cpicpgx.org).") == 1


def test_every_recommendation_and_clinical_string_is_unchanged():
    """The strings the drug rows print are the allele table's, the CPIC gene tables' and the medication table's own: this work only reads them. Digests taken before the work pin all three."""
    import json

    from pgx.core import GENES
    from pgx.hla import HLA_TAGS
    from pgx.medications import DRUG_GENES
    blob = "\n".join(f"{d['allele']}|{h}|{t}" for d in HLA_TAGS for h, t in d.get("clinical", []) if d["allele"] in H.ALLELES)
    assert hashlib.sha256(blob.encode()).hexdigest() == "d80c83cc7145d05297253be54aa4e199f403c03a43ecd2817163c6b6a07bf88e"
    recs = json.dumps({g: v.get("drug_recs") for g, v in GENES.items()}, sort_keys=True, default=str)
    assert hashlib.sha256(recs.encode()).hexdigest() == "b84d93a549a14f719123738cfb7988cfeb7795cd8d2cec6c010bd0d86fc28bfd"
    assert hashlib.sha256(json.dumps(DRUG_GENES, sort_keys=True).encode()).hexdigest() == "1b234351ebed42710fd0a80f9da932fd5bbb381d9e5ace0d1c6cf1fc5fb35815"


def test_a_typed_row_prints_its_validation_basis_and_the_ancestry_caveat_where_it_applies():
    from report.pages.pgx import build_hla_drug_calls_html
    t = _typing({"HLA-B": ("B*07:02", 5.0, "B*40:01", 5.0), "HLA-A": ("A*02:01", 5.0, "A*24:02", 0.0)})
    rows = H.build(t)
    assert "20 public 1000 Genomes carriers" in _row(rows, "HLA-B*58:01")["validation"] and "East Asian" not in _row(rows, "HLA-B*58:01")["validation"]
    assert "Only 2 of the 20 carriers were of East Asian ancestry" in _row(rows, "HLA-B*57:01")["validation"]
    assert H.validation_note("HLA-A*31:01").count("Only 3 of the 20 carriers were of East Asian ancestry") == 1
    assert "validation" not in next(r for r in rows if r["state"] == "not_determined")
    html = build_hla_drug_calls_html({"hla_drug_calls": rows})
    assert "<small>Validated on 20 public 1000 Genomes carriers" in html and "computed from exome data" in html
