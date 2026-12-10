# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7 D-A-208: the PAH and PVOD conditions printed "Cost: unpriced (no sourced US cost is attached to this finding)". The project's rule is that
everything has a cost (a US price, else converted, else a labeled default): each condition now carries a labeled annual US cost with its
source, in its description and as a line printed under each finding. The readings' own texts are genotype-keyed and stay as written (project
rule 2026-12-02), except that their stale trailing "Cost: unpriced" sentence is removed (coordinator 2026-12-03: a factual statement the
cost line contradicts). SYNTHETIC genotypes -- NOT A REAL PERSON.
"""
from __future__ import annotations

import json
from pathlib import Path

from core import provenance_labels as pl
from econ.parameters import currency
from report.gene_detection_html import build_gene_detection_html
from risk.gene_detection.detect import analyze_gene_detection, load_registry
from tests.unit.test_gene_detection_conditions import _vcf
from tests.unit.test_pah_conditions import _plp

ROOT = Path(__file__).resolve().parents[2]
WANT = round(currency.inflate_usd(12 * (14742 + 341), 2020), -2)


def test_the_condition_texts_carry_the_restated_labeled_cost():
    reg = load_registry()["conditions"]
    for cid, label in (("pah", pl.CALCULATED_FROM_PUBLISHED), ("pah_eif2ak4", pl.ESTIMATED)):
        d = reg[cid].description
        assert "unpriced" not in d.lower(), cid
        assert f"Cost: about ${WANT:,.0f} a year in {currency.TARGET_YEAR} dollars ({label}" in d and "PMID 39395085" in d, cid


STALE = " Cost: unpriced (no sourced US cost is attached to this finding)."
#: sha1 of each reading's text before (with STALE) and after: only that one trailing sentence is removed, the rest is byte-identical.
SHA1 = {("pah_plp_bmpr2", "text"): ("cb3caef71d9c73a88dc728c78c21fae3433acdc5", "07e4fd457227a804c38461bbda149354cdd9b8ee"),
        ("pah_plp_other", "text"): ("031c9faf0bf9bbc636f8b88deac6a684fa1d2c00", "f904e15494ce46f3815f1949cc2bc915f61aa21c"),
        ("pah_plp_tbx4", "text"): ("58edab077e8f89d07a3696934f1c49278957f517", "60afd84ba2fbb426c4036131825dedf807032fe6"),
        ("pah_eif2ak4_homozygous", "text"): ("085e7cc83c7776c4f5b5a3d2e71beb57b1e8b867", "1345e2322cdaa5d64ca9ef8d2c92c9a22b0e8867"),
        ("pah_eif2ak4_biallelic", "text"): ("9add7e3a632941f9354dcc690bcb4a07ca2ae823", "5781f25cef46a0194d433b1a9cb63f0664a4124c"),
        ("pah_eif2ak4_biallelic", "text_phased"): ("5bd38eb0b0693a1897dc988a408842d5ba9541cd", "4368fc96f726aba236a2cbf3c548483c8f857836")}


def test_the_readings_lose_only_the_stale_unpriced_sentence():
    import hashlib
    h = lambda s: hashlib.sha1(s.encode()).hexdigest()  # noqa: E731
    raw = json.loads((ROOT / "data" / "gene_detection" / "conditions.json").read_text(encoding="utf-8"))["conditions"]
    seen = set()
    for cid in ("pah", "pah_eif2ak4"):
        for r in raw[cid]["genotype_rules"]:
            assert "{cost:" not in json.dumps(r) and "unpriced" not in json.dumps(r).lower(), (cid, r["id"])
            for field in ("text", "text_phased"):
                if (r["id"], field) in SHA1:
                    old, new = SHA1[(r["id"], field)]
                    assert h(r[field]) == new and h(r[field] + STALE) == old, (r["id"], field)
                    seen.add((r["id"], field))
    assert seen == set(SHA1)


def test_a_finding_prints_the_cost_line(tmp_path):
    vcf = _vcf(tmp_path, (_plp("BMPR2", "pulmonary hypertension, primary, 1"), "0/1"))
    res = analyze_gene_detection(vcf, "grch38", assay_scope="WGS", inferred_sex="female", clinvar_table=None, mask=None, conditions=["pah"])
    c = res["conditions"]["pah"]
    assert c["cost"]["value"] == WANT and c["cost"]["label"] == pl.CALCULATED_FROM_PUBLISHED and c["cost"]["pmids"] == ["39395085"]
    h = build_gene_detection_html(res)
    assert h.count('class="gd-cost"') == 1 and f"about ${WANT:,.0f} a year" in h


def test_the_pinned_restated_figure_is_the_cpi_index_s():
    d = json.loads((ROOT / "data" / "gene_detection" / "condition_costs.json").read_text(encoding="utf-8"))["pah"]
    assert d["annual"] == WANT and d["price_year"] == currency.TARGET_YEAR
    assert round(currency.inflate_usd(12 * (d["pppm_payer"] + d["pppm_oop"]), d["source_price_year"]), -2) == d["annual"]
