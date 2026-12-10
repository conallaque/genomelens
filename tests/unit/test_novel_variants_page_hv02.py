# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""HV-02 (ledger E-335): the novel-variants page renders the producer's own output.

`risk.novel_variants._classify` writes the buckets `damaging_confirmed_rare` ..., their labels and the counts `n_predicted_damaging` and the
rest; `report/pages/clinical.py::build_novel_variants_html` read a retired schema (`predicted_pathogenic_rare`, `n_predicted_pathogenic`),
so a genome with predicted-damaging variants got "No carried variant was predicted damaging" and no rows. This test feeds the page the
producer's real output, not a hand-built dict."""
from __future__ import annotations

import re

from report.pages.clinical import build_novel_variants_html
from risk import novel_variants as NV


def _finding(gene, state, *, am=0.95, splice=False, missense=1, basis="gnomAD v4 exomes"):
    return {"gene": gene, "chrom": "chr1", "pos": 1000, "ref": "A", "alt": "G", "zygosity": "heterozygous",
            "am_class": "likely_pathogenic", "am_score": am, "revel": None, "cadd_phred": None, "spliceai_delta": 0.6 if splice else None,
            "gnomad_af": 1e-5 if state == NV.CONFIRMED_RARE else None, "frequency_state": state, "frequency_basis": basis,
            "splice_hit": splice, "n_missense_hits": missense}


def _screen():
    findings = [_finding("BRCA2", NV.CONFIRMED_RARE), _finding("TTN", NV.ABSENT_FROM_GNOMAD), _finding("MYH7", NV.FREQUENCY_UNRESOLVED),
                _finding("APOB", NV.CONFIRMED_COMMON), _finding("SCN5A", NV.CONFIRMED_RARE, splice=True)]
    return NV._classify(findings, n_scanned=100, n_queried=80, gnomad_present=True, build="grch38", splice_present=True)


def _text(html):
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_page_lists_every_bucket_the_producer_filled_with_its_label_and_count():
    nv = _screen()
    assert nv["n_predicted_damaging"] == 5
    html = build_novel_variants_html(nv)
    text = _text(html)
    assert "No carried variant was predicted damaging" not in text
    assert "5 carried variants predicted damaging" in text
    for key, items in nv["buckets"].items():
        if items:
            assert f"{nv['bucket_labels'][key]} ({len(items)})" in text, key
    for gene in ("BRCA2", "TTN", "MYH7", "APOB", "SCN5A"):
        assert gene in text
    assert "1 confirmed rare in gnomAD" in text and "1 not observed in gnomAD" in text and "1 frequency not established" in text
    assert "1 common in gnomAD" in text and "1 predicted splice-disrupting" in text
    assert text.count("Research tier, not clinically supported.") == 5
    assert "gnomAD AF 1.00e-05" in text, "each row prints its evidence line"
    assert html.count('data-prov="published"') == 5, "each row's scores carry their provenance label"


def test_display_order_puts_evidenced_frequency_states_first():
    html = build_novel_variants_html(_screen())
    pos = [html.index(NV.BUCKET_LABEL[k]) for k in (NV.B_SPLICE, NV.B_RARE, NV.B_ABSENT, NV.B_UNRESOLVED, NV.B_COMMON)]
    assert pos == sorted(pos)


def test_an_empty_screen_still_says_none_and_names_what_was_screened():
    nv = NV._classify([], n_scanned=100, n_queried=80, gnomad_present=False, build="grch38")
    text = _text(build_novel_variants_html(nv))
    assert "No carried variant was predicted damaging" in text
    assert "no population-frequency database was available" in text
