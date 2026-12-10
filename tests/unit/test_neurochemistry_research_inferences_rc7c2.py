# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""RC7c2: published OXTR and FKBP5 inferences, each labeled, cited with a pooled effect size and a replication status, in no total, with no dose, drug or occupation.

The project's 12-04 rule is to leave the cognitive panel as it was: no COMT, BDNF or DRD2 research inference is added, and the existing COMT, DRD4, 5-HTTLPR and TPH2 output is byte-identical to the one before this work (the last test pins it)."""
from __future__ import annotations

import json
import pathlib
import re

import pandas as pd
import pytest

from report.pages.wellness import build_neurochemistry_html
from tests.unit.test_neurochemistry import _df
from wellness import neurochemistry as nc

_ALL = {"rs53576": "GG", "rs1360780": "CT", "rs4680": "GA", "rs6265": "CT", "rs1800497": "GA"}


def _ri(o):
    return nc.analyze_neurochemistry(_df(o))["composite"]["research_inferences"]


def test_two_loci_each_labeled_cited_and_out_of_totals():
    r = _ri(_ALL)
    assert [e["rsid"] for e in r] == ["rs53576", "rs1360780"]
    for e in r:
        assert e["text"].startswith("Estimated (research"), e["gene"]
        assert "in no total" in e["text"] and e["in_totals"] is False
        assert re.search(r"PMID \d{7,8}", e["citation"]), e["gene"]
        assert "Replication:" in e["text"], e["gene"]


def test_no_cognitive_panel_gene_gets_a_research_inference():
    assert not any(e["gene"] in ("COMT", "BDNF", "DRD2/ANKK1", "DRD4", "SLC6A4", "TPH2") for e in _ri(_ALL))


def test_failed_replications_are_stated_not_hidden():
    t = {e["gene"]: e["text"] for e in _ri(_ALL)}
    assert "did not differ from zero" in t["OXTR"] and "unconfirmed" in t["OXTR"]
    assert "did not reach significance" in t["FKBP5"]


def test_the_effect_sizes_are_the_papers_printed_figures():
    t = {e["gene"]: e["text"] for e in _ri(_ALL)}
    assert "d = 0.11" in t["OXTR"] and "odds ratio 1.10" in t["FKBP5"]


@pytest.mark.parametrize("o", [_ALL, {"rs53576": "AA", "rs1360780": "TT"}])
def test_no_dose_drug_or_occupation(o):
    blob = " ".join(e["text"] for e in _ri(o)).lower()
    assert not re.search(r"\d\s?(mg|mcg|ml)\b", blob)
    for banned in ("methylphenidate", "amphetamine", "sertraline", "fluoxetine", "naltrexone", "you should", "we recommend", "entrepreneur", "surgeon", "career"):
        assert banned not in blob, banned


def test_an_untyped_locus_gives_no_entry_and_chronotype_genes_are_not_added():
    assert [e["gene"] for e in _ri({"rs53576": "GG"})] == ["OXTR"]
    assert not any(e["gene"] in ("CLOCK", "PER3") for e in _ri(_ALL))


def test_the_report_prints_them():
    html = build_neurochemistry_html(nc.analyze_neurochemistry(_df(_ALL)))
    assert "Published research inferences" in html and "PMID 26121678" in html


def test_the_cognitive_panel_output_is_byte_identical_to_before_this_work():
    """COMT, DRD4, 5-HTTLPR (SLC6A4) and TPH2 findings, and the composite lines that read the COMT class, against a snapshot taken from the module before the work."""
    snap = json.loads((pathlib.Path(__file__).resolve().parents[1] / "fixtures" / "neurochemistry_cognitive_panel_base_2026-12-04.json").read_text())
    genes = {"COMT", "DRD4", "SLC6A4", "TPH2"}
    for case in snap:
        r = nc.analyze_neurochemistry(pd.DataFrame({"genotype": case["genotypes"]}))
        now_f = [f for f in r["findings"] if f["gene"] in genes]
        assert json.dumps(now_f, sort_keys=True, default=str) == json.dumps(case["findings"], sort_keys=True, default=str), case["genotypes"]
        now_c = {k: v for k, v in r["composite"].items() if k in case["composite"]}
        assert json.dumps(now_c, sort_keys=True, default=str) == json.dumps(case["composite"], sort_keys=True, default=str), case["genotypes"]
