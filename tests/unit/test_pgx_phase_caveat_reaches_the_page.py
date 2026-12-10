# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""An unresolved phase reaches the page, with the published chance of the rarer reading (E-273, S0).

`pgx/core.py` has long computed, for a TPMT genome heterozygous at BOTH A154T and Y240C, the sentence "presumed
*1/*3A ... *3B/*3C in trans (poor metabolizer) cannot be excluded without phase; confirm before a thiopurine is
dosed", and assembled it onto the gene result as `phase_caveat`. Nothing rendered it: `git grep phase_caveat` found
it only in `pgx/core.py` and its own unit test. So the card reported an Intermediate Metabolizer and never told the
reader a POOR metabolizer could not be excluded -- the reading that decides an azathioprine, mercaptopurine or
thioguanine dose, which differs about tenfold between them. Found by the sweep that E-272 prompted.

The chance is Hardy-Weinberg on CPIC's own allele frequencies (`data/cpic_cc0/allele_frequencies.json`): the two
readings are 2.f(*1).f(*3A) and 2.f(*3B).f(*3C). A group where CPIC records a zero for *3B is reported as unobserved,
not as certainty, because a zero there means the allele was not seen in the samples behind the table.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The genotypes are hand-written; no genome is read.
"""
from __future__ import annotations

import json
import re
from pathlib import Path

import pandas as pd

import pgx.core as pc
from pgx.frequencies import phase_chance
from report.pages.pgx import build_pgx_html
from report.pages.pgx_compact import build_pgx_compact_table_html

A154T, Y240C = "rs1800460", "rs1142345"
FREQ = json.loads((Path(__file__).resolve().parents[2] / "data/cpic_cc0/allele_frequencies.json").read_text())["genes"]["TPMT"]


def _call(a154t: str, y240c: str) -> dict:
    return pc._analyze_gene("TPMT", pc.GENES["TPMT"], pd.DataFrame.from_dict(
        {A154T: {"genotype": a154t}, Y240C: {"genotype": y240c}}, orient="index"))


def _payload(result: dict) -> dict:
    return {"available": True, "n_genes_tested": 1, "n_actionable": 0, "per_gene": {"TPMT": result},
            "actionable_findings": [], "interactions": []}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_unphased_pair_still_reports_intermediate_and_still_computes_the_caveat():
    r = _call("CT", "TC")
    assert r["phenotype_code"] == "IM" and "cannot be excluded" in r["phase_caveat"]
    assert "poor metabolizer" in r["phase_caveat"].lower() and "thiopurine" in r["phase_caveat"]


def test_the_page_says_a_poor_metabolizer_cannot_be_excluded():
    text = _text(build_pgx_html(_payload(_call("CT", "TC"))))
    assert "Phase not resolved" in text, "the caveat was computed and never rendered; that was the defect"
    assert "cannot be excluded without phase" in text and "poor metabolizer" in text.lower()
    assert "confirm before a thiopurine is dosed" in text


def test_the_published_chance_of_the_rarer_reading_is_shown_labeled_and_cited():
    r = _call("CT", "TC")
    chance = r["phase_chance"]
    # The arithmetic, against CPIC's own table: f(*1).f(*3A) against f(*3B).f(*3C).
    for group, one_in in chance.items():
        f = {a: FREQ[a]["frequency"][group] for a in ("*1", "*3A", "*3B", "*3C")}
        cis, trans = f["*1"] * f["*3A"], f["*3B"] * f["*3C"]
        assert one_in == round((cis + trans) / trans), group
    assert chance["Central/South Asian"] == 215 and chance["European"] == 2314
    text = _text(build_pgx_html(_payload(r)))
    assert "about 1 in 215 in Central/South Asian ancestry" in text and "1 in 2,835" in text
    assert "Calculated from published data" in text and "CPIC allele frequency tables" in text


def test_a_group_with_no_published_trans_allele_is_unobserved_not_certain():
    r = _call("CT", "TC")
    assert set(r["phase_chance_unobserved"]) == {"African American/Afro-Caribbean", "East Asian", "Sub-Saharan African"}
    assert all(FREQ["*3B"]["frequency"][g] == 0.0 for g in r["phase_chance_unobserved"])
    assert "unobserved rather than impossible" in r["phase_chance_line"]
    assert "100%" not in r["phase_chance_line"], "a zero frequency is not certainty"


def test_the_compact_edition_carries_the_caveat_too():
    text = _text(build_pgx_compact_table_html(_payload(_call("CT", "TC"))))
    assert "Phase not resolved" in text and "cannot be excluded" in text and "1 in 215" in text


def test_a_genome_whose_phase_is_not_in_question_gains_nothing():
    for a154t, y240c in (("CC", "TC"), ("CC", "TT"), ("CC", "CC")):
        r = _call(a154t, y240c)
        assert not r["phase_caveat"] and "phase_chance_line" not in r
        assert "Phase not resolved" not in build_pgx_html(_payload(r))


def test_the_chance_is_empty_for_a_pair_with_no_published_readings():
    assert phase_chance("TPMT", "rs1142345") == {} and phase_chance("CYP2C19", A154T) == {}
