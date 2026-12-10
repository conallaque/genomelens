# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""A copy whose activity was withdrawn says so on the page, and the score's arithmetic adds up (E-272).

E-336 made a CYP2C19 `*2/*17` read Intermediate: CPIC's diplotype table calls one increased-function plus one
no-function allele an Intermediate Metabolizer, so the `*17` copy adds nothing. The rule wrote `masked_note` saying
why and nothing rendered it, so the card printed a called increased-function allele at impact 0 beside a score the
reader could not reproduce -- 2.0 - 1.0 + 0.5 is 1.5, the card said 1.0. Lane C's audit of batches 15 to 19 found a
real genome with the genotype (hu9532BC, one of the 50), which is what makes the silent drop reachable.

SYNTHETIC TEST FIXTURE -- NOT A REAL PERSON. The genotypes below are hand-written to carry the same diplotype; no
genome is read.
"""
from __future__ import annotations

import re

import pandas as pd
import pytest

import pgx.core as pc
from report.pages.pgx import build_pgx_html
from report.pages.pgx_compact import build_pgx_compact_table_html

STAR2, STAR17 = "rs4244285", "rs12248560"


def _call(star2: str, star17: str) -> dict:
    return pc._analyze_gene("CYP2C19", pc.GENES["CYP2C19"], pd.DataFrame.from_dict(
        {STAR2: {"genotype": star2}, STAR17: {"genotype": star17}}, orient="index"))


def _payload(result: dict) -> dict:
    return {"available": True, "n_genes_tested": 1, "n_actionable": 0, "per_gene": {"CYP2C19": result},
            "actionable_findings": [], "interactions": []}


def _text(html: str) -> str:
    return re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", html))


def test_the_withdrawn_copy_keeps_its_dose_and_carries_the_reason():
    r = _call("GA", "CT")                                   # the *2/*17 diplotype, as hu9532BC carries it
    c17 = next(c for c in r["variant_calls"] if c["rsid"] == STAR17)
    assert c17["dosage"] == 1 and c17["applied_impact"] == 0.0
    assert c17["masked_impact"] == pytest.approx(0.5), "what was withdrawn is kept, so the page can print it"
    assert "CPIC" in c17["masked_note"]


def test_the_score_line_reconstructs_the_arithmetic_a_reader_can_check():
    r = _call("GA", "CT")
    assert r["activity_score"] == pytest.approx(1.0)
    line = r["masked_activity_line"]
    for part in ("Activity score 1.0", "baseline 2.0", "-1.0 for *2 (rs4244285)", "+0.5 for *17 (rs12248560) withdrawn"):
        assert part in line, f"{part!r} missing from {line!r}"
    assert r["masked_activity_label"] == "Calculated from published data"
    assert "does not offset" in r["masked_activity_basis"] and "proxy" in r["masked_activity_basis"]
    assert "diplotype" in r["masked_activity_source"] and "2026-11-30" in r["masked_activity_source"]


def test_the_page_prints_the_reason_and_the_arithmetic_not_a_bare_zero():
    html = build_pgx_html(_payload(_call("GA", "CT")))
    text = _text(html)
    assert "Activity score 1.0: baseline 2.0, -1.0 for *2 (rs4244285), +0.5 for *17 (rs12248560) withdrawn." in text
    assert "Adds nothing to the score" in text and "Intermediate Metabolizer" in text
    assert "Calculated from published data" in text and "api.cpicpgx.org" in text
    assert 'class="pgx-masked"' in html, "the withdrawn copy's row says so beside it, not only in the score line"
    assert 'title="' not in html.split('pgx-masked')[1].split("</tr>")[0], "readable without hover"


def test_the_compact_edition_carries_it_too():
    text = _text(build_pgx_compact_table_html(_payload(_call("GA", "CT"))))
    assert "Activity score 1.0" in text and "withdrawn" in text and "Calculated from published data" in text


def test_a_genome_with_no_masked_copy_gains_no_line():
    for star2, star17, want in (("GG", "CT", "Rapid"), ("GG", "CC", "Normal"), ("GA", "CC", "Intermediate")):
        r = _call(star2, star17)
        assert want in r["phenotype"]
        assert "masked_activity_line" not in r, f"{star2}/{star17} masks nothing"
        assert not any(c.get("masked_note") for c in r["variant_calls"])
        assert "pgx-masked" not in build_pgx_html(_payload(r))


def test_the_star17_row_text_is_not_contradicted_by_the_score():
    # It read "Increased-function. ~21% European frequency." while the card showed the copy contributing nothing.
    v = next(v for v in pc.GENES["CYP2C19"]["variants"] if v["rsid"] == STAR17)
    assert "Increased function on its own" in v["notes"] and "adds nothing to the score" in v["notes"]
