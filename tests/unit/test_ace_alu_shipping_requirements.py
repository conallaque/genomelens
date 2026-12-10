# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The coordinator's shipping requirements for the ACE I/D caller (2026-12-03): the label, the posteriors, the called frequencies, the 95% rule, and the unchanged advice text.

  label     "Estimated (genotype posterior from junction reads; validated 15/15 against HGSVC2 long-read phased genotypes)"
  printed   the posterior of all three genotypes, and the I-allele frequencies as "called in 60 1000G genomes", not as published figures
  95% rule  at or above 95% the genotype is COUNTED for the curated row (the advice text is the row's own and is not touched); below it the row stays a no-call, shows the posteriors and says a laboratory assay settles it
  record    the validation file records the phase-3 MEI discordance and its cause
"""
from __future__ import annotations

import json
from pathlib import Path

import pandas as pd

from analyze import tier1_lookup
from core.ace_alu import CALLED_FREQUENCIES_TEXT, LABEL_DETAIL
from core.indel_no_call_estimates import estimate_text
from core.tier1_reads import read_genotypes

RS = "rs1799752"
ROOT = Path(__file__).resolve().parents[2]


def _est(post, span=9, left=6, right=7, cov=38.0):
    best = max(post, key=post.get)
    return {"label": "Estimated", "state": "estimated", "posterior": post, "most_likely": best, "spanning_reads": span, "left_junction_clips": left, "right_junction_clips": right,
            "coverage": cov, "call": "no call", "caveat": "c", "source": "s", "label_detail": LABEL_DETAIL, "frequencies_text": CALLED_FREQUENCIES_TEXT}


def _row():
    return [{"rsid": RS, "risk_allele": "D", "call_state": "no_call", "my_genotype": "", "risk_copies": None}]


def test_the_label_and_the_called_frequencies_say_what_they_are():
    assert LABEL_DETAIL == "Estimated (genotype posterior from junction reads; validated 15/15 against HGSVC2 long-read phased genotypes)"
    assert "called in 60 1000G genomes" in CALLED_FREQUENCIES_TEXT and "not published" in CALLED_FREQUENCIES_TEXT
    for pop, f in (("EUR", "0.50"), ("AFR", "0.54"), ("AMR", "0.58"), ("EAS", "0.63"), ("SAS", "0.71")):
        assert f"{pop} {f}" in CALLED_FREQUENCIES_TEXT


def test_at_95_percent_or_more_the_genotype_is_counted_and_below_it_the_row_stays_a_no_call(monkeypatch):
    import core.ace_alu as ace
    monkeypatch.setattr(ace, "estimate", lambda s: _est({"D/D": 0.01, "I/D": 0.97, "I/I": 0.02}))
    got = read_genotypes(_row(), object())
    assert got[RS]["genotype"] == "ID" and got[RS]["risk_copies"] == 1 and got[RS]["label"].startswith("Estimated (genotype posterior from junction reads")
    assert "97%" in got[RS]["statement"] and "called in 60 1000G genomes" in got[RS]["statement"]
    monkeypatch.setattr(ace, "estimate", lambda s: _est({"D/D": 0.04, "I/D": 0.93, "I/I": 0.03}))
    assert read_genotypes(_row(), object()) == {}
    monkeypatch.setattr(ace, "estimate", lambda s: _est({"D/D": 0.97, "I/D": 0.02, "I/I": 0.01}))
    assert read_genotypes(_row(), object())[RS]["genotype"] == "DD" and read_genotypes(_row(), object())[RS]["risk_copies"] == 2


def test_a_counted_ace_row_keeps_the_curated_advice_byte_for_byte(monkeypatch):
    import core.ace_alu as ace
    monkeypatch.setattr(ace, "estimate", lambda s: _est({"D/D": 0.0, "I/D": 0.0, "I/I": 1.0}))
    db = {RS: json.loads((ROOT / "data" / "snp_database.json").read_text())[RS]}
    snps = pd.DataFrame([{"rsid": RS, "chrom": "17", "pos": 63488530, "genotype": None, "source": "wgs_unreconciled"}]).set_index("rsid")
    plain, _ = tier1_lookup(snps, db)
    assert plain[0]["call_state"] == "no_call"
    rg = read_genotypes(plain, object())
    rows, _ = tier1_lookup(snps, db, read_genotypes=rg)
    r = rows[0]
    assert r["risk_copies"] == 0 and r["my_genotype"] == "II" and r["evidence"] == "reads"
    assert r["recommendation"] == db[RS]["recommendation"] and r["summary"] == db[RS]["summary"]


def test_below_95_percent_the_page_shows_the_posteriors_and_names_the_laboratory_assay():
    post = {"D/D": 0.04, "I/D": 0.93, "I/I": 0.03}
    row = {"rsid": RS, "risk_allele": "D", "call_state": "no_call", "my_genotype": "", "risk_copies": None, "read_estimate": {**_est(post), "method": "breakpoint_reads", "row": "ACE I/D",
                                                                                                                                   "uncertain_because": ""}}
    text = estimate_text(row["read_estimate"])
    assert "I/D 93%" in text and "D/D 4%" in text and "I/I 3%" in text and "laboratory ACE I/D assay settles it" in text and LABEL_DETAIL in text and "called in 60 1000G genomes" in text


def test_the_validation_file_records_the_mei_discordance_and_its_cause():
    v = json.loads((ROOT / "validation" / "ace_alu_2026-12-03.json").read_text())
    d = v["mei_discordance"]
    assert d["concordance_random_panel"] < 0.5 and d["concordance_long_read_panel"] < 0.7 and "about 7x" in d["cause"] and "21 of 2,504" in d["cause"]
    assert v["long_read_panel"]["summary"]["concordance_with_long_reads"] == 1.0 and v["long_read_panel"]["summary"]["n_called"] == 15
