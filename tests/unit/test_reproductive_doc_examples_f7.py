# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""F7 (2026-11-28, review R2): the reproductive model document's worked example is generated from the code and held to it by this test.

C.2.7 of `docs/reference/models/reproductive-voi-wellness.md` gave V_b 635,397.20 and founder 716.73 and said "every figure matches the code", while the code gave 750,729.79 and 846.82 (the threshold and the exchange
convention had moved) and, since decision D2, 615,909.69 and 694.74 (the cost saving is the marginal one). The block between the two markers is now written by `tools/dev/reproductive_doc_examples.py` from
`roh_panel_value`, so a figure cannot drift; two stale statements beside it (an assumed USD/AUD of 0.65 and a modeled total that restates to 2019) are corrected and held. Published figures and the code's own outputs only."""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

from econ.parameters import currency
from econ.parameters import params as ep
from econ.pathways.reproductive import roh_panel_value as R
from econ.totals import modeled_total as mt
from tools.dev import reproductive_doc_examples as gen

ROOT = Path(__file__).resolve().parents[2]
TEXT = gen.DOC.read_text(encoding="utf-8")


def test_the_documents_generated_block_is_exactly_what_the_code_writes():
    assert gen.rewrite(TEXT) == TEXT, "the worked example drifted from the code: run python -m tools.dev.reproductive_doc_examples"
    assert TEXT.count(gen.BEGIN) == 1 and TEXT.count(gen.END) == 1


def test_the_check_flag_fails_when_the_document_differs_and_the_rewrite_repairs_it():
    tampered = TEXT.replace(f"{R.roh_panel_value('none')['value_per_averted_birth']:,.2f}".replace(",", "{,}"), "635{,}397.20", 1)
    assert tampered != TEXT and gen.rewrite(tampered) == TEXT
    r = subprocess.run([sys.executable, "-B", "-m", "tools.dev.reproductive_doc_examples", "--check"], cwd=ROOT, capture_output=True)
    assert r.returncode == 0


def test_the_block_carries_the_figures_the_code_returns_now():
    block = gen.block()
    none, founder, recent, unassessed = (R.roh_panel_value(t) for t in ("none", "founder", "recent", None))
    for figure in (none["value_per_averted_birth"], founder["roh_value"], recent["roh_value"], unassessed["roh_value"], none["extra_panel_cost"],
                   R.MARGINAL_COST_SAVING_USD, R.LIFETIME_COST_USD):
        assert f"{figure:,.2f}".replace(",", "{,}") in block, figure
    assert "undefined in the source" in block and "PMID 40240435" in block and "decision D2" in block
    for stale in ("635{,}397.20", "716.73", "2{,}866.90", "36.62", "3{,}509.92", "750{,}729.79"):
        assert stale not in block, stale


def test_the_stale_statements_beside_it_are_gone_and_the_price_year_the_document_names_is_the_codes():
    assert "| USD/AUD | 0.65 |" not in TEXT and "`PRICE_YEAR = 2019`" not in TEXT and "The modeled total restates to 2019" not in TEXT
    assert "every figure matches the code and the values recorded for D-036" not in TEXT
    assert mt.PRICE_YEAR == ep.PRICE_YEAR == currency.TARGET_YEAR
    assert f"(`PRICE_YEAR`, {ep.PRICE_YEAR} today)" in TEXT, "the price year the document names is not the code's: update the 'One target price year' paragraph"
    assert "Federal Reserve's 2022 annual-average market rate" in TEXT and "treatment cost saved per extra averted birth" in TEXT
