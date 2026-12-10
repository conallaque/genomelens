# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The simvastatin and voriconazole gene cards say what CPIC's row, printed later in the same report, says (RC7 D-A-301, D-A-302).

THE PROJECT'S RULE AND ITS ONE EXCEPTION (2026-12-02). "We dont touch genetic based drug recommendations", and then, for these two drugs only,
"lets update it to match the data". So exactly two cards change, each to the text of CPIC's own recommendation for the same phenotype, and a
second test proves that nothing else did: every other gene card and the top-drugs screen are byte-for-byte what private main (`ef19c89d`)
held, by digest.

WHY THEY HAD DRIFTED. The SLCO1B1 simvastatin rows were the 2014 guideline ("limit to 40 mg", "avoid 80 mg") under a 2022 citation, where CPIC
2022 says to prescribe an alternative statin; the CYP2C19 voriconazole rows said "may need higher dose" or "therapeutic drug monitoring" where CPIC
says to choose an alternative agent not dependent on CYP2C19.
"""
from __future__ import annotations

import json
from pathlib import Path

import pytest

import pgx.core as pc
from tests.unit import _rc7_sv_digest as D

ROOT = Path(__file__).resolve().parents[2]
TABLE = json.loads((ROOT / "data/cpic_cc0/drug_table.json").read_text())["drugs"]
BASE = json.loads((ROOT / "tests/fixtures/rc7_sv_main_digests.json").read_text())

NAMES = {"NM": ("Normal Metabolizer", "Normal Function"), "IM": ("Intermediate Metabolizer", "Decreased Function"),
         "PM": ("Poor Metabolizer", "Poor Function"), "RM": ("Rapid Metabolizer",), "UM": ("Ultrarapid Metabolizer",),
         "IF": ("Increased Function",)}
CARDS = [("SLCO1B1", "Simvastatin", "simvastatin"), ("CYP2C19", "Voriconazole (antifungal)", "voriconazole")]


def _cpic_rows(gene: str, drug: str, code: str) -> list[dict]:
    wanted = {f"{gene} {n}" for n in NAMES[code]}
    return [r for d in TABLE if d["drug_name"].lower() == drug for r in d["recommendations"]
            if len(r["phenotypes"]) == 1 and r["phenotypes"][0] in wanted]


def _card(gene: str, label: str) -> dict:
    return next(r for r in pc.GENES[gene]["drug_recs"] if r["drug"] == label)


PAIRS = [(g, label, drug, code) for g, label, drug in CARDS for code in _card(g, label) if code != "drug"]


@pytest.mark.parametrize("gene,label,drug,code", PAIRS, ids=[f"{g}-{d}-{c}" for g, _l, d, c in PAIRS])
def test_the_card_carries_every_cpic_row_for_that_phenotype(gene, label, drug, code):
    rows = _cpic_rows(gene, drug, code)
    assert rows, f"CPIC holds no row for {gene} {code} {drug}"
    text = " ".join(_card(gene, label)[code].split())
    for row in rows:
        assert " ".join(row["text"].split()) in text, f"{gene} {code} {drug}: the card omits CPIC's own row: {row['text'][:80]}"


def test_d_a_301_simvastatin_no_longer_follows_the_2014_limits():
    for code in ("IM", "PM"):
        text = _card("SLCO1B1", "Simvastatin")[code]
        assert "alternative statin" in text and "40 mg" not in text and "AVOID 80" not in text, text


def test_d_a_302_voriconazole_names_an_alternative_agent_not_a_higher_dose():
    card = _card("CYP2C19", "Voriconazole (antifungal)")
    for code in ("PM", "RM", "UM"):
        assert "alternative agent that is not dependent on CYP2C19" in card[code], (code, card[code])
    assert "higher dose" not in " ".join(card.values()).lower()
    assert "[adults]" in card["UM"] and "[pediatrics]" in card["UM"], "the adult and pediatric split is stated as CPIC states it"


def test_every_other_gene_card_string_is_byte_identical_to_main():
    """The exception covers two drugs. Every other string on every gene card -- phenotype bins, variants, notes, caveats, every other
    drug's recommendation -- is what private main held, by digest."""
    now = D.gene_cards_digest()
    changed = sorted(g for g in set(now) | set(BASE["gene_cards"]) if now.get(g) != BASE["gene_cards"].get(g))
    # DPYD (2026-12-05, owner: c.557A>G scored) changes its variant list and coverage sentence only; its recommendations and bands are pinned in test_dpyd_c557_scoring_e908.py
    assert not [g for g in changed if g != "DPYD"], f"gene cards other than the two exempt rows changed: {changed}"


def test_the_top_drugs_screen_is_byte_identical_to_main():
    assert D.top_drugs_digest() == BASE["top_drugs"], "the top-drugs tiers or a string in them differ from main"
