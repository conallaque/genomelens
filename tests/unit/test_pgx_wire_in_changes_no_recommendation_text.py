# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""The project's input-side exception ("Wire them in", 2026-12-02): which phenotype is called changes; no recommendation string does.

Every gene card (drug recommendations included) and the top-drugs screen's tiers and strings, for a fixed synthetic call set that includes none of the new calls, are compared with private main 97ea442a's, digest for digest (the baseline was ef19c89d until batch 32 landed the project-approved SLCO1B1 simvastatin and CYP2C19 voriconazole cards).
The gene cards cannot differ because no card was added or edited; the top-drugs screen cannot differ without a new call to read. The guideline text on the drug rows is CPIC's table, read as it was.
"""
from __future__ import annotations

import json
from pathlib import Path

from tests.unit import _wire_in_digest as D

MAIN = json.loads((Path(__file__).resolve().parents[1] / "fixtures" / "wire_in_main_digests.json").read_text())


#: the only two cards main changed since this wire-in was built: the project's narrow exception of 2026-12-02 (batch 32). A tip not yet rebased onto that main differs in exactly these; a rebased one in none.
APPROVED_CARD_CHANGES = {"SLCO1B1", "CYP2C19", "DPYD"}      # DPYD (2026-12-05, owner: c.557A>G scored): the card's variant list and coverage sentence change; its recommendations and bands are pinned in test_dpyd_c557_scoring_e908.py


def test_every_gene_card_including_its_recommendations_is_byte_identical_to_main():
    now = D.gene_cards_digest()
    assert set(now) == set(MAIN["gene_cards"]), "no gene card was added or removed"
    assert set({g: h for g, h in now.items() if h != MAIN["gene_cards"][g]}) <= APPROVED_CARD_CHANGES


def test_the_top_drugs_screen_without_a_new_call_is_byte_identical_to_main():
    assert D.top_drugs_digest() == MAIN["top_drugs"]
