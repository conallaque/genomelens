# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-429: every gene symbol the curated table and the carrier panel print is a current HGNC symbol, or is on a short list of retired labels that says what replaced each.

Review round R8 (R8-07) found retired symbols printed as gene names: GBA (now GBA1), BCMO1 (BCO1), TNFA (TNF), IL8 (CXCL8), OBFC1 (STN1) and others. A reader who searches ClinVar, OMIM or a laboratory report by the printed symbol may not find the gene's
current page. The symbols are display labels, but they are also the keys other tables are joined on (the carrier panel's GBA rows meet the economics, family-planning and capability tables by that string), so they are NOT renamed here: the list below
is the ratchet. A new retired symbol fails the test and names its replacement; a label that is fixed must leave the list. The snapshot is `data/hgnc_gene_chromosomes.json` (HGNC complete set of 2026-11-23); the symbols are the ones
`tools/builders/build_hgnc_gene_chromosomes.py` reads from the two tables. Pure data; no network.
"""
from __future__ import annotations

import json
from pathlib import Path

from tools.builders.build_hgnc_gene_chromosomes import symbols_in_use

ROOT = Path(__file__).resolve().parents[2]
SNAP = json.loads((ROOT / "data" / "hgnc_gene_chromosomes.json").read_text(encoding="utf-8"))

#: a retired symbol (or an alias) a table still prints -> the current HGNC symbol it means
LEGACY_LABELS = {
    "ALS2CR12": "FLACC1", "BCMO1": "BCO1", "GBA": "GBA1", "IL1RL1": "IL33R", "IL8": "CXCL8", "KIAA1109": "BLTP1",
    "OBFC1": "STN1", "TNFA": "TNF",
}
#: GWAS locus names for a pair of neighboring genes, not a gene symbol
LOCUS_NAMES = {"DGKB-TMEM195", "OCA2-HERC2", "TERT-CLPTM1L"}


def test_every_printed_gene_symbol_is_current_or_on_the_list_that_names_its_replacement():
    used = symbols_in_use()
    approved = {s for s, v in SNAP["genes"].items() if v["via"] == "approved symbol"}
    not_current = used - approved
    new = sorted(not_current - set(LEGACY_LABELS) - LOCUS_NAMES)
    assert not new, "retired or non-HGNC symbols: " + "; ".join(f"{s} (now {', '.join(SNAP['genes'].get(s, {}).get('current', ['?']))})" for s in new)
    fixed = sorted((set(LEGACY_LABELS) | LOCUS_NAMES) - not_current)
    assert not fixed, f"already current, remove from the list: {fixed}"


def test_each_retired_label_names_the_symbol_hgnc_gives_it():
    for label, current in LEGACY_LABELS.items():
        assert current in SNAP["genes"][label]["current"], (label, SNAP["genes"][label])
    assert set(SNAP["not_in_hgnc"]) == LOCUS_NAMES
