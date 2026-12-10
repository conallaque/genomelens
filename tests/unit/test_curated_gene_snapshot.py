# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""E-423: the curated identity check's gene part runs in every run, from a committed HGNC snapshot.

Review round R8 found 82 of 609 curated rows naming a gene on another chromosome than their rsID, seven of them high significance (PKD1, SLC26A4, SMN1, CDKN2A, BCKDHA, and the two the author knows: CHEK2
1100delC and GJB2 167delT). The check that finds them read ClinVar's distilled tables for the gene's chromosome, so with no table installed (a bare run, a clean clone) it did not run at all and the rows
scored with no flag; for a gene with no ClinVar record it said nothing. Where a gene lies is HGNC's word, and `data/hgnc_gene_chromosomes.json` holds it for every symbol the curated table and the
carrier panel print. SYNTHETIC frames and committed tables only; no genome is read.
"""
from __future__ import annotations

import json
import re

import pandas as pd
import pytest

from core import curated_name_identity as CI
from core.tier1 import tier1_lookup

DB = json.loads(CI.CURATED_PATH.read_text(encoding="utf-8"))
SNAP = json.loads(CI.HGNC_PATH.read_text(encoding="utf-8"))
SYMBOL = re.compile(r"^[A-Z0-9][A-Z0-9-]*$")
#: the high-significance rows review round R8 found on another chromosome than their gene (the first two are the project's known rows: flagged, never corrected); the seventh, CDKN2A
#: rs187429064 (a TM6SF2 variant on chromosome 19), was retired on 2026-11-30 (the project's decision)
SEVEN = ("rs28897696", "rs61750900", "rs121964939", "rs760216249", "rs1554286236")      # SLC26A4 rs111033195 (a MYO7A site) was re-keyed to rs111033313 on 2026-11-30 (P1.1b)


@pytest.fixture
def bare(monkeypatch):
    """No ClinVar table installed."""
    monkeypatch.setattr(CI, "_clinvar_gene_tables", lambda: [])
    CI._CHROM_CACHE.clear()
    yield
    CI._CHROM_CACHE.clear()


def test_the_snapshot_names_its_source_and_covers_every_symbol_the_curated_table_prints():
    assert "HGNC" in SNAP["source"] and re.search(r"SHA-256 [0-9a-f]{64}", SNAP["source"])
    symbols = {str(e.get("gene") or "").strip() for e in DB.values()}
    symbols = {s for s in symbols if SYMBOL.match(s)}
    assert symbols <= set(SNAP["genes"]) | set(SNAP["not_in_hgnc"]), sorted(symbols - set(SNAP["genes"]) - set(SNAP["not_in_hgnc"]))
    assert len(SNAP["genes"]) >= 350
    for gene, v in SNAP["genes"].items():
        assert v["chromosomes"] and all(re.fullmatch(r"\d{1,2}|X|Y|MT", c) for c in v["chromosomes"]), gene
        assert v["via"] in ("approved symbol", "previous symbol", "alias"), gene


#: RC4a (2026-12-01): the high-significance rows the bare check flagged were re-keyed or retired; they are tested as they stood on main 6bf5c36b
FORMER = json.loads((CI.ROOT / "tests" / "fixtures" / "rc4a_flagged_rows_before.json").read_text(encoding="utf-8"))["rows"]
FORMER_CHROMS = {"CHEK2": frozenset({"22"}), "GJB2": frozenset({"13"}), "BCKDHA": frozenset({"19"}), "PKD1": frozenset({"16"}), "SMN1": frozenset({"5"}), "KCNN3": frozenset({"1"})}


def test_the_gene_check_runs_with_no_clinvar_table_and_the_live_table_flags_nothing(bare):
    chroms = CI.curated_gene_chromosomes(e["gene"] for e in DB.values())
    assert len(chroms) >= 350
    assert CI.audit(DB, chroms) == []                       # RC4a: 78 flagged on main 6bf5c36b, 0 now


def test_the_rows_it_flagged_before_rc4a_are_flagged_by_the_same_check(bare):
    flagged = {r["rsid"]: r for r in CI.audit({rs: FORMER[rs] for rs in SEVEN}, FORMER_CHROMS)}
    assert set(flagged) == set(SEVEN)
    assert flagged["rs760216249"]["gene_mismatch"] and "PKD1 lies on chromosome 16" in flagged["rs760216249"]["note"]
    assert all(r["note"].startswith("Flagged, not corrected") for r in flagged.values())


def test_a_planted_gene_swap_is_found_and_a_same_chromosome_one_is_not(bare):
    """R8's planted-defect check: MTHFR (chromosome 1) renamed COMT (chromosome 22) is flagged; renamed KCNN3 (also chromosome 1) it passes, which is the check's stated limit."""
    swapped = {"rs1801133": dict(DB["rs1801133"], gene="COMT")}
    assert CI.audit(swapped, CI.curated_gene_chromosomes(["COMT"]))
    same = {"rs1801133": dict(DB["rs1801133"], gene="KCNN3")}
    assert not CI.audit(same, CI.curated_gene_chromosomes(["KCNN3"]))


def test_hgnc_wins_where_both_speak_and_clinvar_answers_for_a_symbol_the_snapshot_lacks(monkeypatch):
    monkeypatch.setattr(CI, "gene_chromosomes", lambda genes: {g: frozenset({"7"}) for g in genes})
    got = CI.curated_gene_chromosomes(["MTHFR", "ZZZ9"])
    assert got["MTHFR"] == frozenset({"1"}) and got["ZZZ9"] == frozenset({"7"})


def test_tier_one_carries_the_note_in_a_bare_run(bare, monkeypatch):
    """The synthetic chip's 4q25 row (rs10033464): labeled KCNN3 (chromosome 1) on main 6bf5c36b and flagged; relabeled PITX2 in RC4a, it now carries no note. Both score."""
    rs = "rs10033464"
    frame = pd.DataFrame({"chrom": ["4"], "pos": [110799605], "genotype": ["GG"]}, index=pd.Index([rs], name="rsid"))
    [now], _apoe = tier1_lookup(frame, {rs: DB[rs]})
    assert DB[rs]["gene"] == "PITX2" and not now.get("identity_note") and now["unresolved"] is False
    monkeypatch.setattr(CI, "curated_gene_chromosomes", lambda genes: {g: FORMER_CHROMS[g] for g in genes if g in FORMER_CHROMS})
    [r], _apoe = tier1_lookup(frame, {rs: FORMER[rs]})
    assert "KCNN3 lies on chromosome 1" in r["identity_note"] and r["identity_note"].startswith("Flagged, not corrected")
    assert r["unresolved"] is False                          # flagged, not refused: the row still scores
