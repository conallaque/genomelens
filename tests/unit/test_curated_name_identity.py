# SPDX-FileCopyrightText: 2026 Conall R. Aque
# SPDX-License-Identifier: LicenseRef-GenomeLens-NCREL-1.0
# Research use only; not medical advice; provided as is, use at your own risk (LICENSE §§18–19).
"""Curated rows that name a variant their rsID is not (route 02, lane B, B5, 2026-11-22; review 2026-11-18, Q8 step 1).

The variant-class check reads only tracked data (the curated table and the GRCh38 coordinate registry), so its result is
pinned exactly. The gene check needs the ClinVar table; it is tested with a synthetic gene-to-chromosome map, and against
the installed table only when one is present.
"""
from __future__ import annotations

import gzip
import json
from pathlib import Path

import pandas as pd
import pytest

from core import curated_name_identity as CI

ROOT = Path(__file__).resolve().parents[2]
#: the live table plus the 78 rows the check flagged on main 6bf5c36b, as they stood there (RC4a, 2026-12-01, re-keyed, relabeled or retired them; data/curated_identity_decisions.tsv).
#: The check is tested on the rows that showed each defect, which the live table no longer holds.
LIVE = json.loads((ROOT / "data" / "snp_database.json").read_text())
FORMER = json.loads((ROOT / "tests" / "fixtures" / "rc4a_flagged_rows_before.json").read_text(encoding="utf-8"))["rows"]
DB = {**LIVE, **FORMER}
#: the rows whose names state an indel at a single-base site (the review's three and HEXA; the BRCA2 row "6174delT" at rs28897743, the review's third, was retired on 2026-11-30)
CLASS_ROWS = {"rs28897696", "rs61750900", "rs121907968"}
#: what ClinVar records these genes on, written down for the test only (each is a gene's own chromosome)
GENE_CHROMS = {"CHEK2": frozenset({"22"}), "BCKDHA": frozenset({"19"}), "SLC26A4": frozenset({"7"}),
               "GJB2": frozenset({"13"}), "LCT": frozenset({"2"}), "BRCA2": frozenset({"13"}), "HEXA": frozenset({"15"})}


@pytest.mark.parametrize("name, indel", [
    ("1100delC", True), ("6174delT (Ashkenazi founder)", True), ("1278insTATC (Tay-Sachs)", True), ("R608del", True),
    ("F508del (ΔF508)", True), ("1007fs (frameshift)", True), ("Delta32 (32 bp deletion)", True),
    ("I/D (insertion/deletion)", True), ("c.35dupG", True),
    ("N370S (Gaucher type 1 / Parkinson's risk)", False), ("G2019S (Parkinson's)", False), ("MSUD (Y393N)", False),
    ("SMN1 deletion proxy", False), ("rs7436962 (UGT2B17 deletion proxy)", False), ("C/T-13910 (lactase persistence)", False),
    ("Delayed sleep phase", False)])
def test_a_name_states_an_indel_only_when_it_says_so(name, indel):
    assert CI.name_states_an_indel(name) is indel


def test_the_class_check_flags_exactly_the_rows_whose_indel_name_sits_on_a_single_base_site():
    flagged = {r["rsid"] for r in CI.audit(DB) if r["class_mismatch"]}      # no gene map: the class check alone (the status and name notes of E-425 are other checks)
    assert flagged == CLASS_ROWS
    by = {r["rsid"]: r for r in CI.audit(DB)}
    assert "chr17:43,063,903 (GRCh38)" in by["rs28897696"]["note"] and "'1100delC'" in by["rs28897696"]["note"]
    # the reconciliation table's BRCA1 placement of rs28897696 was cited here; the table follows the live curated table, which re-keyed the row (RC4a)
    assert all(r["note"].startswith("Flagged, not corrected") for r in by.values())


def test_true_indel_sites_and_proxies_are_not_flagged():
    passing = {"rs80359550", "rs113993960", "rs120074118", "rs333", "rs1799752", "rs7436962", "rs366631"}
    assert not passing & {r["rsid"] for r in CI.audit(DB)}


def test_the_gene_check_flags_an_rsid_on_another_chromosome_and_not_a_regulatory_name():
    flagged = {r["rsid"]: r for r in CI.audit(DB, GENE_CHROMS)}
    for rs in ("rs28897696", "rs121964939", "rs61750900"):          # SLC26A4 rs111033195 re-keyed to rs111033313 on 2026-11-30 (P1.1b)
        assert flagged[rs]["gene_mismatch"], rs
    assert "rs4988235" not in flagged                                # LCT named for an MCM6-intron site on chromosome 2
    assert "F10" in flagged["rs121964939"]["placement"] and "rsid_gene_map" in flagged["rs121964939"]["placement"]
    assert flagged["rs121907968"]["class_mismatch"] and not flagged["rs121907968"]["gene_mismatch"]
    assert "rs28897743" not in DB                                     # the BRCA2 "6174delT" row at c.7007G (retired 2026-11-30); rs80359550 is 6174delT


def test_without_a_gene_map_no_gene_claim_is_made():
    assert not any(r["gene_mismatch"] for r in CI.audit(DB, {}))
    assert CI.check("rs121964939", DB["rs121964939"]) is None       # a gene-only row passes when the gene check cannot run


def _gz(path: Path, text: str) -> None:
    with gzip.open(path, "wt") as fh:
        fh.write(text)


@pytest.fixture
def tables(tmp_path, monkeypatch):
    """A synthetic ClinVar store: AAA has a pathogenic record on chromosome 1 and an uncertain one on chromosome 5; PNPLA3 and ESR1 have uncertain records only (chromosomes 22 and 6)."""
    _gz(tmp_path / "clinvar_plp_grch38.tsv.gz", "chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\n1\t100\tA\tG\tPathogenic\t2\tAAA\tx\n")
    _gz(tmp_path / "clinvar_watch_grch38.tsv.gz",
        "chrom\tpos\tref\talt\tkind\tstars\tgene\n5\t300\tC\tT\tU\t1\tAAA\n22\t44324727\tC\tG\tU\t1\tPNPLA3\n6\t152000000\tC\tT\tU\t1\tESR1\n")
    monkeypatch.setattr(CI, "CLINVAR_DIR", tmp_path)
    CI._CHROM_CACHE.clear()
    yield tmp_path
    CI._CHROM_CACHE.clear()


def test_the_gene_check_reads_the_uncertain_table_as_well_as_the_pathogenic_one(tables):
    """E-168: the pathogenic table alone has no record for a gene without a pathogenic variant, so such a gene was never checked."""
    got = CI.gene_chromosomes(["AAA", "PNPLA3", "ESR1", "NOGENE"])
    assert got == {"AAA": frozenset({"1", "5"}), "PNPLA3": frozenset({"22"}), "ESR1": frozenset({"6"})}


def test_a_row_named_for_a_gene_that_has_only_uncertain_records_is_flagged_when_its_rsid_is_on_another_chromosome(tables):
    chroms = CI.gene_chromosomes(["PNPLA3"])
    flagged = {r["rsid"]: r for r in CI.audit({"rs2227831": DB["rs2227831"]}, chroms)}       # the registry places rs2227831 on chromosome 5; PNPLA3 is on 22
    assert flagged["rs2227831"]["gene_mismatch"] and "PNPLA3 lies on chromosome 22" in flagged["rs2227831"]["note"]
    assert flagged["rs2227831"]["note"].startswith("Flagged, not corrected")


def test_a_gene_on_the_same_chromosome_is_not_flagged_however_far_the_rsid_is_from_it(tables):
    """The check is the chromosome only: a tag SNP named for a gene it sits far from, on that gene's chromosome, passes. A SYNTHETIC row: TNF's rs1800629 (chromosome 6, about
    120 Mb from ESR1) labeled ESR1. (The real example, ESR1 rs9342590, 85 Mb from ESR1, was retired on 2026-11-30.)"""
    assert not [r for r in CI.audit({"rs1800629": {**DB["rs1800629"], "gene": "ESR1"}}, CI.gene_chromosomes(["ESR1"])) if r["gene_mismatch"]]


def test_a_changed_table_is_read_again(tables):
    assert CI.gene_chromosomes(["PNPLA3"]) == {"PNPLA3": frozenset({"22"})}
    _gz(tables / "clinvar_watch_grch38.tsv.gz", "chrom\tpos\tref\talt\tkind\tstars\tgene\n22\t1\tC\tG\tU\t1\tPNPLA3\n7\t2\tC\tG\tU\t1\tPNPLA3\n")
    assert CI.gene_chromosomes(["PNPLA3"]) == {"PNPLA3": frozenset({"22", "7"})}


def test_the_tables_are_read_again_only_for_genes_not_asked_about_before(tables, monkeypatch):
    """A run asks for every gene of the curated table once; a test that asks about a few genes of its own must not rescan 2.9 million lines each time (the first version of E-168 doubled the tier-1 test files' time)."""
    opened = []
    real_open = gzip.open

    def counting(path, *args, **kwargs):
        opened.append(Path(path).name)
        return real_open(path, *args, **kwargs)

    monkeypatch.setattr(gzip, "open", counting)
    assert CI.gene_chromosomes(["AAA", "PNPLA3"]) == {"AAA": frozenset({"1", "5"}), "PNPLA3": frozenset({"22"})}
    assert len(opened) == 2                                                  # both tables, once
    assert CI.gene_chromosomes(["PNPLA3"]) == {"PNPLA3": frozenset({"22"})} and len(opened) == 2
    assert CI.gene_chromosomes(["AAA", "ESR1"]) == {"AAA": frozenset({"1", "5"}), "ESR1": frozenset({"6"})} and len(opened) == 4   # ESR1 is new: one more read, and AAA is still answered
    assert CI.gene_chromosomes(["ESR1", "NOTHERE"]) == {"ESR1": frozenset({"6"})} and len(opened) == 6                           # a gene the tables do not hold is read for once...
    assert CI.gene_chromosomes(["NOTHERE", "PNPLA3"]) == {"PNPLA3": frozenset({"22"})} and len(opened) == 6                      # ...and remembered as not there


def test_with_only_the_pathogenic_table_installed_the_check_still_runs(tmp_path, monkeypatch):
    _gz(tmp_path / "clinvar_plp_grch37.tsv.gz", "chrom\tpos\tref\talt\tsig\tstars\tgene\tcondition\n13\t1\tA\tG\tPathogenic\t1\tXGENE\tx\n")
    monkeypatch.setattr(CI, "CLINVAR_DIR", tmp_path)
    CI._CHROM_CACHE.clear()
    assert CI.gene_chromosomes(["XGENE", "YGENE"]) == {"XGENE": frozenset({"13"})}      # GRCh37 when GRCh38 is absent; a gene the table does not hold is not claimed
    CI._CHROM_CACHE.clear()


@pytest.mark.skipif(not (CI.CLINVAR_DIR / "clinvar_watch_grch38.tsv.gz").exists(), reason="no uncertain ClinVar table installed")
def test_against_the_installed_tables_rows_named_for_genes_without_a_pathogenic_record_are_flagged():
    chroms = CI.gene_chromosomes(str(e.get("gene") or "") for e in DB.values())
    flagged = {r["rsid"] for r in CI.audit(DB, chroms)}
    assert {"rs2227831", "rs6905288", "rs7779"} <= flagged     # PNPLA3, VAV3, MT1X as they stood (none has a pathogenic record); MEF2D, SIRT1, CCR6 and LIN28B were retired in RC4a with their registry lines


@pytest.mark.skipif(not CI.gene_chromosomes(["CHEK2"]), reason="no ClinVar table installed")
def test_against_the_installed_clinvar_table_the_reviewed_rows_are_flagged():
    chroms = CI.gene_chromosomes(str(e.get("gene") or "") for e in DB.values())
    flagged = {r["rsid"] for r in CI.audit(DB, chroms)}
    assert {"rs28897696", "rs61750900", "rs121907968", "rs121964939"} <= flagged      # rs111033195 re-keyed (P1.1b)
    assert "rs4988235" not in flagged


# ── tier 1: flagged, still scored and shown ─────────────────────────────────────────────────────────────────────────────
def _chip(rows: dict) -> pd.DataFrame:
    from core.rsid_coordinates import lookup
    out = []
    for rs, gt in rows.items():
        c = lookup(rs)
        out.append({"rsid": rs, "chrom": c.chrom, "pos": c.pos, "genotype": gt, "source": "chip"})
    return pd.DataFrame(out).set_index("rsid")


def test_tier1_carries_the_note_and_changes_nothing_else(monkeypatch):
    from core.tier1 import tier1_lookup
    db = {rs: DB[rs] for rs in ("rs121907968", "rs4988235", "rs61750900")}
    frame = _chip({"rs121907968": "GA", "rs4988235": "GG", "rs61750900": "GA"})
    monkeypatch.setattr(CI, "gene_chromosomes", lambda genes: dict(GENE_CHROMS))
    flagged, _ = tier1_lookup(frame, db)
    monkeypatch.setattr(CI, "identity_note", lambda *a, **k: "")
    plain, _ = tier1_lookup(frame, db)
    by = {r["rsid"]: r for r in flagged}
    assert set(by) == {"rs121907968", "rs4988235", "rs61750900"}
    assert "identity_note" in by["rs121907968"] and "identity_note" in by["rs61750900"]
    assert "identity_note" not in by["rs4988235"]
    assert [{k: v for k, v in r.items() if k != "identity_note"} for r in flagged] == plain   # scored exactly as before


def test_the_contract_declares_the_note():
    from core.contracts import Tier1Row
    assert "identity_note" in Tier1Row.__annotations__
